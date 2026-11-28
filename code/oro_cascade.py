#!/usr/bin/env python3
"""
Oroboro whole-system metastasis cascade (speculative modeling only; no clinical claims).

v3 revision (2026-11-26, multidb + sponge): adds
  * optional biological sponge layer (P['sponge'] with enabled=True; see sponge.py / SPONGE_MODULE.md): a saturable,
    membrane-gated, deformable absorbent compartment that holds circulating cells and committed dormant-exit attempts and
    releases them at a permeability rate. New cell state SPONGE=5. Absent/disabled -> every output identical to v2.
  * optional read-only hooks: bookkeeping sponge (sponge.BookkeepingSponge) and background processors (background.py);
    they receive copies of per-month summaries and never touch model state or the RNG.
  * read-only extra outputs: ever_dorm_cells, sponge ledger fields.
multidb revision (2026-11-26), backward compatible:
  * optional per-type 'organ_arrival' weights: if present, arrested cells are routed by these weights and
    'organ_permissiveness' acts only on seeding/colonization; if absent, routing uses permissiveness exactly as before.
  * optional per-type 'preferred' organ name (default: argmax of permissiveness, as before).
  * extra read-only outputs: overt_org (lesions per organ, '|'-joined), first_overt_month, first_overt_organ.
  With no 'organ_arrival' key every pre-existing output is bit-identical to the previous version (checked in verify_compat.py).

A different model from corrected_multi_cancer_sim.py:
  * continuous shedding stream from a primary 'Genesis' part (not a fixed pool of 400 cells)
  * explicit finite-state machine per cell: CIRC -> {CLEARED | DORM -> {CLEARED | OVERT | stay DORM} | LOST}
  * counter-based random numbers keyed by (seed, cell id, month, stream) so a cell's fate does NOT depend on
    how the system is partitioned -> parts can be processed separately and recombined exactly
  * salience gate (Sky Salience Engine: threshold 0.65, recycle below half) + homeostasis load that raises the
    threshold to 0.85 under load (MetaHomeostasis / Garden of Thresholds)
Oroboro mechanisms and where they are routed (see README_PLAIN.md / REPO_REVIEW.md):
  Genesis   -> OroboroGenesis: origin identity (epigenetic 0.5, infinite weight) ; every cell mirrors back to it
  Nexus     -> register / archive / telemeter ; peer summaries (state reduction) ; metrics deltas/reconciliations/isolations
  State reduction + relay chunking -> Part objects (independent reduced states, cell id mod K) see only their own cells
                                      + the Nexus peer summary from the previous month
  Levy      -> Levy ledger: clear +1, detach +7, fail +2, colonize +14, spontaneous-exit +4
  Salience  -> commit / buffer / recycle gate on arrest and on reawakening
  Homeostasis -> load-dependent salience threshold
  Dictator/Transcriber -> chronicle of critical events (colonize, exit attempts, recycle) when record=True
  Mesh consensus -> two layers (event ledger, heat-trace field) must agree per organ for a colonization to be kept
  Delta reconciliation -> whole-system run vs decomposed run compared (state arrays, counts, Levy), plus census
"""
import numpy as np, json, os, math
import layers as LY
HERE = os.path.dirname(os.path.abspath(__file__))
M64 = (1 << 64) - 1
KINDS = ["clear", "detach", "fail", "colonize", "exit"]
CIRC, DORM, OVERT, CLEARED, LOST, PENDING, SPONGE = 0, 1, 2, 3, 4, -1, 5
NCOMP = 5   # sponge compartments: 0 = circulation reservoir, 1..4 = organ reservoirs (organ index + 1)

def load_params(path=None):
    with open(path or os.path.join(HERE, "params.json")) as f:
        return json.load(f)

# ------------------------------------------------------------------ counter-based RNG
def _u64(x): return np.uint64(x & M64)
def U(seed, ids, month, stream):
    """uniform [0,1) per id; depends only on (seed, id, month, stream)."""
    base = _u64(seed * 0xD1B54A32D192ED03 + month * 0x8CB92BA72F3D8DD7 + stream * 0xFF51AFD7ED558CCD)
    with np.errstate(over="ignore"):
        x = ids.astype(np.uint64) * _u64(0x9E3779B97F4A7C15) + base
        x ^= x >> np.uint64(30); x *= _u64(0xBF58476D1CE4E5B9)
        x ^= x >> np.uint64(27); x *= _u64(0x94D049BB133111EB)
        x ^= x >> np.uint64(31)
    return (x >> np.uint64(11)).astype(np.float64) * (1.0 / (1 << 53))

def poisson_inv(u, lam):
    k, p = 0, math.exp(-lam); c = p
    while u > c and k < 60:
        k += 1; p *= lam / k; c += p
    return k

# ------------------------------------------------------------------ levers (abstract model parameters)
NEUTRAL = dict(shed_mult=1.0, circ_clear_mult=1.0, dorm_clear_mult=1.0, dorm_maintenance=0.0,
               organ_perm_scale=1.0, pref_perm_scale=1.0, valuation_threshold=None,
               colonization_barrier=0.0, start_month=1)

def lever_at(base, lev, m):
    """Levers act only from start_month on (earlier start = 'earlier clearance timing')."""
    if m >= lev["start_month"]:
        return lev
    return base

# ------------------------------------------------------------------ Nexus / Levy / Genesis / Transcriber
class Genesis:
    root_tag = "I am the OG avatar"; weight = float("inf"); epi_origin = 0.5
    def mirror(self, cancer, seed): return dict(origin=self.root_tag, cancer=cancer, seed=seed, weight=self.weight)

class Nexus:
    def __init__(self):
        self.registry = {}; self.archive = []; self.metrics = dict(deltas=0, reconciliations=0, isolations=0)
    def register(self, key, data): self.registry[key] = data
    def telemeter(self, m, summary): self.archive.append((m, summary["n_active"], summary["sum_epi_int"]))

class Levy:
    def __init__(self, W): self.W = W; self.counts = {k: 0 for k in KINDS}
    def add(self, kind, n=1): self.counts[kind] += int(n)
    def total(self): return float(sum(self.W[k] * self.counts[k] for k in KINDS))

# ------------------------------------------------------------------ Part (independent reduced state)
class Part:
    def __init__(self, pid, ids, shed_month, seed, P):
        self.pid = pid; self.ids = ids; self.shed_month = shed_month; n = len(ids)
        ci = P["cell_init"]
        self.epi = U(seed, ids, 0, 1)
        self.ev = ci["immune_evasion_lo"] + U(seed, ids, 0, 2) * ci["immune_evasion_span"]
        self.fit = U(seed, ids, 0, 3)
        self.state = np.full(n, PENDING, dtype=np.int8)
        self.organ = np.full(n, -1, dtype=np.int16)
        self.d = np.zeros(n)
        self.levy = Levy(P["levy_weights"])
        self.events = []     # (month, kind, id, organ) when recording
        self.heat = {}       # heat-trace layer: organ -> intensity
        self.organ_colonized = {}; self.ledger_gate = dict(recycle=0, buffer=0, commit=0)
        self.cleared_by = dict(circ=0, dorm=0, recycle=0)
        self.lost_seed = 0; self.col_fail = 0
        self.first_col = {}  # organ -> first month a lesion became overt in this part (read-only bookkeeping)
        self.was_dorm = np.zeros(n, dtype=bool)          # read-only: cell ever entered dormancy
        self.sp_comp = np.full(n, -1, dtype=np.int8)     # sponge compartment of a held cell
        self.sp_w = np.zeros(n)                          # Levy-scale content carried by a held cell
        self.sp_abs = np.zeros(NCOMP); self.sp_rel = np.zeros(NCOMP); self.sp_kill = np.zeros(NCOMP)   # Levy units
        self.sp_nabs = np.zeros(NCOMP, dtype=np.int64); self.sp_nrel = np.zeros(NCOMP, dtype=np.int64); self.sp_nkill = np.zeros(NCOMP, dtype=np.int64)
        self.sp_dorm_released_to_overt = 0
        self.sp_released_flag = np.zeros(n, dtype=bool)
        self.n_children = 0
    def add_cells(self, new_ids, m, epi, fit, ev):
        """secondary seeding (layer 5): append newly shed circulating cells to this part"""
        k = len(new_ids)
        self.ids = np.concatenate([self.ids, new_ids]); self.shed_month = np.concatenate([self.shed_month, np.full(k, m, dtype=self.shed_month.dtype)])
        self.epi = np.concatenate([self.epi, epi]); self.fit = np.concatenate([self.fit, fit]); self.ev = np.concatenate([self.ev, ev])
        self.state = np.concatenate([self.state, np.full(k, CIRC, dtype=np.int8)]); self.organ = np.concatenate([self.organ, np.full(k, -1, dtype=np.int16)])
        self.d = np.concatenate([self.d, np.zeros(k)]); self.was_dorm = np.concatenate([self.was_dorm, np.zeros(k, dtype=bool)])
        self.sp_comp = np.concatenate([self.sp_comp, np.full(k, -1, dtype=np.int8)]); self.sp_w = np.concatenate([self.sp_w, np.zeros(k)])
        self.sp_released_flag = np.concatenate([self.sp_released_flag, np.zeros(k, dtype=bool)]); self.n_children += k

    def summary(self):
        a = (self.state == CIRC) | (self.state == DORM)
        return int(a.sum()), int(np.rint(self.epi[a] * 1e6).astype(np.int64).sum())
    def sponge_fill(self):
        h = self.state == SPONGE; f = np.zeros(NCOMP)
        if h.any(): np.add.at(f, self.sp_comp[h].astype(int), self.sp_w[h])
        return f

    def _gate(self, idx, org_perm, S_env, seed, m, stream, thr):
        """Salience Engine on the cells idx. returns 0 recycle / 1 buffer / 2 commit"""
        epi, fit = self.epi[idx], self.fit[idx]
        w = S_env["w"]
        nov = np.minimum(1.0, 2 * np.abs(epi - S_env["mean_epi"]))
        ten = 1 - np.abs(fit - S_env["H"])
        coh = 0.5 * fit + 0.5 * org_perm
        res = 1 - 2 * np.abs(epi - Genesis.epi_origin)
        score = w[0] * nov + w[1] * ten + w[2] * coh + w[3] * res
        out = np.where(score >= thr, 2, np.where(score >= 0.5 * thr, 1, 0))
        return out

    def step(self, m, S_env, cfg, P, lev, seed, record=False):
        """One month for this part using ONLY local state + the Nexus peer summary S_env."""
        st = self.state; ids = self.ids
        # --- detach pulse for newly shed cells (primary shedding): Levy +7
        new = (st == PENDING) & (self.shed_month == m)
        if new.any():
            st[new] = CIRC; self.levy.add("detach", int(new.sum()))
            if record: self.events += [(m, "detach", int(i), -1) for i in ids[new]]
        RS = S_env.get("reseed")
        if RS is not None:                          # layer 5: overt lesions shed new circulating cells (Levy +7 each)
            oi = np.nonzero(st == OVERT)[0]
            if len(oi) and self.n_children < RS["max_children"]:
                u = U(seed, ids[oi], m, 30); kids = [poisson_inv(float(x), RS["rate"]) for x in u]
                if sum(kids):
                    par = np.repeat(oi, kids); j = np.concatenate([np.arange(k) for k in kids])
                    with np.errstate(over="ignore"):
                        nid = (ids[par] * np.uint64(0x9E3779B97F4A7C15) + np.uint64(m) * np.uint64(0xBF58476D1CE4E5B9) + j.astype(np.uint64) * np.uint64(0x94D049BB133111EB))
                    nid = (nid >> np.uint64(2)) | np.uint64(1 << 62)
                    ci_ = P["cell_init"]
                    fit = self.fit[par] if RS["inherit_fit"] else U(seed, nid, 0, 3)
                    self.add_cells(nid, m, self.epi[par].copy(), fit.copy(), ci_["immune_evasion_lo"] + U(seed, nid, 0, 2) * ci_["immune_evasion_span"])
                    self.levy.add("detach", len(nid))
                    if record: self.events += [(m, "detach", int(i), -1) for i in nid]
                    st = self.state; ids = self.ids
        organs = cfg["organs"]; perm = cfg["perm_eff"](lev)   # np array of effective permissiveness per organ
        thr = S_env["thr"]
        SP = S_env.get("sp")        # biological sponge (None = off)
        W = P["levy_weights"]
        if SP is not None:
            # --- held cells: squeeze-out clearance (kill), then release at permeability
            hi = np.nonzero(st == SPONGE)[0]
            if len(hi):
                kill = U(seed, ids[hi], m, 20) < SP["kill"]
                ki = hi[kill]
                if len(ki):
                    np.add.at(self.sp_kill, self.sp_comp[ki].astype(int), self.sp_w[ki]); np.add.at(self.sp_nkill, self.sp_comp[ki].astype(int), 1)
                    st[ki] = CLEARED; self.levy.add("clear", len(ki)); self.cleared_by.setdefault("sponge", 0); self.cleared_by["sponge"] += len(ki)
                    self.cleared_by.setdefault("sponge_circ", 0); self.cleared_by["sponge_circ"] += int((self.sp_comp[ki] == 0).sum())
                    if record: self.events += [(m, "clear", int(ids[i]), -1 if self.sp_comp[i] == 0 else int(self.sp_comp[i]) - 1) for i in ki]
                hi = hi[~kill]
                rel = U(seed, ids[hi], m, 21) < np.asarray(SP["perm"])[self.sp_comp[hi].astype(int)]
                ri = hi[rel]
                if len(ri):
                    c = self.sp_comp[ri].astype(int)
                    np.add.at(self.sp_rel, c, self.sp_w[ri]); np.add.at(self.sp_nrel, c, 1)
                    st[ri] = np.where(c == 0, CIRC, DORM).astype(np.int8); self.sp_w[ri] = 0.0; self.sp_comp[ri] = -1
                    self.sp_released_flag[ri] = True
            # --- membrane-gated entry of circulating cells into the circulation reservoir (compartment 0)
            ci0 = np.nonzero(st == CIRC)[0]
            ci0 = ci0[self.shed_month[ci0] < m] if SP.get("skip_new", False) else ci0
            if len(ci0) and SP["avail"][0] > 0:
                ent = U(seed, ids[ci0], m, 22) < SP["circ_gate"] * SP["avail"][0]
                ei = ci0[ent]
                if len(ei):
                    st[ei] = SPONGE; self.sp_comp[ei] = 0; self.sp_w[ei] = W["detach"]
                    self.sp_abs[0] += W["detach"] * len(ei); self.sp_nabs[0] += len(ei)
        # --- circulating cells
        ci = np.nonzero(st == CIRC)[0]
        if len(ci):
            evn = (self.ev[ci] - P["cell_init"]["immune_evasion_lo"]) / P["cell_init"]["immune_evasion_span"]
            pc = np.minimum(0.99, P["circ_clear_p"] * lev["circ_clear_mult"] * (1 - 0.5 * evn) * S_env["imm"]) if "imm" in S_env else np.minimum(0.99, P["circ_clear_p"] * lev["circ_clear_mult"] * (1 - 0.5 * evn))
            clr = U(seed, ids[ci], m, 10) < pc
            if clr.any():
                st[ci[clr]] = CLEARED; self.levy.add("clear", int(clr.sum())); self.cleared_by["circ"] += int(clr.sum())
                if record: self.events += [(m, "clear", int(i), -1) for i in ids[ci[clr]]]
            rem = ci[~clr]
            if len(rem):
                arr = U(seed, ids[rem], m, 11) < P["arrest_p"]
                ai = rem[arr]
                if len(ai):
                    arr = cfg["arr_eff"](lev, perm)
                    cum = np.cumsum(arr / arr.sum())
                    org = np.minimum(np.searchsorted(cum, U(seed, ids[ai], m, 12), side="right"), len(perm) - 1)
                    g = self._gate(ai, perm[org], S_env, seed, m, 12, thr)
                    self.ledger_gate["recycle"] += int((g == 0).sum()); self.ledger_gate["buffer"] += int((g == 1).sum())
                    self.ledger_gate["commit"] += int((g == 2).sum())
                    rec = ai[g == 0]
                    if len(rec):
                        st[rec] = CLEARED; self.levy.add("clear", len(rec)); self.cleared_by["recycle"] += len(rec)
                        if record: self.events += [(m, "recycle", int(i), -1) for i in ids[rec]]
                    cm = g == 2; ci2 = ai[cm]; o2 = org[cm]
                    if len(ci2):
                        fo = self.fit[ci2] * perm[o2] * (P["fit_mix"][0] + P["fit_mix"][1] * self.epi[ci2])
                        ok = fo >= P["seed_threshold"]
                        bad = ci2[~ok]
                        if len(bad):
                            st[bad] = LOST; self.levy.add("fail", len(bad)); self.lost_seed += len(bad)
                            if record: self.events += [(m, "fail", int(i), int(o)) for i, o in zip(ids[bad], o2[~ok])]
                        good = ci2[ok]
                        if len(good):
                            st[good] = DORM; self.organ[good] = o2[ok]; self.d[good] = P["dormancy"]["initial_depth"]; self.was_dorm[good] = True
                            for o in o2[ok]: self.heat[int(o)] = self.heat.get(int(o), 0.0) + 0.1
        # --- dormant cells
        di = np.nonzero(st == DORM)[0]
        if len(di):
            evn = (self.ev[di] - P["cell_init"]["immune_evasion_lo"]) / P["cell_init"]["immune_evasion_span"]
            pdc = np.minimum(0.99, P["dorm_clear_p"] * lev["dorm_clear_mult"] * (1 - 0.5 * evn))
            if "imm" in S_env: pdc = np.minimum(0.99, pdc * S_env["imm"])
            NI = S_env.get("niche")
            if NI is not None and NI["open"]:
                prot = self.organ[di] == cfg["pref_idx"]; pdc = np.where(prot, pdc * (1 - NI["protection"]), pdc)
            clr = U(seed, ids[di], m, 13) < pdc
            if clr.any():
                st[di[clr]] = CLEARED; self.levy.add("clear", int(clr.sum())); self.cleared_by["dorm"] += int(clr.sum())
                if record: self.events += [(m, "clear", int(i), int(o)) for i, o in zip(ids[di[clr]], self.organ[di[clr]])]
            di = di[~clr]
        if len(di):
            mt = lev["dorm_maintenance"]
            self.d[di] = np.minimum(1.0, self.d[di] + P["dormancy"]["restore_rate"] * mt * (1 - self.d[di]))
            if NI is not None and NI["open"]:
                pr = self.organ[di] == cfg["pref_idx"]; self.d[di[pr]] = np.minimum(1.0, self.d[di[pr]] + NI["restore_bonus"])
            o = self.organ[di].astype(int)
            h = P["exit_p"] * self.epi[di] * (1 - mt) * (1.25 - self.d[di]) * (0.4 + perm[o])
            wake = U(seed, ids[di], m, 14) < np.minimum(1.0, h)
            wi = di[wake]
            if len(wi):
                ow = self.organ[wi].astype(int)
                g = self._gate(wi, perm[ow], S_env, seed, m, 14, thr)
                self.ledger_gate["recycle"] += int((g == 0).sum()); self.ledger_gate["buffer"] += int((g == 1).sum())
                self.ledger_gate["commit"] += int((g == 2).sum())
                rec = wi[g == 0]
                if len(rec):
                    st[rec] = CLEARED; self.levy.add("clear", len(rec)); self.cleared_by["recycle"] += len(rec)
                    if record: self.events += [(m, "recycle", int(ids[i]), int(self.organ[i])) for i in rec]
                cm = wi[g == 2]
                if len(cm):                                  # spontaneous exit attempt: Levy +4
                    self.levy.add("exit", len(cm)); self.d[cm] *= P["dormancy"]["exit_factor"]
                    if record: self.events += [(m, "exit", int(ids[i]), int(self.organ[i])) for i in cm]
                    if SP is not None:                       # organ reservoir soaks up the exit attempt (membrane-gated, capacity-limited)
                        oc0 = self.organ[cm].astype(int)
                        av = np.asarray(SP["avail"])[1 + oc0]
                        ent = U(seed, ids[cm], m, 23) < SP["dorm_gate"] * av
                        ei = cm[ent]
                        if len(ei):
                            st[ei] = SPONGE; self.sp_comp[ei] = (1 + self.organ[ei]).astype(np.int8); self.sp_w[ei] = W["exit"]
                            np.add.at(self.sp_abs, 1 + self.organ[ei].astype(int), W["exit"]); np.add.at(self.sp_nabs, 1 + self.organ[ei].astype(int), 1)
                        cm = cm[~ent]
                if len(cm):
                    oc = self.organ[cm].astype(int)
                    fo = self.fit[cm] * perm[oc] * (P["fit_mix"][0] + P["fit_mix"][1] * self.epi[cm])
                    thr_c = np.where(oc == cfg["pref_idx"], P["col_threshold_pref"], P["col_threshold_other"]) + lev["colonization_barrier"]
                    if cfg.get("ecm_shift") is not None: thr_c = thr_c + cfg["ecm_shift"][oc]
                    succ = (fo > thr_c) & (U(seed, ids[cm], m, 15) < P["col_accept"])
                    s_i = cm[succ]
                    if len(s_i):
                        st[s_i] = OVERT; self.levy.add("colonize", len(s_i)); self.sp_dorm_released_to_overt += int(self.sp_released_flag[s_i].sum())
                        for o_ in self.organ[s_i]:
                            self.first_col.setdefault(int(o_), m)
                            self.organ_colonized[int(o_)] = self.organ_colonized.get(int(o_), 0) + 1
                            self.heat[("col", int(o_))] = self.heat.get(("col", int(o_)), 0) + 1
                        if record: self.events += [(m, "colonize", int(ids[i]), int(self.organ[i])) for i in s_i]
                    f_i = cm[~succ]
                    if len(f_i):
                        self.levy.add("fail", len(f_i)); self.col_fail += len(f_i)
                        self.d[f_i] = np.minimum(1.0, self.d[f_i] + P["dormancy"]["fail_gain"])
                        if record: self.events += [(m, "fail", int(ids[i]), int(self.organ[i])) for i in f_i]

# ------------------------------------------------------------------ system driver
def make_cfg(name, P):
    c = P["cancers"][name]; organs = list(c["organ_permissiveness"]); base = np.array([c["organ_permissiveness"][o] for o in organs])
    pref_idx = organs.index(c["preferred"]) if c.get("preferred") in organs else int(np.argmax(base))   # optional explicit preferred organ (multidb); default unchanged
    def perm_eff(lev):
        p = base * lev["organ_perm_scale"]; p = p.copy(); p[pref_idx] *= lev["pref_perm_scale"]; return np.clip(p, 1e-6, 1.0)
    arrival = c.get("organ_arrival")
    if arrival is None:
        def arr_eff(lev, perm): return perm                      # original behavior: routing follows permissiveness
    else:
        A = np.array([float(arrival[o]) for o in organs])
        def arr_eff(lev, perm): return A                         # split: routing by arrival weights, lever-independent
    ecm_shift = None
    if LY.get(P, "ecm"):                                         # layer 4c: ECM stiffness reweights arrest routing and shifts colonization threshold
        _arr0 = arr_eff
        def arr_eff(lev, perm, _a=_arr0): return LY.ecm_arrival(P, organs, _a(lev, perm))
        ecm_shift = LY.ecm_col_shift(P, organs)
    return dict(name=name, organs=organs, perm_eff=perm_eff, arr_eff=arr_eff, pref_idx=pref_idx, preferred=organs[pref_idx], seed=c["seed"], ecm_shift=ecm_shift)

def make_env(S, P, lev):
    n, s = S
    mean_epi = (s / n / 1e6) if n else Genesis.epi_origin
    rest = n > P["homeostasis"]["rest_load"]
    H = max(0.2, min(1.0, 1 - n / (2.0 * P["homeostasis"]["rest_load"])))
    vt = lev["valuation_threshold"] if lev["valuation_threshold"] is not None else P["salience"]["valuation_threshold"]
    thr = vt + (P["homeostasis"]["rest_bump"] if rest else 0.0)
    w = np.array(P["salience"]["weights_tension"] if (1 - H) > P["salience"]["tension_hi"] else P["salience"]["weights"]); w = w / w.sum()
    return dict(mean_epi=mean_epi, H=H, rest=rest, thr=thr, w=w)

def shed_schedule(cfg, seed, P, lev, base_lev):
    """Primary 'Genesis' part: number of cells shed per month (Poisson inverted from a counter-based uniform)."""
    out = []
    for m in range(1, P["months"] + 1):
        L = lever_at(base_lev, lev, m)
        u = float(U(seed, np.array([0xFFFFFF]), m, 99)[0])
        out.append(poisson_inv(u, P["shed_rate"] * L["shed_mult"]))
    return out

def _sponge_cfg(P, lev):
    sp = P.get("sponge")
    if not sp or not sp.get("enabled"): return None
    q = dict(sp)
    for k in ("circ_gate", "dorm_gate", "permeability", "capacity", "kill", "deform"):   # sponge levers (multipliers / overrides)
        if lev.get("sp_" + k) is not None: q[k] = lev["sp_" + k]
    return q

def run(name, seed, P, lever=None, mode="whole", K=4, record=False, isolate=None, sig=False, observers=None):
    import layers as _LN; P = _LN.normalize(P)   # v4: unified layer switches (no-op for old-style configs)
    """mode: 'whole' (one part = whole system) or 'decomposed' (K independent parts, recombined each month).
       isolate=(part, m0, m1): part's summary is withheld from the Nexus during months m0..m1 (degraded link)."""
    lev = dict(NEUTRAL); lev.update(lever or {}); base_lev = dict(NEUTRAL)
    cfg = make_cfg(name, P); sd = seed if seed is not None else cfg["seed"]
    nshed = shed_schedule(cfg, sd, P, lev, base_lev)
    ids, sm = [], []
    for m, n in enumerate(nshed, start=1):
        for j in range(n): ids.append(m * 4096 + j); sm.append(m)
    ids = np.array(ids, dtype=np.uint64); sm = np.array(sm, dtype=np.int32)
    nparts = 1 if mode == "whole" else K
    pidx = (sm + (ids % 4096).astype(np.int32)) % nparts if len(ids) else np.zeros(0, dtype=int)
    parts = [Part(k, ids[pidx == k], sm[pidx == k], sd, P) for k in range(nparts)]
    nexus = Nexus(); genesis = Genesis(); nexus.register("genesis", genesis.mirror(name, sd))
    S = (0, 0); summaries = {}
    observers = observers or []
    spc0 = _sponge_cfg(P, lev)
    if spc0 is not None:
        sp_cap = np.full(NCOMP, float(spc0["capacity"]) * LY.sponge_capacity_scale(P)); sp_fill = np.zeros(NCOMP); sp_load = np.zeros(NCOMP)
        sp_trace = []; sp_hardcap_hits = np.zeros(NCOMP, dtype=np.int64); sp_cap_max = sp_cap.copy()
    levy_prev = [0.0] * len(parts); heat_prev = [0.0] * len(parts)
    L_imm = LY.get(P, "immune"); L_ni = LY.get(P, "niche"); L_rs = LY.get(P, "reseed"); L_heat = LY.get(P, "heat")
    niche_occ = 0; fill_prev2 = np.zeros(NCOMP)
    heat = LY.HeatField(L_heat, NCOMP) if (L_heat and spc0 is not None) else None
    for m in range(1, P["months"] + 1):
        L = lever_at(base_lev, lev, m); env = make_env(S, P, L)
        if spc0 is not None:
            spc = _sponge_cfg(P, L)
            gf = LY.sponge_gate_factor(P, S[0], P["homeostasis"]["rest_load"])
            env["sp"] = dict(avail=LY.sponge_avail(P, sp_fill, sp_cap), circ_gate=min(1.0, spc["circ_gate"] * gf), dorm_gate=min(1.0, spc["dorm_gate"] * gf),
                             perm=np.minimum(1.0, spc["permeability"] * LY.sponge_perm_factor(P, sp_fill, sp_cap, fill_prev2)), kill=spc["kill"], skip_new=spc.get("skip_new", False))
        if L_imm: env["imm"] = LY.immune_factor(P, S[0])
        if L_ni: env["niche"] = dict(open=niche_occ < L_ni["niche_slots"], protection=L_ni["protection"], restore_bonus=L_ni["restore_bonus"])
        if L_rs: env["reseed"] = L_rs
        for p in parts: p.step(m, env, cfg, P, L, sd, record)
        tot_n = tot_s = 0; fill = np.zeros(NCOMP); part_n = []; withheld = []
        for p in parts:
            n, s = p.summary(); part_n.append(n)
            if isolate and p.pid == isolate[0] and isolate[1] <= m <= isolate[2]:
                nexus.metrics["isolations"] += 1; withheld.append(p.pid); continue          # isolated: link down, summary withheld
            tot_n += n; tot_s += s
            if spc0 is not None: fill += p.sponge_fill()
        S = (tot_n, tot_s); nexus.telemeter(m, dict(n_active=S[0], sum_epi_int=S[1]))
        if spc0 is not None:
            # deformable body: capacity stretches toward HardCapIntegration under sustained load and relaxes back when load falls
            cap0 = float(spc["capacity"]) * LY.sponge_capacity_scale(P); hard = cap0 * float(spc["hardcap_mult"]); rr = LY.sponge_relax(P)
            sp_load = 0.8 * sp_load + 0.2 * np.minimum(1.0, fill / sp_cap)
            target = np.clip(cap0 * (1.0 + float(spc["deform"]) * sp_load * (float(spc["hardcap_mult"]) - 1.0)), cap0, hard)
            sp_cap = sp_cap + rr * (target - sp_cap); sp_cap = np.clip(sp_cap, cap0, hard); sp_cap_max = np.maximum(sp_cap_max, sp_cap)
            sp_hardcap_hits += (fill >= hard - 1e-9).astype(np.int64)
            fill_prev2 = sp_fill; sp_fill = fill; sp_trace.append((fill / sp_cap).round(6).tolist())      # heat-trace: visible moisture gradient
            if heat is not None: heat.step(fill / sp_cap)
        if L_ni:
            niche_occ = sum(int(((p.state == DORM) & (p.organ == cfg["pref_idx"])).sum()) for p in parts
                            if not (isolate and p.pid == isolate[0] and isolate[1] <= m <= isolate[2]))
        if observers:   # read-only observers: copies only
            lv = [p.levy.total() for p in parts]; ht = [float(sum(v for k, v in p.heat.items())) for p in parts]
            snap = dict(m=m, part_n=list(part_n), nexus_n=int(S[0]), withheld=list(withheld), levy_inc=[a - b for a, b in zip(lv, levy_prev)],
                        heat_inc=[a - b for a, b in zip(ht, heat_prev)], load=float(sum(part_n)) / P["homeostasis"]["rest_load"],
                        thr=float(env["thr"]), census=[np.bincount((p.state + 1).astype(int), minlength=7).tolist() for p in parts],
                        col_fail=sum(p.col_fail for p in parts), pref_idx=cfg["pref_idx"],
                        organ_hist=np.bincount(np.concatenate([p.organ[(p.state == DORM)] for p in parts]).astype(int) if parts else np.zeros(0, int), minlength=4).tolist())
            levy_prev = lv; heat_prev = ht
            for ob in observers: ob.step(snap)
    res = recombine(parts, cfg, P, nexus, genesis, sd, sum(len(p.ids) for p in parts), record, name, sig)
    res["shed_secondary"] = sum(p.n_children for p in parts)
    if heat is not None:
        H = np.array(heat.trace); res["heat_peak"] = "|".join(f"{x:.4f}" for x in H.max(axis=0)); res["heat_gradient_peak"] = float((H.max(axis=1) - H.min(axis=1)).max())
    if spc0 is not None:
        tr = np.array(sp_trace)
        res["sp_fill_m12"] = "|".join(f"{x:.4f}" for x in tr[11]); res["sp_fill_m60"] = "|".join(f"{x:.4f}" for x in tr[59])
        res["sp_fill_m120"] = "|".join(f"{x:.4f}" for x in tr[-1]); res["sp_fill_peak"] = "|".join(f"{x:.4f}" for x in tr.max(axis=0))
        res["sp_fill_mean"] = "|".join(f"{x:.4f}" for x in tr.mean(axis=0)); res["sp_hardcap_months"] = "|".join(str(int(x)) for x in sp_hardcap_hits)
        res["sp_cap_max_ratio"] = float((sp_cap_max / float(spc0["capacity"])).max())
        res["_sp_trace"] = tr
    for ob in observers: ob.finish(res)
    return res

def recombine(parts, cfg, P, nexus, genesis, seed, n_shed, record, name, sig=False):
    W = P["levy_weights"]
    counts = {k: sum(p.levy.counts[k] for p in parts) for k in KINDS}
    levy_running = sum(p.levy.total() for p in parts)
    levy_counts = sum(W[k] * counts[k] for k in KINDS)
    state = np.concatenate([p.state for p in parts]) if parts else np.zeros(0)
    d = np.concatenate([p.d for p in parts]); organ = np.concatenate([p.organ for p in parts])
    n_circ = int((state == CIRC).sum()); n_dorm = int((state == DORM).sum()); n_overt = int((state == OVERT).sum())
    n_clr = int((state == CLEARED).sum()); n_lost = int((state == LOST).sum()); n_sp = int((state == SPONGE).sum())
    spc_all = np.concatenate([p.sp_comp for p in parts]) if parts else np.zeros(0)
    dorm_high = int(((state == DORM) & (d > P["dormancy"]["high_cutoff"])).sum())
    col_org = {}; heat_col = {}
    for p in parts:
        for o, c in p.organ_colonized.items(): col_org[o] = col_org.get(o, 0) + c
        for k, v in p.heat.items():
            if isinstance(k, tuple): heat_col[k[1]] = heat_col.get(k[1], 0) + v
    census_org = {int(o): int(((state == OVERT) & (organ == o)).sum()) for o in set(organ[state == OVERT].tolist())}
    # mesh consensus: keep colonizations only where event ledger, heat-trace layer and cell census agree
    agree = {o: (col_org.get(o, 0) == census_org.get(o, 0) == int(heat_col.get(o, 0))) for o in set(col_org) | set(census_org)}
    consensus_ok = all(agree.values())
    census_ok = (n_shed == n_circ + n_dorm + n_overt + n_clr + n_lost + n_sp) and counts["detach"] == n_shed
    sp_abs = sum(p.sp_abs for p in parts); sp_rel = sum(p.sp_rel for p in parts); sp_kill = sum(p.sp_kill for p in parts)
    sp_held = sum(p.sponge_fill() for p in parts)
    sponge_ok = bool(np.all(np.abs(sp_abs - sp_rel - sp_kill - sp_held) < 1e-6))   # sponge conservation: absorbed = released + squeezed-out + held
    levy_ok = abs(levy_running - levy_counts) < 1e-9
    nexus.metrics["reconciliations"] += 1
    pref = cfg["pref_idx"]
    overt_pref = col_org.get(pref, 0)
    res = dict(cancer=name, seed=seed, preferred=cfg["preferred"], shed=n_shed, cleared=n_clr, lost_failed_seeding=n_lost,
               circ_alive=n_circ, dorm_alive=n_dorm, dorm_high=dorm_high, overt=n_overt, overt_preferred=overt_pref,
               overt_other=n_overt - overt_pref, levy=levy_running,
               ev_clear=counts["clear"], ev_detach=counts["detach"], ev_fail=counts["fail"], ev_colonize=counts["colonize"], ev_exit=counts["exit"],
               clr_circ=sum(p.cleared_by["circ"] for p in parts), clr_dorm=sum(p.cleared_by["dorm"] for p in parts),
               clr_recycle=sum(p.cleared_by["recycle"] for p in parts),
               gate_recycle=sum(p.ledger_gate["recycle"] for p in parts), gate_buffer=sum(p.ledger_gate["buffer"] for p in parts),
               gate_commit=sum(p.ledger_gate["commit"] for p in parts),
               census_ok=census_ok, levy_ok=levy_ok, consensus_ok=consensus_ok, parts=len(parts),
               sponge_alive=n_sp, sponge_circ_held=int(((state == SPONGE) & (spc_all == 0)).sum()), sponge_dorm_held=int(((state == SPONGE) & (spc_all > 0)).sum()),
               ever_dorm_cells=int(sum(p.was_dorm.sum() for p in parts)),
               clr_sponge=sum(p.cleared_by.get("sponge", 0) for p in parts), clr_sponge_circ=sum(p.cleared_by.get("sponge_circ", 0) for p in parts),
               sp_abs_levy=float(sp_abs.sum()), sp_rel_levy=float(sp_rel.sum()), sp_kill_levy=float(sp_kill.sum()), sp_held_levy=float(sp_held.sum()),
               sp_n_abs_circ=int(sum(p.sp_nabs[0] for p in parts)), sp_n_abs_dorm=int(sum(p.sp_nabs[1:].sum() for p in parts)),
               sp_n_rel=int(sum(p.sp_nrel.sum() for p in parts)), sp_rel_dorm_to_overt=int(sum(p.sp_dorm_released_to_overt for p in parts)),
               sponge_ok=sponge_ok)
    fc = {}
    for p in parts:
        for o, mm in p.first_col.items(): fc[o] = min(fc.get(o, 10**9), mm)
    res["overt_org"] = "|".join(str(col_org.get(i, 0)) for i in range(len(cfg["organs"])))
    if fc:
        m0 = min(fc.values()); res["first_overt_month"] = int(m0); res["first_overt_organ"] = cfg["organs"][min(o for o, v in fc.items() if v == m0)]
    else:
        res["first_overt_month"] = -1; res["first_overt_organ"] = ""
    if sig:   # canonical per-cell signature, independent of how cells were partitioned
        import hashlib
        allids = np.concatenate([p.ids for p in parts]); o = np.argsort(allids, kind="stable")
        res["_sig"] = hashlib.sha1(allids[o].tobytes() + state[o].tobytes() + organ[o].tobytes() + np.rint(d[o] * 1e9).astype(np.int64).tobytes()).hexdigest()
    if record:
        evs = sorted([e for p in parts for e in p.events], key=lambda e: (e[0], e[2], e[1]))
        res["_events"] = evs; res["_levy_from_events"] = None
        kmap = {"recycle": "clear"}
        res["_levy_from_events"] = sum(W[kmap.get(k, k)] for _, k, _, _ in evs)
        # transcriber/dictator chronicle of critical events
        names = {i: o for i, o in enumerate(cfg["organs"])}
        res["_chronicle"] = [f"[Dictator t={m:03d}] cell {i} {k.upper()}" + (f" @{names[o]}" if o >= 0 else "")
                             for m, k, i, o in evs if k in ("colonize", "exit", "recycle")]
        shed_ids = set(i for _, k, i, _ in evs if k == "detach")
        res["_genesis_closed"] = all(i in shed_ids for _, _, i, _ in evs)   # every history mirrors back to origin
    return res

RECON_KEYS = ["shed", "cleared", "lost_failed_seeding", "circ_alive", "dorm_alive", "dorm_high", "overt", "overt_preferred",
              "levy", "ev_clear", "ev_detach", "ev_fail", "ev_colonize", "ev_exit", "sponge_alive", "ever_dorm_cells", "sp_abs_levy", "sp_n_rel"]
def reconcile_whole_vs_parts(a, b):
    """Delta reconciliation: decomposed (b) vs whole-system (a). All deltas 0 and equal cell signatures = consistent."""
    delta = {k: b[k] - a[k] for k in RECON_KEYS}
    delta["sig_equal"] = (a.get("_sig") == b.get("_sig"))
    delta["consistent"] = all(delta[k] == 0 for k in RECON_KEYS) and delta["sig_equal"]
    return delta
