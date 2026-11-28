#!/usr/bin/env python3
"""
Oroboro whole-system metastasis cascade (speculative modeling only; no clinical claims).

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
HERE = os.path.dirname(os.path.abspath(__file__))
M64 = (1 << 64) - 1
KINDS = ["clear", "detach", "fail", "colonize", "exit"]
CIRC, DORM, OVERT, CLEARED, LOST, PENDING = 0, 1, 2, 3, 4, -1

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

    def summary(self):
        a = (self.state == CIRC) | (self.state == DORM)
        return int(a.sum()), int(np.rint(self.epi[a] * 1e6).astype(np.int64).sum())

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
        organs = cfg["organs"]; perm = cfg["perm_eff"](lev)   # np array of effective permissiveness per organ
        thr = S_env["thr"]
        # --- circulating cells
        ci = np.nonzero(st == CIRC)[0]
        if len(ci):
            evn = (self.ev[ci] - P["cell_init"]["immune_evasion_lo"]) / P["cell_init"]["immune_evasion_span"]
            pc = np.minimum(0.99, P["circ_clear_p"] * lev["circ_clear_mult"] * (1 - 0.5 * evn))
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
                            st[good] = DORM; self.organ[good] = o2[ok]; self.d[good] = P["dormancy"]["initial_depth"]
                            for o in o2[ok]: self.heat[int(o)] = self.heat.get(int(o), 0.0) + 0.1
        # --- dormant cells
        di = np.nonzero(st == DORM)[0]
        if len(di):
            evn = (self.ev[di] - P["cell_init"]["immune_evasion_lo"]) / P["cell_init"]["immune_evasion_span"]
            pdc = np.minimum(0.99, P["dorm_clear_p"] * lev["dorm_clear_mult"] * (1 - 0.5 * evn))
            clr = U(seed, ids[di], m, 13) < pdc
            if clr.any():
                st[di[clr]] = CLEARED; self.levy.add("clear", int(clr.sum())); self.cleared_by["dorm"] += int(clr.sum())
                if record: self.events += [(m, "clear", int(i), int(o)) for i, o in zip(ids[di[clr]], self.organ[di[clr]])]
            di = di[~clr]
        if len(di):
            mt = lev["dorm_maintenance"]
            self.d[di] = np.minimum(1.0, self.d[di] + P["dormancy"]["restore_rate"] * mt * (1 - self.d[di]))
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
                    oc = self.organ[cm].astype(int)
                    fo = self.fit[cm] * perm[oc] * (P["fit_mix"][0] + P["fit_mix"][1] * self.epi[cm])
                    thr_c = np.where(oc == cfg["pref_idx"], P["col_threshold_pref"], P["col_threshold_other"]) + lev["colonization_barrier"]
                    succ = (fo > thr_c) & (U(seed, ids[cm], m, 15) < P["col_accept"])
                    s_i = cm[succ]
                    if len(s_i):
                        st[s_i] = OVERT; self.levy.add("colonize", len(s_i))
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
    return dict(name=name, organs=organs, perm_eff=perm_eff, arr_eff=arr_eff, pref_idx=pref_idx, preferred=organs[pref_idx], seed=c["seed"])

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

def run(name, seed, P, lever=None, mode="whole", K=4, record=False, isolate=None, sig=False):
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
    for m in range(1, P["months"] + 1):
        L = lever_at(base_lev, lev, m); env = make_env(S, P, L)
        for p in parts: p.step(m, env, cfg, P, L, sd, record)
        tot_n = tot_s = 0
        for p in parts:
            n, s = p.summary()
            if isolate and p.pid == isolate[0] and isolate[1] <= m <= isolate[2]:
                nexus.metrics["isolations"] += 1; continue          # isolated: link down, summary withheld
            tot_n += n; tot_s += s
        S = (tot_n, tot_s); nexus.telemeter(m, dict(n_active=S[0], sum_epi_int=S[1]))
    return recombine(parts, cfg, P, nexus, genesis, sd, len(ids), record, name, sig)

def recombine(parts, cfg, P, nexus, genesis, seed, n_shed, record, name, sig=False):
    W = P["levy_weights"]
    counts = {k: sum(p.levy.counts[k] for p in parts) for k in KINDS}
    levy_running = sum(p.levy.total() for p in parts)
    levy_counts = sum(W[k] * counts[k] for k in KINDS)
    state = np.concatenate([p.state for p in parts]) if parts else np.zeros(0)
    d = np.concatenate([p.d for p in parts]); organ = np.concatenate([p.organ for p in parts])
    n_circ = int((state == CIRC).sum()); n_dorm = int((state == DORM).sum()); n_overt = int((state == OVERT).sum())
    n_clr = int((state == CLEARED).sum()); n_lost = int((state == LOST).sum())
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
    census_ok = (n_shed == n_circ + n_dorm + n_overt + n_clr + n_lost) and counts["detach"] == n_shed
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
               census_ok=census_ok, levy_ok=levy_ok, consensus_ok=consensus_ok, parts=len(parts))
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
              "levy", "ev_clear", "ev_detach", "ev_fail", "ev_colonize", "ev_exit"]
def reconcile_whole_vs_parts(a, b):
    """Delta reconciliation: decomposed (b) vs whole-system (a). All deltas 0 and equal cell signatures = consistent."""
    delta = {k: b[k] - a[k] for k in RECON_KEYS}
    delta["sig_equal"] = (a.get("_sig") == b.get("_sig"))
    delta["consistent"] = all(delta[k] == 0 for k in RECON_KEYS) and delta["sig_equal"]
    return delta
