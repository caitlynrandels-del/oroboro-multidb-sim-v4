"""Sponge / absorption intermediary (Caitlyn Randels' Oroboro definition, 26 Nov 2026). Speculative modeling only.

Definition implemented (see ../SPONGE_MODULE.md for the full mapping):
  porous structure between independent reduced states (Parts) and their reconciled whole (Nexus recombination);
  absorbs local deltas / heat signatures / load / mesh noise without tight coupling; has capacity (saturation point =
  HardCapIntegration) and permeability (release rate); delta reconciliation squeezes out a coherent observable result.
  membrane/locking = outer skin (gated entry), Levy = measure of absorbed content, deformable (Flubber/Play-Doh) body =
  capacity stretches under sustained load up to HardCap, heat-trace = logged fill-level ("moisture") gradient.
  Not a replacement for Nexus or Genesis: it sits between them and never owns identity (Genesis) or registry (Nexus).

Two layers:
  1. BookkeepingSponge (this file): observer only. Soaks per-month deltas between sum-of-parts and the reconciled whole,
     the Levy increments, heat-trace increments and homeostatic load excess; releases at permeability into the
     reconciliation stream; at the end reconciliation squeezes out the remainder. Never touches model state or RNG.
  2. Biological buffer layer: implemented inside oro_cascade.Part.step / run (cell state SPONGE) and parameterised by
     P['sponge'] (DEFAULT_BIO below). Kept in the model file because it changes cell fates; documented here.
"""
import numpy as np

DEFAULT_BIO = dict(   # ALL values are assumptions (no public data measure them); swept in run_sweep_v3.py
    enabled=True,
    circ_gate=0.10,      # membrane: max monthly probability a circulating cell enters the circulation reservoir
    dorm_gate=0.50,      # membrane: max probability a committed dormant-exit attempt is soaked by its organ reservoir
    capacity=40.0,       # Levy units per compartment (= ~5-6 circulating cells at +7, 10 exit attempts at +4)
    hardcap_mult=3.0,    # HardCapIntegration = capacity x hardcap_mult (saturation point of the deformable body)
    deform=0.5,          # deformability: 0 = rigid, 1 = stretches fully to HardCap under sustained full load
    permeability=0.05,   # monthly release probability of each held cell (mean hold ~20 months)
    kill=0.0,            # monthly squeeze-out clearance of held cells (0 = pure buffer; >0 = filter)
)

CHANNELS = ("census_delta", "levy", "heat", "load")

class BookkeepingSponge:
    """Observer. Per channel: inflow_t = |delta_t|; absorbed = min(inflow, cap - fill); spill = rest (HardCap overflow);
    release = permeability x fill -> reconciliation stream. finish(): squeeze remaining fill. Checks conservation and that
    the reconciled Levy stream equals the model's Levy total."""
    def __init__(self, capacity=None, permeability=0.2, hardcap_mult=3.0, deform=0.5):
        self.cap0 = dict(census_delta=5.0, levy=50.0, heat=1.0, load=0.5) if capacity is None else dict(capacity)
        self.cap = dict(self.cap0); self.perm = permeability; self.hard = {k: v * hardcap_mult for k, v in self.cap0.items()}
        self.hm = hardcap_mult; self.deform = deform
        self.fill = {k: 0.0 for k in CHANNELS}; self.inflow = {k: 0.0 for k in CHANNELS}; self.out = {k: 0.0 for k in CHANNELS}
        self.spill = {k: 0.0 for k in CHANNELS}; self.load_ema = {k: 0.0 for k in CHANNELS}; self.trace = []; self.sat_months = {k: 0 for k in CHANNELS}
    def step(self, s):
        d = dict(census_delta=abs(sum(s["part_n"]) - s["nexus_n"]), levy=sum(s["levy_inc"]), heat=sum(s["heat_inc"]),
                 load=max(0.0, s["load"] - 1.0))
        row = {}
        for k in CHANNELS:
            x = float(d[k]); self.inflow[k] += x
            a = min(x, max(0.0, self.cap[k] - self.fill[k])); self.spill[k] += x - a; self.fill[k] += a
            r = self.perm * self.fill[k]; self.fill[k] -= r; self.out[k] += r
            if self.fill[k] >= self.cap[k] - 1e-12: self.sat_months[k] += 1
            self.load_ema[k] = 0.8 * self.load_ema[k] + 0.2 * min(1.0, self.fill[k] / self.cap[k])
            tgt = min(self.hard[k], self.cap0[k] * (1 + self.deform * self.load_ema[k] * (self.hm - 1)))
            self.cap[k] = max(self.cap0[k], self.cap[k] + 0.2 * (tgt - self.cap[k]))
            row[k] = self.fill[k] / self.cap[k]
        self.trace.append(row)
    def finish(self, res):
        sq = dict(self.fill)
        for k in CHANNELS: self.out[k] += self.fill[k]; self.fill[k] = 0.0     # delta reconciliation squeezes the sponge
        cons = all(abs(self.inflow[k] - self.out[k] - self.spill[k]) < 1e-6 for k in CHANNELS)
        levy_ok = abs(self.out["levy"] + self.spill["levy"] - res["levy"]) < 1e-6
        res.update(bk_conservation_ok=cons, bk_levy_matches_model=levy_ok, bk_squeezed_census=sq["census_delta"], bk_spill_levy=self.spill["levy"],
                   bk_inflow_census=self.inflow["census_delta"], bk_sat_months_levy=self.sat_months["levy"], bk_sat_months_census=self.sat_months["census_delta"],
                   bk_peak_fill_levy=max(r["levy"] for r in self.trace) if self.trace else 0.0)
        self.result = res
