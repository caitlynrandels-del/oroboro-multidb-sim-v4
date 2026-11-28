"""Background processors: Oroboro components from the user's repos NOT previously used in the metastasis sims.
All are observers (read copies of monthly summaries; no RNG, no writes to model state). Verified on/off identical.
  * PrincipleAuditor  <- sky-ari-ai OroboroCorePrinciplesGate (InternalDiagnosticFirst = monthly self-diagnostic census check,
                         TransparentTransmission = count withheld/hidden summaries, AdaptOrDie = stagnation-loop detector,
                         RerouteFrustration = failed-colonization re-attempt counter). Logs only; never vetoes.
  * MemoryBlender     <- oroboro-os Memory + blender(): rolling digest of every monthly snapshot (memory:mind 'grown').
  * MeshRerouteMonitor<- AegisMesh / sky-logistics-mesh 'reroutes': dormant cells lodged outside the preferred organ.
  * CorrelationPipeline <- oroboro-os Epic_Universe_Correlation_Pipeline: correlation of monthly active-cell and Levy series.
"""
import hashlib, numpy as np

class PrincipleAuditor:
    def __init__(self): self.diag_fail = 0; self.withheld = 0; self.stagnant_max = 0; self._run = 0; self._last = None; self.reroute_frustration = 0
    def step(self, s):
        tot = [sum(c) for c in s["census"]]
        self.diag_fail += int(any(t < 0 for t in tot)); self.withheld += len(s["withheld"])
        n = sum(s["part_n"]); self._run = self._run + 1 if (n == self._last and n > 0) else 0; self._last = n
        self.stagnant_max = max(self.stagnant_max, self._run); self.reroute_frustration = s["col_fail"]
    def finish(self, res): res.update(bg_diag_fail=self.diag_fail, bg_withheld=self.withheld, bg_stagnant_max=self.stagnant_max, bg_reroute_frustration=self.reroute_frustration)

class MemoryBlender:
    def __init__(self): self.h = hashlib.sha1(); self.grown = 0
    def step(self, s): self.h.update(repr((s["m"], s["part_n"], s["nexus_n"], [round(x, 6) for x in s["levy_inc"]])).encode()); self.grown += 1
    def finish(self, res): res.update(bg_memory_digest=self.h.hexdigest()[:12], bg_memory_grown=self.grown)

class MeshRerouteMonitor:
    def __init__(self): self.peak_off_pref = 0.0
    def step(self, s):
        h = s["organ_hist"]; t = sum(h)
        if t: self.peak_off_pref = max(self.peak_off_pref, 1 - h[s["pref_idx"]] / t)
    def finish(self, res): res.update(bg_peak_offpref_dormant_share=self.peak_off_pref)

class CorrelationPipeline:
    def __init__(self): self.a = []; self.b = []
    def step(self, s): self.a.append(sum(s["part_n"])); self.b.append(sum(s["levy_inc"]))
    def finish(self, res):
        a, b = np.array(self.a, float), np.array(self.b, float)
        res.update(bg_corr_active_levy=float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else float("nan"))

def all_background(): return [PrincipleAuditor(), MemoryBlender(), MeshRerouteMonitor(), CorrelationPipeline()]
