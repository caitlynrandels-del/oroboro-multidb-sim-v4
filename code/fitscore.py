"""Composite calibration loss (mean squared z-score over public-data targets). Tolerances are analyst choices (assumptions)."""
import math, numpy as np
from mdb import CAN, TG
PRI = TG["prior"]; INC = PRI["incidence"]
TOL = dict(circ_loss=0.02, ever_dorm=0.03, p_dtc=0.03, tvd=0.05, ge2=0.05)
def terms(A, pooled, organ_key="organ_share_involvement"):
    """A: per-type eval dict (calibrate_v4.evaluate); pooled: dict(circ_loss, ever_dorm)."""
    z = {"circ_loss": (pooled["circ_loss"] - PRI["T_CIRC_LOSS"]) / TOL["circ_loss"],
         "ever_dorm": (pooled["ever_dorm"] - PRI["T_EVER_DORM"]) / TOL["ever_dorm"],
         "p_dtc[ER+ Breast]": (A["ER+ Breast"]["p_dtc"] - PRI["T_DTC"]) / TOL["p_dtc"]}
    for c in CAN:
        if INC[c]:
            h, t, lo, hi, _ = INC[c]; m = A[c]["p_ov60"] if h == 60 else A[c]["p_ov120"]; z[f"inc[{c}]"] = (m - t) / ((hi - lo) / 4)
        sh = A[c]["share"] if organ_key == "organ_share_involvement" else A[c]["first_share"]
        if not any(math.isnan(v) for v in sh.values()):
            z[f"tvd[{c}]"] = 0.5 * sum(abs(sh[o] - TG[organ_key][c][o]) for o in TG[organ_key][c]) / TOL["tvd"]
        if not math.isnan(A[c]["frac_ge2"]):
            z[f"ge2[{c}]"] = (A[c]["frac_ge2"] - TG["multi_organ"][c]["frac_ge2_among_any_model_organ"]) / TOL["ge2"]
    return z
def loss(A, pooled, organ_key="organ_share_involvement"):
    z = terms(A, pooled, organ_key); return float(np.mean([v * v for v in z.values()])), z
