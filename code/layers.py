"""Optional domain layers (each switchable; P['layers'][name]['enabled']). Absent/disabled -> model identical to v3 core.
EVERY numeric value below is an ASSUMPTION (no verified published value was used); the layer *structure* follows standard
concepts named in LAYERS.md. Layers 1-2 act only on the biological sponge (no effect when the sponge is off, by design);
layer 3 is observational (heat-trace field); layers 4a-4c and 5 act on cell fates.
"""
import numpy as np

DEFAULTS = {
 # (1) materials-science sponge body
 "materials": dict(enabled=True, porosity=0.7, porosity_ref=0.5,   # effective capacity = capacity * porosity / porosity_ref
                   sat_exponent=2.0,                                # saturation curve: availability = 1 - (fill/cap)^n (n=1 is the core linear rule)
                   hysteresis=0.5,                                  # release x(1-h) while wetting (fill rising), x(1+h) while draining
                   elasticity=0.5),                                 # capacity relaxation/stretch rate per month = 0.4*elasticity (core uses 0.2)
 # (2) physics of absorption / release
 "physics": dict(enabled=True, pressure_k=1.0,                      # entry gate x (1 + k * circulating load / rest_load), capped x3
                 diffusion_D=1.0,                                   # release x max(0, 1 + D*(own fill fraction - mean fill fraction))
                 compression_k=2.0),                                # release x (1 + k * max(0, fill/cap - 1)) (over-full sponge is squeezed)
 # (3) heat-transfer analogy for the heat-trace (observational only)
 "heat": dict(enabled=True, diffusion=0.2, dissipation=0.1),
 # (4a) immune surveillance with exhaustion (density-dependent)
 "immune": dict(enabled=True, boost=1.0, exhaustion_K=5.0),        # circ & dormant clearance x (1 + boost/(1 + active/K))
 # (4b) stromal / niche support in the preferred organ (capacity-limited niche)
 "niche": dict(enabled=True, protection=0.5, niche_slots=5.0,      # dormant clearance x (1-protection) in preferred organ while occupancy < slots
               restore_bonus=0.02),                                 # extra dormancy-depth restoration per month for protected cells
 # (4c) ECM stiffness (ordinal, assumed) affecting arrest routing and colonization threshold
 "ecm": dict(enabled=True, stiffness={"bone": 1.0, "skin": 0.5, "liver": 0.4, "lung": 0.3, "lymph": 0.2, "peritoneum": 0.2, "brain": 0.1},
             arrest_k=0.5, colonize_k=0.05),                        # arrival x (1 + arrest_k*(s - mean s)); col threshold - colonize_k*(s - mean s)/sd
 # (5) secondary seeding (metastasis-from-metastasis): overt lesions shed new circulating cells
 "reseed": dict(enabled=True, rate=0.02, inherit_fit=True, max_children=200),   # Poisson(rate) cells / overt lesion / month
}
NAMES = list(DEFAULTS)

def get(P, name):
    L = (P.get("layers") or {}).get(name)
    return L if (L and L.get("enabled")) else None

# ---------- layer 1/2 helpers (sponge) ----------
def sponge_capacity_scale(P):
    L = get(P, "materials"); return (L["porosity"] / L["porosity_ref"]) if L else 1.0
def sponge_avail(P, fill, cap):
    L = get(P, "materials"); x = np.clip(fill / cap, 0.0, None)
    return np.maximum(0.0, 1.0 - (x ** L["sat_exponent"] if L else x))
def sponge_relax(P):
    L = get(P, "materials"); return 0.4 * L["elasticity"] if L else 0.2
def sponge_perm_factor(P, fill, cap, fill_prev2):
    """per-compartment multiplier on permeability"""
    f = np.ones_like(fill)
    L = get(P, "materials")
    if L:
        rising = fill >= fill_prev2
        f = f * np.where(rising, 1 - L["hysteresis"], 1 + L["hysteresis"])
    Q = get(P, "physics")
    if Q:
        fr = fill / cap; f = f * np.maximum(0.0, 1 + Q["diffusion_D"] * (fr - fr.mean())) * (1 + Q["compression_k"] * np.maximum(0.0, fr - 1))
    return f
def sponge_gate_factor(P, active, rest_load):
    Q = get(P, "physics"); return min(3.0, 1 + Q["pressure_k"] * active / rest_load) if Q else 1.0

# ---------- layer 4 helpers ----------
def immune_factor(P, active):
    L = get(P, "immune"); return (1 + L["boost"] / (1 + active / L["exhaustion_K"])) if L else 1.0
def ecm_arrival(P, organs, base):
    L = get(P, "ecm")
    if not L: return base
    s = np.array([L["stiffness"][o] for o in organs]); return base * np.maximum(0.05, 1 + L["arrest_k"] * (s - s.mean()))
def ecm_col_shift(P, organs):
    L = get(P, "ecm")
    if not L: return np.zeros(len(organs))
    s = np.array([L["stiffness"][o] for o in organs]); sd = s.std() or 1.0
    return -L["colonize_k"] * (s - s.mean()) / sd

class HeatField:
    """(3) heat-transfer analogy: fill-level 'temperature' per compartment diffuses to neighbours (all-to-all mean field) and
    dissipates; purely observational (logged gradient), never fed back."""
    def __init__(self, L, n): self.L = L; self.T = np.zeros(n); self.trace = []
    def step(self, src):
        T = self.T; T = T + self.L["diffusion"] * (T.mean() - T) - self.L["dissipation"] * T + src; self.T = T; self.trace.append(T.copy())

# ---------- v4: unified switch interface (the sponge is a layer like the others) ----------
# P["layers"] = {"sponge": True/False/{...params}, "materials": True/False/{...}, ...}. True -> layer defaults; False -> off; dict -> those
# parameters (enabled unless enabled=False). The sponge entry is translated to the core's P["sponge"] (sponge.DEFAULT_BIO + overrides), so
# layers={"sponge": False} is identical to the old sponge-OFF parameters and layers={"sponge": True} to the old sponge-ON parameters.
ALL_LAYERS = ["sponge"] + NAMES
def normalize(P):
    L = P.get("layers")
    if not L or not any(isinstance(v, bool) for v in L.values()) and "sponge" not in L: return P
    import copy as _c, sponge as _sp
    Q = dict(P); L = dict(L); out = {}
    if "sponge" in L:
        v = L.pop("sponge")
        if v is True or (isinstance(v, dict) and v.get("enabled", True)):
            Q["sponge"] = dict(_sp.DEFAULT_BIO, **({k: x for k, x in v.items()} if isinstance(v, dict) else {})); Q["sponge"]["enabled"] = True
        else: Q.pop("sponge", None)
    for n, v in L.items():
        if v is True: out[n] = _c.deepcopy(DEFAULTS[n])
        elif v is False or v is None: continue
        else: out[n] = v
    if out: Q["layers"] = out
    else: Q.pop("layers", None)
    return Q
