"""Reproduce the old two-slope law state (per-edge loss_p) to calibrate metrics."""
import copy, json, sys
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import harness as H
import exhaustsim.physics as ph

KNEE = 400.0
PHI = 0.405

def old_law(f, loss_a, loss_p=1.5, f_knee=KNEE, p_hi=PHI):
    f = np.asarray(f, float)
    lp = float(loss_p)
    lo = loss_a * (f / 1000.0) ** lp
    hi = loss_a * (KNEE / 1000.0) ** lp * (f / KNEE) ** PHI
    return np.where(f < KNEE, lo, hi)

ph.packing_attenuation = old_law
p = copy.deepcopy(H.STOCK)
# restore old amplitudes and old per-edge exponents (both legacy and topology dicts)
p["exhaust"]["resonator"]["loss_a"] = 4.0
p["exhaust"]["resonator"]["loss_p"] = 1.2
p["exhaust"]["resonator"]["topology"]["elements"][0]["packing"].update(loss_a=4.0, loss_p=1.2)
for i in (0, 1):
    p["exhaust"]["muffler"]["stages"][i].update(loss_a=4.8, loss_p=1.2)
for el in p["exhaust"]["muffler"]["topology"]["elements"]:
    if "packing" in el:
        el["packing"].update(loss_a=4.8, loss_p=1.2)
m = H.metrics(p)
print("OLD LAW:", json.dumps(m))
print("a(37.5,4.8)=", float(old_law(37.5, 4.8, 1.2)),
      "a(150)=", float(old_law(150.0, 4.8, 1.2)),
      "a(1000)=", float(old_law(1000.0, 4.8, 1.2)))
