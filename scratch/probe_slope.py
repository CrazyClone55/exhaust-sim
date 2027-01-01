import sys, numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim-el1")
sys.argv = ["x"]
import importlib
tl = importlib.import_module("tests.test_lf_shape")
from exhaustsim import cylinder0d as c0

def slope():
    p = tl._preset()
    for comp in ("resonator", "muffler"):
        p["exhaust"][comp].pop("topology", None)
    ns, f, G = tl._channels(p, 749.3, 1.0, 24)
    s = tl.DB(G["sym"])
    return (s[5] - s[2]) / np.log2(f[5] / f[2]), f[2], f[5]

print("base", slope())
orig = c0.combustion_efficiency
c0.combustion_efficiency = lambda x_res, fuel_ratio, fuel_cut=False: 0.38 if not fuel_cut else 0.0
print("eta0.38", slope())
c0.combustion_efficiency = orig
