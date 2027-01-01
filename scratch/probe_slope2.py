import sys, numpy as np, importlib
sys.path.insert(0, "/root/projects/exhaust-sim-el1")
sys.argv = ["x"]
tl = importlib.import_module("tests.test_lf_shape")
from exhaustsim import cylinder0d as c0

def show(tag):
    p = tl._preset()
    for comp in ("resonator", "muffler"):
        p["exhaust"][comp].pop("topology", None)
    ns, f, G = tl._channels(p, 749.3, 1.0, 24)
    s = tl.DB(G["sym"])
    sl = np.diff(s[1:9]) / np.log2(f[2:9] / f[1:8])
    print(tag, "f", np.round(f[1:9], 1))
    print(tag, "dB", np.round(s[1:9], 1))
    print(tag, "slope/oct", np.round(sl[:7], 2))

show("base ")
orig = c0.combustion_efficiency
c0.combustion_efficiency = lambda x_res, fuel_ratio, fuel_cut=False: 0.38 if not fuel_cut else 0.0
show("e.38 ")
c0.combustion_efficiency = orig
