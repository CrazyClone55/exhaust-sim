import sys, numpy as np, importlib
sys.path.insert(0, "/root/projects/exhaust-sim-el1")
sys.argv = ["x"]
tl = importlib.import_module("tests.test_lf_shape")
from exhaustsim import report, sweep
DB = tl.DB
p = tl._preset(**{"engine.firing_dispersion_deg": 2.0, "engine.firing_dispersion_amp": 0.9})
eng = sweep.engine_from_dict(p["engine"])
_fc, nmax, g = report.harmonics(p, eng, 749.3, 1.0, fmax=4000.0)
ks = [3, 9, 15, 21]
model = np.array([DB(g[k]) - DB(g[6]) for k in ks])
meas = np.array([tl.MEAS_100[k] - tl.MEAS_100[6] for k in ks])
print("model", np.round(model, 2), "meas", np.round(meas, 2))
print("rms", float(np.sqrt(np.mean((model - meas) ** 2))))
