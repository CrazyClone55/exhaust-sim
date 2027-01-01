import json, sys, math
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim-el1")
from exhaustsim import sweep, source
from tests import test_lf_shape as lf
p = json.load(open("/root/projects/exhaust-sim-el1/data/e46m3_stock.json"))
eng = sweep.engine_from_dict(p["engine"])
for rpm, ld in ((749.3, 1.0), (683.7, 0.75)):
    s = source.bank_source(eng, rpm, ld)
    U = np.asarray(s["U_single"])
    # U is the single-bank pulse harmonic vector: index k -> |U_k|
    fc = rpm / 120.0
    ks = [3, 6, 9, 12, 15, 18, 21, 24]
    u6 = 20*math.log10(abs(U[6]))
    print(f"--- {rpm}/{ld}  |U6| {u6:.1f} dB  T_port {s['T_port']:.1f} K  p_evo {s['pulse']['p_evo']/1e5:.3f}  x_res {s['pulse']['x_res']:.3f} eta {s['pulse']['eta']:.3f}")
    print("  U rel k6:", "  ".join(f"k{k} {20*math.log10(abs(U[k])/abs(U[6])):+.1f}" for k in ks))
    for dphi in (0.25, 0.02):
        A = sweep._frame_transfer(p, eng, rpm, ld, 24, {})
        g = np.abs(A[1:])
        print(f"  g rel k6 dphi {dphi}:", "  ".join(f"k{k} {20*math.log10(g[k-1]/g[5]):+.1f}" for k in ks), f" |g6| {20*math.log10(g[5]):.2f}")
