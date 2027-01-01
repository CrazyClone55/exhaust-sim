"""Scan the two-regime shape: knee frequency and low-frequency exponent."""
import copy, json, sys
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import harness as H
import exhaustsim.physics as ph

P_HI = 0.405
orig = ph.packing_attenuation

def make_law(fk, p_lo):
    def law(f, loss_a, loss_p=1.5, f_knee=0.0, p_hi=P_HI):
        f = np.asarray(f, float)
        lo = loss_a * (fk / 1000.0) ** P_HI * (f / fk) ** p_lo
        hi = loss_a * (f / 1000.0) ** P_HI
        return np.where(f < fk, lo, hi)
    return law

print("n=  1..12 sym-channel dB (DB law)")
ns, f, G = H.channels(H.STOCK, 749.3, 1.0, 24)
s = H.DB(G["sym"])
print(" ".join(f"{x:.1f}" for x in s[:12]))
print("f:", " ".join(f"{x:.1f}" for x in f[:12]))

rows = []
for fk in (120.0, 150.0, 200.0, 250.0, 300.0, 400.0):
    for p_lo in (1.0, 1.2, 1.4, 1.6, 1.8, 2.0):
        ph.packing_attenuation = make_law(fk, p_lo)
        m = H.metrics(H.STOCK)
        d3 = H.levels(H.STOCK, 3000.0, 1.0)
        d6 = H.levels(H.STOCK, 6000.0, 1.0)
        a37 = float(ph.packing_attenuation(37.5, 1.38))
        a150 = float(ph.packing_attenuation(150.0, 1.38))
        rows.append((fk, p_lo, a37, a150, m, d3, d6))
        print(f"fk={fk:5.0f} p={p_lo:3.1f} a37={a37:.3f} a150={a150:.3f} "
              f"prom={m['prom']:5.2f} slope={m['slope']:5.2f} n6={m['n6']:6.2f} "
              f"leg={m['slope_leg']:5.2f} rms={m['rms']:5.2f} "
              f"3000={d3[1]:6.2f} 6000={d6[1]:6.2f}/{d6[0]:6.2f}")
ph.packing_attenuation = orig
