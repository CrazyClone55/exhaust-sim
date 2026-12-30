"""Before/after measurement dump for docs/pulse_shape.md (scratch tool)."""
import json, sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from exhaustsim.report import operating_point, harmonics
from exhaustsim.sweep import engine_from_dict
from exhaustsim.source import bank_source

P = json.loads(open('data/e46m3_stock.json').read())


def eng_with(flank_v=None, r0=None, ddeg=0.0, damp=0.0):
    e = engine_from_dict(P['engine'])
    if flank_v is not None:
        e.flank_v = flank_v
    if r0 is not None:
        e.flank_ramp_deg = r0
    e.firing_dispersion_deg = ddeg
    e.firing_dispersion_amp = damp
    return e


def udecay(e, rpm):
    s = bank_source(e, rpm, 1.0)
    U = np.abs(s['U_single'])
    n = np.arange(len(U))
    u6, u12, u24 = U[6], U[12], U[24]
    band = slice(6, 25)
    p = -np.polyfit(np.log(n[band]), np.log(U[band]), 1)[0]
    return dict(U=U, u6=u6, u12=u12, u24=u24,
                d612=20 * np.log10(u12 / u6), d624=20 * np.log10(u24 / u6),
                p=p, mdot=s['mdot_bank'], mass=s['pulse']['mass_cycle'])


print("=== U_n decay (bank_source, load 1.0) ===")
for tag, e in (("before", eng_with(0.0)), ("after", eng_with())):
    for rpm in (4000, 6000):
        d = udecay(e, rpm)
        print(f"{tag} {rpm}: U6 {d['u6']:.4f} U12 {d['u12']:.5f} "
              f"6->12 {d['d612']:+.1f} dB 6->24 {d['d624']:+.1f} dB  p(n6..24) {d['p']:.2f} "
              f"|U|12/|U|6 {20*np.log10(d['u12']/d['u6']):+.1f} mass {d['mass']*1e3:.3f} g mdot {d['mdot']:.4f}")

print("\n=== |U_n| table, 6000 rpm WOT (dB re U6 = 0) ===")
for tag, e in (("before", eng_with(0.0)), ("after", eng_with())):
    d = udecay(e, 6000)
    U = d['U']
    print(tag, " ".join(f"n{n}:{20*np.log10(U[n]/d['u6']):+.1f}" for n in range(1, 25)))
print("\n=== |U_n| table, 4000 rpm WOT (dB re U6) ===")
for tag, e in (("before", eng_with(0.0)), ("after", eng_with())):
    d = udecay(e, 4000)
    U = d['U']
    print(tag, " ".join(f"n{n}:{20*np.log10(U[n]/d['u6']):+.1f}" for n in range(1, 25)))

print("\n=== radiated orders, 6000 rpm WOT (report.harmonics) ===")
for tag, e in (("before", eng_with(0.0)), ("after", eng_with())):
    o = operating_point(P, e, 6000, 1.0, fmax=4000.0)
    fc, nmax, g = harmonics(P, e, 6000.0, 1.0, fmax=4000.0)
    P_REF = 2e-5
    db = lambda n: 20 * np.log10(abs(g[n]) / P_REF)
    tot = np.sum(np.abs(g[1:]) ** 2) / 2
    fr = {n: 100 * (abs(g[n]) ** 2 / 2) / tot for n in (3, 6, 9, 12, 15, 18)}
    print(f"{tag}: spl {o['spl_db']:.2f} dba {o['spl_dba']:.2f}  n3 {db(3):.1f} n6 {db(6):.1f} "
          f"n9 {db(9):.1f} n12 {db(12):.1f} n15 {db(15):.1f} n18 {db(18):.1f} "
          f"n12-n6 {db(12)-db(6):+.1f} dB  share% n6 {fr[6]:.1f} n3 {fr[3]:.1f} n9 {fr[9]:.1f} "
          f"n12 {fr[12]:.2f} n>=12 {sum(fr[k] for k in fr if k>=12):.2f}")
    print(f"      band tilt: " + ", ".join(
        f"{b}:{float(10*np.log10(np.sum(np.abs(g[(fc*np.arange(len(g))>=b/np.sqrt(2))&(fc*np.arange(len(g))<b*np.sqrt(2))])**2/2)/P_REF**2)):.1f}"
        for b in (250, 500, 1000)))

print("\n=== level table ===")
e = eng_with()
rows = [(870, 0.0), (870, 1.0), (3000, 0.0), (3000, 0.5), (4000, 1.0), (5925, 0.0),
        (5925, 1.0), (6000, 1.0), (8000, 0.0), (8000, 1.0)]
for rpm, load in rows:
    o = operating_point(P, e, rpm, load, fmax=4000.0)
    print(f"{rpm:5d}/{load:.1f}: {o['spl_db']:6.2f} dB SPL / {o['spl_dba']:6.2f} dBA")
s = bank_source(e, 6000, 1.0)
print(f"mdot_bank 6000 WOT {s['mdot_bank']:.4f} kg/s (geometric 0.2325, "
      f"{(s['mdot_bank']/0.2325-1)*100:+.1f}%)")

print("\n=== WOT pull, corr(rpm,dBA) and load sweep (engine-level report) ===")
rpms = [1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000]
wot = [operating_point(P, e, r, 1.0, fmax=4000.0)['spl_dba'] for r in rpms]
print("WOT dBA:", [round(x, 1) for x in wot], "corr", round(float(np.corrcoef(rpms, wot)[0, 1]), 4))
for r in (3000, 6000):
    row = [operating_point(P, e, r, l, fmax=4000.0)['spl_dba'] for l in (0.0, 0.25, 0.5, 0.75, 1.0)]
    print(f"load sweep {r}: {[round(x,1) for x in row]}")

print("\n=== dispersion ===")
for dd, da in ((0.0, 0.0), (4.0, 0.0), (0.0, 0.05), (4.0, 0.05), (11.0, 0.05)):
    ee = eng_with(ddeg=dd, damp=da)
    s = bank_source(ee, 6000, 1.0)
    B = np.abs(s['U_single'])
    half = sum(B[n] ** 2 for n in range(1, len(B)) if n % 3) / sum(B[n] ** 2 for n in range(1, len(B)))
    print(f"deg {dd:4.1f} amp {da:.2f}: half-order energy {100*half:5.1f}%  "
          f"n1 {B[1]*1e3:.3f} n3 {B[3]*1e3:.3f} n6 {B[6]*1e3:.3f} n9 {B[9]*1e3:.3f} (x1e-3)")
