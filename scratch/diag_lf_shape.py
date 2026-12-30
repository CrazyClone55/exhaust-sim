#!/usr/bin/env python3
"""Low-frequency 3-multiple (n3/n9/n15) order-shape diagnosis.

Three questions, in order:

  A. MEASUREMENT: are the digitised 1.5x lines (SwRI slide 9 narrowband, and
     slide 15 for 75 %) above the measurement floor?
        - local narrowband floor either side of the line (same panel);
        - the slide-6 1/1-octave test-cell background;
        - does the peak MOVE with rpm (order) or stay at a fixed frequency
          (background tone)?
  B. ATTRIBUTION: split |G(n)| = |U_n| * |w_mode| * |network| * |radiation| *
     |bank-sum| and ablate the network elements one at a time.
  C. SOURCE-SIDE TEST: is the measured 1.5x series just the symmetric channel
     with a constant (source-side) offset?  And what per-cylinder firing
     dispersion would be needed to reproduce it (handover number for the
     half-order task; the dispersion parameter itself is not changed here)?

Run:  python3 scratch/diag_lf_shape.py
"""
import copy
import json
import sys

import numpy as np

ROOT = "/root/projects/exhaust-sim-shape"
sys.path.insert(0, ROOT)

from exhaustsim import physics as ph
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
from exhaustsim.source import bank_source
from exhaustsim.sweep import engine_from_dict

BASE = json.loads(open(ROOT + "/data/e46m3_stock.json").read())
ENG = engine_from_dict(BASE["engine"])

# slide 6 test-cell background, 1/1 octave (dB)
BG = {16: 67.6, 63: 76.1, 125: 73.9, 250: 72.2, 500: 72.4, 1000: 69.4,
      2000: 67.1, 4000: 62.5, 8000: 54.6, 16000: 44.4}
# digitised order tables of tests/validate_spectrum.py (k -> dB re 20 uPa)
MEAS = {1.0: {3: 87.58, 6: 109.91, 9: 89.97, 12: 98.13, 15: 91.57, 18: 96.67,
              21: 94.63, 24: 95.84},
        0.75: {3: 88.23, 6: 98.03, 9: 84.86, 12: 99.31, 15: 88.87, 18: 100.88}}

dbs = lambda x: 20.0 * np.log10(np.maximum(np.abs(x), 1e-300))


def op_of(rpm, load):
    src = bank_source(ENG, rpm, load)
    sim = BASE.get("sim", {})
    return OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"],
                   T_port=src["T_port"], T_amb=sim.get("T_amb_K", ph.T_AMB),
                   L_cool=cooling_length(sim, src["mdot_bank"]),
                   wall_frac=float(sim.get("T_wall_frac", 0.0))), src


# ---------------------------------------------------------------------------
# A. measurement floor
# ---------------------------------------------------------------------------
print("=" * 78)
print("A. MEASURED 1.5x LINES vs FLOOR (digitised narrowband, SwRI slides 9/15)")
print("=" * 78)
for name, f0 in (("nb_100pct.csv", 6.244), ("nb_75pct.csv", 5.697)):
    a = np.loadtxt(ROOT + "/scratch/" + name, delimiter=",", skiprows=1)
    f, d = a[:, 0], a[:, 1]
    print("\n%s  (%d bins, df=%.3f Hz, f_cycle=%.3f Hz)" % (name, len(f), np.median(np.diff(f)), f0))
    print("  panel: min %.1f dB  p10 %.1f dB  median %.1f dB  (floor reference)"
          % (d.min(), np.percentile(d, 10), np.median(d)))
    print("  k    f_line   peak_bin  line_sum(+-0.42f0)  local_floor  margin  p10_margin")
    for k in (3, 9, 15, 21):
        fc = k * f0
        if fc > f.max() - 1.5 * np.median(np.diff(f)):
            continue
        i = int(np.argmin(np.abs(f - fc)))
        w = np.abs(f - fc) <= 0.42 * f0
        # local floor: the 3 bins immediately outside the +-0.42 f0 window on each side
        lo = np.where((f < fc) & ~w)[0][-3:]
        hi = np.where((f > fc) & ~w)[0][:3]
        floor = float(np.median(np.concatenate([d[lo], d[hi]])))
        lsum = 10 * np.log10(np.sum(10 ** (d[w] / 10)))
        print("  %2d  %7.2f  %7.2f  %8.2f          %7.2f   %+6.1f   %+6.1f" %
              (k, fc, d[i], lsum, floor, d[i] - floor,
               d[i] - float(np.percentile(d, 10))))
    # does the peak track the order?  peak bin in a +-0.3 f0 band about k=3
    for k in (3, 6, 9):
        fc = k * f0
        i = int(np.argmin(np.abs(f - fc)))
        j = i - 2 + int(np.argmax(d[i - 2:i + 3]))
        print("  peak near k=%d: f=%.2f Hz (order grid f=%.2f)" % (k, f[j], fc))

print("\nslide-6 1/1-octave background at the 16 Hz band: %.1f dB"
      % BG[16])
print("measured 16 Hz octave band (slide 8): 86.17 dB -> %.1f dB above background"
      % (86.17 - BG[16]))
print("line energy in the 11.2-22.4 Hz band (slide 9): %.2f dB (k=3 = 87.58 dB)"
      % (10 * np.log10(np.sum(10 ** (np.loadtxt(ROOT + "/scratch/nb_100pct.csv",
                                               delimiter=",", skiprows=1)[:, 1][:12] / 10)))))

# ---------------------------------------------------------------------------
# B. attribution
# ---------------------------------------------------------------------------
print("\n" + "=" * 78)
print("B. ATTRIBUTION OF |G(n3)/G(n6)| AT 749.3 rpm, 100 % load")
print("=" * 78)


def G_modes(P, rpm, load, freqs, nmax=24):
    """(G_sym, G_anti) per unit single-cylinder U, after the bank phasor sum."""
    op, src = op_of(rpm, load)
    tdc = src["tdc_deg"]
    ns = np.round(np.asarray(freqs) / (rpm / 120.0)).astype(int)
    ns = np.maximum(ns, 1)
    phasor = np.exp(-1j * 2 * np.pi * np.outer(ns, tdc) / 720.0)
    out = {}
    for mode in ("sym", "anti"):
        net, sn, tails, meta = build_network(P, op, mode=mode)
        H = compute_response(net, np.asarray(freqs, float), sn, tails,
                             grounded=meta["grounded"])
        Ht = np.einsum("fit,fi->ft", H, phasor)
        signs = np.ones(len(tails)) if mode == "sym" else np.array([t["side"] for t in tails], float)
        out[mode] = (Ht * signs).sum(axis=1)
    return out


RPM, LOAD = 749.3, 1.0
op, src = op_of(RPM, LOAD)
fcyc = RPM / 120.0
ns = np.arange(1, 25)
freqs = ns * fcyc
G = G_modes(BASE, RPM, LOAD, freqs)
U = src["U_single"]
e = np.exp(-1j * ns * np.pi / 3.0)
w_s, w_a = 0.5 * (1 + e), 0.5 * (1 - e)

print("source/mode table (dB re the k=6 line):")
print("  n   f[Hz]  |U_n/U_6| |w_sym| |w_anti|  Gsym  Ganti  tot-n6")
tot = U[1:25] * (w_s * G["sym"] + w_a * G["anti"])
for i, n in enumerate(ns):
    print("  %2d  %6.1f  %+7.2f   %4.2f    %4.2f    %+6.1f %+6.1f  %+6.2f" %
          (n, freqs[i], dbs(U[n] / U[6]), abs(w_s[i]), abs(w_a[i]),
           dbs(G["sym"][i]), dbs(G["anti"][i]), dbs(tot[i] / tot[5])))

# 3-term split of the anti/sym gap at the measured 1.5x frequencies
print("\nsplit of the anti/sym gap |G_anti(f)|/|G_sym(f)| (same f, single source):")


def split(P, f):
    """per-unit-U transfer at f, separated into node pressure and radiation."""
    op, _ = op_of(RPM, LOAD)
    row = []
    for mode in ("sym", "anti"):
        net, sn, tails, meta = build_network(P, op, mode=mode)
        H = compute_response(net, np.array([f]), sn, tails, grounded=meta["grounded"])
        signs = np.ones(len(tails)) if mode == "sym" else np.array([t["side"] for t in tails], float)
        row.append((H[0, 0, :] * signs).sum())
    return row


for f in (18.7, 56.2, 93.7):
    gs, ga = split(BASE, f)
    print("  f=%6.2f Hz: |Gs|=%.1f dB |Ga|=%.1f dB  gap=%+.1f dB" %
          (f, dbs(gs), dbs(ga), dbs(ga) - dbs(gs)))

# lumped check of the H stub at 18.7 Hz
print("\nlumped check of the H-pipe stub at 18.7 Hz (gas at T_wall):")
hc = BASE["exhaust"]["hpipe"]
Tw = ph.T_AMB + 0.85 * (src["T_port"] - ph.T_AMB)
rho = ph.density(ph.P_ATM, Tw)
c = ph.c_sound(Tw, ph.GAMMA)
L_stub = 0.5 * (hc["L"] - hc["main_od"]) / 1000.0 + (2.0 / 3.0) * (hc["d"] / 2000.0)
M_stub = rho * L_stub / (np.pi * (hc["d"] / 1000.0) ** 2 / 4.0)
w = 2 * np.pi * 18.7
print("  T_wall=%.1f K  rho=%.4f  c=%.1f m/s  L_stub=%.4f m  S_stub=%.3e m2" %
      (Tw, rho, c, L_stub, np.pi * (hc["d"] / 1000.0) ** 2 / 4.0))
print("  |Z_stub| = w*rho*L/S = %.0f Pa s/m3" % (w * M_stub))
Lcol = 0.55 + 0.23 + 0.70 + 1.20 + 0.16
print("  |Z_col|  = w*rho*L/S (57 mm, %.2f m downstream column) = %.0f Pa s/m3"
      % (Lcol, w * rho * Lcol / (np.pi * 0.057 ** 2 / 4.0)))
print("  -> shunt is %.1f dB below the downstream load (lumped estimate of the"
      % (dbs(w * M_stub) - dbs(w * rho * Lcol / (np.pi * 0.057 ** 2 / 4.0))))
print("     anti-mode pressure divider)")

# element ablation
print("\nablation (single-source transfer, sym / anti / gap), dB:")
print("  %-18s %s" % ("case", "  ".join("%5.1f: s/a(d)" % f for f in (18.7, 37.5, 56.2, 93.7))))


def show(name, P):
    cells = []
    for f in (18.7, 37.5, 56.2, 93.7):
        gs, ga = split(P, f)
        cells.append("%5.1f/%5.1f(%+5.1f)" % (dbs(gs), dbs(ga), dbs(ga) - dbs(gs)))
    print("  %-18s %s" % (name, " ".join(cells)))


show("base", BASE)
P = copy.deepcopy(BASE); P["exhaust"]["hpipe"]["enabled"] = False; show("no hpipe", P)
P = copy.deepcopy(BASE); P["exhaust"]["muffler"]["enabled"] = False; show("no muffler", P)
P = copy.deepcopy(BASE); P["exhaust"]["resonator"]["enabled"] = False; show("no resonator", P)
P = copy.deepcopy(BASE); P["exhaust"]["cat"]["enabled"] = False; show("no cat", P)
P = copy.deepcopy(BASE); P["exhaust"]["hpipe"]["enabled"] = False; P["exhaust"]["muffler"]["enabled"] = False
show("no hpipe+muffler", P)

# ---------------------------------------------------------------------------
# C. is the measured 1.5x series the symmetric channel + a source offset?
# ---------------------------------------------------------------------------
print("\n" + "=" * 78)
print("C. MEASURED 1.5x SERIES vs THE MODEL'S SYMMETRIC CHANNEL")
print("=" * 78)
for load in (1.0, 0.75):
    rpm = 749.3 if load == 1.0 else 683.7
    opx, srcx = op_of(rpm, load)
    f0 = rpm / 120.0
    ks = [k for k in MEAS[load] if k % 6 == 3]
    fx = np.array([k * f0 for k in ks])
    Gx = G_modes(BASE, rpm, load, fx)
    # model symmetric-channel prediction, dB rel to the model firing-order sym channel
    f6 = 6 * f0
    G6 = G_modes(BASE, rpm, load, np.array([f6]))["sym"][0]
    pred_sym = dbs(Gx["sym"]) - dbs(G6)
    measured = np.array([MEAS[load][k] - MEAS[load][6] for k in ks])
    anti = np.array([MEAS[load][k] - MEAS[load][6] for k in ks])
    print("\nload %.0f %%  (%.1f rpm, f_cycle %.3f Hz)" % (100 * load, rpm, f0))
    print("   k   f[Hz]  measured  model_sym  offset(meas-sym)  model_anti")
    anti_pred = np.zeros(len(ks))
    for j, k in enumerate(ks):
        out = Gx["anti"][j]
        anti_pred[j] = dbs(out) - dbs(G6)
        print("  %2d  %6.2f  %+7.1f   %+7.1f    %+7.1f          %+7.1f" %
              (k, fx[j], measured[j], pred_sym[j], measured[j] - pred_sym[j],
               anti_pred[j]))
    off = measured - pred_sym
    res_sym = float(np.sqrt(np.mean((off - off.mean()) ** 2)))
    oa = measured - anti_pred
    res_anti = float(np.sqrt(np.mean((oa - oa.mean()) ** 2)))
    print("  constant-offset fit: sym channel -> offset %+.1f dB, residual %.1f dB"
          % (off.mean(), res_sym))
    print("                       anti channel -> offset %+.1f dB, residual %.1f dB"
          % (oa.mean(), res_anti))
    g = 10 ** (off.mean() / 20.0)
    print("  symmetric-channel source gain |T_sym(3)|/|T_sym(6)| = %.3f"
          % g)
    print("  (= bank-to-bank timing error %.1f deg crank if that is the only"
          " asymmetry)" % (np.degrees(2 * np.arcsin(min(g, 1.0))) * 2.0 / 3.0))
    # what the model would give with the H crossover off
    P = copy.deepcopy(BASE)
    P["exhaust"]["hpipe"]["enabled"] = False
    Gx2 = G_modes(P, rpm, load, fx)
    ser2 = dbs(Gx2["anti"]) - dbs(G6)
    print("  model with hpipe disabled: " + " ".join("%+.1f" % v for v in ser2)
          + "  (vs measured " + " ".join("%+.1f" % v for v in measured) + ")")

# what firing dispersion would reproduce the measured 1.5x series?
print("\n  handover: firing dispersion scan (model 1.5x series, dB rel firing)")
print("  d_deg  load  series(k=3,9,15[,21])                 rms vs measured")
for load, rpm in ((1.0, 749.3), (0.75, 683.7)):
    ks = [k for k in MEAS[load] if k % 6 == 3]
    f0 = rpm / 120.0
    fx = np.array([k * f0 for k in ks])
    measured = np.array([MEAS[load][k] - MEAS[load][6] for k in ks])
    for d in (0, 5, 10, 15, 20, 30, 40):
        P = copy.deepcopy(BASE)
        P["engine"]["firing_dispersion_deg"] = float(d)
        eng = engine_from_dict(P["engine"])
        s = bank_source(eng, rpm, load)
        opx = OpPoint(rpm=rpm, load=load, mdot_bank=s["mdot_bank"], T_port=s["T_port"],
                      T_amb=BASE["sim"].get("T_amb_K", ph.T_AMB),
                      L_cool=cooling_length(BASE["sim"], s["mdot_bank"]),
                      wall_frac=float(BASE["sim"].get("T_wall_frac", 0.0)))
        nsx = np.arange(1, 25)
        fr = nsx * f0
        phasor = np.exp(-1j * 2 * np.pi * np.outer(nsx, s["tdc_deg"]) / 720.0) * np.asarray(s["cyl_amp"])[None, :]
        Gs, Ga = {}, {}
        for mode in ("sym", "anti"):
            net, sn, tails, meta = build_network(P, opx, mode=mode)
            H = compute_response(net, fr, sn, tails, grounded=meta["grounded"])
            Ht = np.einsum("fit,fi->ft", H, phasor)
            signs = np.ones(len(tails)) if mode == "sym" else np.array([t["side"] for t in tails], float)
            (Gs if mode == "sym" else Ga)[mode] = (Ht * signs).sum(axis=1)
        ex = np.exp(-1j * nsx * np.pi / 3.0)
        ws, wa = 0.5 * (1 + ex), 0.5 * (1 - ex)
        tot = s["U_single"][1:25] * (ws * Gs["sym"] + wa * Ga["anti"])
        i6 = 5
        ser = np.array([dbs(tot[k - 1]) - dbs(tot[i6]) for k in ks])
        print("  %4d  %.0f%%   %s   %.1f" %
              (d, 100 * load, " ".join("%+6.1f" % v for v in ser),
               float(np.sqrt(np.mean((ser - measured) ** 2)))))
