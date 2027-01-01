"""Before/after table: old two-slope law, single DB law, two-regime law.

All numbers from the gate definitions in tests/test_lf_shape.py (ground /
directivity / intake off) plus the raw-preset 3000/6000 rpm WOT anchors.
"""
import copy
import sys
import json
import pathlib
import numpy as np
sys.path.insert(0, "/root/projects/exhaust-sim")
sys.path.insert(0, "/root/projects/exhaust-sim/scratch")
import tests.test_lf_shape as T
import harness as H
import exhaustsim.physics as ph

RAW = json.loads(pathlib.Path("/root/projects/exhaust-sim/data/e46m3_stock.json").read_text())
orig = ph.packing_attenuation
KNEE, PHI = 400.0, 0.405


def db_law(f, loss_a, loss_p=1.5, f_knee=0.0, p_hi=PHI):
    f = np.asarray(f, float)
    return loss_a * (f / 1000.0) ** PHI


def old_law(f, loss_a, loss_p=1.2, f_knee=KNEE, p_hi=PHI):
    f = np.asarray(f, float)
    lp = float(loss_p)
    lo = loss_a * (f / 1000.0) ** lp
    hi = loss_a * (KNEE / 1000.0) ** lp * (f / KNEE) ** PHI
    return np.where(f < KNEE, lo, hi)


def apply_la(p, res_la, muf_la, lp):
    if res_la is None:
        return p
    p["exhaust"]["resonator"]["loss_a"] = res_la
    p["exhaust"]["resonator"]["loss_p"] = lp
    p["exhaust"]["resonator"]["topology"]["elements"][0]["packing"].update(loss_a=res_la, loss_p=lp)
    for i in (0, 1):
        p["exhaust"]["muffler"]["stages"][i].update(loss_a=muf_la, loss_p=lp)
    for el in p["exhaust"]["muffler"]["topology"]["elements"]:
        if "packing" in el:
            el["packing"].update(loss_a=muf_la, loss_p=lp)
    return p


def run(label, law, res_la, muf_la, lp=1.2):
    ph.packing_attenuation = law
    p = apply_la(T._preset(), res_la, muf_la, lp)
    ns, f, G = T._channels(p, 749.3, 1.0, 24)
    s = T.DB(G["sym"])
    i_pk = 2 + int(np.argmax(s[2:9]))
    slope = (s[5] - s[2]) / np.log2(f[5] / f[2])
    pl = copy.deepcopy(p)
    for comp in ("resonator", "muffler"):
        pl["exhaust"][comp].pop("topology", None)
    _, fl, Gl = T._channels(pl, 749.3, 1.0, 24)
    sl = T.DB(Gl["sym"])
    leg = (sl[5] - sl[2]) / np.log2(fl[5] / fl[2])
    pd = copy.deepcopy(p)
    pd["engine"]["firing_dispersion_deg"] = 2.0
    pd["engine"]["firing_dispersion_amp"] = 0.9
    eng = T.engine_from_dict(pd["engine"])
    _fc, nmax, g = T.report.harmonics(pd, eng, 749.3, 1.0, fmax=4000.0)
    ks = [3, 9, 15, 21]
    model = np.array([T.DB(g[k]) - T.DB(g[6]) for k in ks])
    meas = np.array([T.MEAS_100[k] - T.MEAS_100[6] for k in ks])
    rms = float(np.sqrt(np.mean((model - meas) ** 2)))
    raw = apply_la(copy.deepcopy(RAW), res_la, muf_la, lp)
    a3 = H.levels(raw, 3000.0, 1.0)
    a6 = H.levels(raw, 6000.0, 1.0)
    la = 1.38 if muf_la is None else muf_la
    a = lambda fr: float(law(fr, la))
    print(f"{label:11s} a37={a(37.5):.3f} a86={a(86.0):.3f} a150={a(150.0):.3f} a1k={a(1000.0):.3f} "
          f"f_pk={f[i_pk]:5.1f} n6={s[5]:5.2f} prom={s[5]-s[2]:5.2f} "
          f"slope={slope:5.2f} leg={leg:5.2f} rms={rms:5.2f} "
          f"3000={a3[0]:6.2f}/{a3[1]:6.2f} 6000={a6[0]:6.2f}/{a6[1]:6.2f}")
    print("            model", np.round(model, 2).tolist(), " meas", np.round(meas, 2).tolist())


run("old 2-slope", old_law, 4.0, 4.8)
run("single DB", db_law, None, None)
run("two-regime", orig, None, None)
ph.packing_attenuation = orig
