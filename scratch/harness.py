"""Measurement harness: metrics vs a candidate packing law (scans, not a fit)."""
import copy, json, pathlib, sys, time
import numpy as np

ROOT = pathlib.Path("/root/projects/exhaust-sim")
sys.path.insert(0, str(ROOT))
from exhaustsim import report, sweep
from exhaustsim.geometry import OpPoint, build_network, cooling_length
from exhaustsim.network import compute_response
import exhaustsim.physics as ph
from exhaustsim.source import bank_source
from exhaustsim.sweep import engine_from_dict

STOCK = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
for blk in ("ground", "directivity", "intake"):
    STOCK["sim"][blk]["on"] = False
STOCK["exhaust"]["header"]["primary_L"] = 316.0
STOCK["exhaust"]["header"].pop("primary_spread_mm", None)

MEAS_100 = {3: 87.58, 6: 109.91, 9: 89.97, 12: 98.13, 15: 91.57, 18: 96.67,
            21: 94.63, 24: 95.84}
DB = lambda x: 20.0 * np.log10(np.maximum(np.abs(x), 1e-300))


def _op(p, eng, rpm, load):
    src = bank_source(eng, rpm, load)
    sim = p["sim"]
    return OpPoint(rpm=rpm, load=load, mdot_bank=src["mdot_bank"],
                   T_port=src["T_port"], T_amb=sim.get("T_amb_K", ph.T_AMB),
                   L_cool=cooling_length(sim, src["mdot_bank"]),
                   wall_frac=float(sim.get("T_wall_frac", 0.0))), src


def channels(p, rpm, load, nmax):
    eng = engine_from_dict(p["engine"])
    op, src = _op(p, eng, rpm, load)
    ns = np.arange(1, nmax + 1)
    f = ns * rpm / 120.0
    out = {}
    for mode in ("sym", "anti"):
        net, sn, tl, meta = build_network(p, op, mode=mode)
        H = compute_response(net, f, sn, tl, grounded=meta["grounded"])
        signs = np.ones(len(tl)) if mode == "sym" else np.array([t["side"] for t in tl])
        out[mode] = (H.mean(axis=1) * signs).sum(axis=1)
    return ns, f, out


def metrics(p):
    ns, f, G = channels(p, 749.3, 1.0, 24)
    s = DB(G["sym"])
    i_pk = 2 + int(np.argmax(s[2:9]))
    prom = float(s[i_pk] - max(s[i_pk - 1], s[i_pk + 1]))
    slope = float((s[5] - s[2]) / np.log2(f[5] / f[2]))
    n6 = float(s[5])
    # legacy non-topology chain
    pl = copy.deepcopy(p)
    for comp in ("resonator", "muffler"):
        pl["exhaust"][comp].pop("topology", None)
    _, fl, Gl = channels(pl, 749.3, 1.0, 24)
    sl = DB(Gl["sym"])
    slope_leg = float((sl[5] - sl[2]) / np.log2(fl[5] / fl[2]))
    # 1.5x series rms
    pd = copy.deepcopy(p)
    pd["engine"]["firing_dispersion_deg"] = 2.0
    pd["engine"]["firing_dispersion_amp"] = 0.9
    eng = engine_from_dict(pd["engine"])
    _fc, nmax, g = report.harmonics(pd, eng, 749.3, 1.0, fmax=4000.0)
    ks = [3, 9, 15, 21]
    model = np.array([DB(g[k]) - DB(g[6]) for k in ks])
    meas = np.array([MEAS_100[k] - MEAS_100[6] for k in ks])
    rms = float(np.sqrt(np.mean((model - meas) ** 2)))
    return dict(f_pk=float(f[i_pk]), prom=prom, slope=slope, n6=n6,
                slope_leg=slope_leg, rms=rms, model=model.tolist())


def levels(p, rpm, load, fmax=4000.0):
    eng = engine_from_dict(p["engine"])
    fc = rpm / 120.0
    nmax = max(1, int(fmax / fc))
    A = sweep._frame_transfer(p, eng, rpm, load, nmax, {})
    a = A[1:]
    f = np.arange(1, len(a) + 1) * fc
    p2 = np.abs(a) ** 2 / 2.0
    spl = 10.0 * np.log10(max(p2.sum(), 1e-300) / 2e-5 ** 2)
    from exhaustsim import audio
    dba = 10.0 * np.log10(max((p2 * 10.0 ** (audio.a_weight(f) / 10.0)).sum(), 1e-300) / 2e-5 ** 2)
    return float(spl), float(dba)


if __name__ == "__main__":
    t = time.time()
    print("baseline DB:", json.dumps(metrics(STOCK), indent=None))
    print("time", time.time() - t)
