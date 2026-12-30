"""Exhaust layout -> 1-D acoustic network (parameterised, physical units).

Geometry spec lives in a JSON preset; lengths are millimetres there and are
converted with MM here.  Diameters are INNER diameters (what acoustics sees).

Layout of the model (one cylinder bank = one half of the symmetric system):

    3 primaries -> collector -> cat -> s1 -> H-junction -> mid_front
        -> resonator -> mid_rear -> muffler stages -> tailpipes -> radiation

* Every area change inserts a lumped series resistance (linearised flow loss,
  R_ac = K * mdot / S_small^2, K from sudden expansion / Borda-Carnot) and an
  end correction 0.6*r_small on the wide side.
* mode="sym"  : symmetric excitation  -> H pipe is a half-length stub closed at
               its centre plane (U = 0 there), both banks radiate in phase.
* mode="anti" : antisymmetric excitation -> the H centre plane is a pressure
               node (p = 0), the two banks radiate in antiphase.
* A rear silencer shared by both banks is represented by its symmetric half
  (half the cross-sectional area).
"""
from __future__ import annotations

import json
from dataclasses import dataclass
import numpy as np

from . import physics as ph
from .network import AcousticNetwork, Edge

MM = 1e-3


@dataclass
class OpPoint:
    rpm: float = 3000.0
    load: float = 1.0
    mdot_bank: float = 0.05       # kg/s mean flow in one bank
    T_port: float = 900.0         # K gas temperature at exhaust port
    T_amb: float = ph.T_AMB
    L_cool: float = 4.0           # m, e-folding cooling length
    p_amb: float = ph.P_ATM
    # Wall-temperature floor fraction (0 = relax to ambient air, 1 = gas stays at
    # T_port).  Gas in a duct does not cool toward ambient air: it exchanges heat
    # with a wall whose temperature is set by the gas history (a silencer after a
    # WOT pull sits at ~600-900 K, not 293 K).  The wall temperature is modelled
    # as T_wall = T_amb + wall_frac*(T_port - T_amb); the gas cools from T_port
    # toward T_wall, not toward T_amb.  Default 0.0 reproduces the original law.
    wall_frac: float = 0.0

    @property
    def T_wall(self):
        return self.T_amb + self.wall_frac * (self.T_port - self.T_amb)

    def T(self, x):
        Tw = self.T_wall
        return Tw + (self.T_port - Tw) * np.exp(-max(x, 0.0) / max(self.L_cool, 0.1))


def cooling_length(sim: dict, mdot_bank: float) -> float:
    """Temperature e-folding length vs mass flow (higher flow -> slower cooling)."""
    if not sim:
        return 4.0
    L0 = sim.get("L_cool_m", 4.0)
    ref = sim.get("L_cool_mdot_ref", 0.22)
    gain = sim.get("L_cool_flow_gain", 0.9)
    r = max(mdot_bank, 0.01) / max(ref, 1e-6)
    return L0 * float(np.clip(1.0 + gain * (r - 1.0), 0.25, 2.5))


def diam_eq_rect(w, h):
    return float(np.sqrt(4.0 * w * h / np.pi))


def _area(d):
    return np.pi * d * d / 4.0


def _res_ac(mdot, d_a, d_b, expand):
    """Linearised junction resistance [Pa s/m^3] between areas of d_a and d_b."""
    Sa, Sb = _area(d_a), _area(d_b)
    small, big = min(Sa, Sb), max(Sa, Sb)
    r = small / big
    K = (1.0 - r) ** 2 if expand else 0.5 * (1.0 - r)
    return K * max(mdot, 0.0) / (small * small)


def build_network(params: dict, op: OpPoint, mode: str = "sym"):
    """Return (network, src_nodes, tails, meta).

    mode = "sym"  : symmetric (both banks in phase) mode of the exhaust system.
    mode = "anti" : antisymmetric mode (pressure node at the centre of the
                    balance pipe).
    """
    ex = params["exhaust"]
    sim = params.get("sim", {})
    net = AcousticNetwork()
    grounded = []
    T = op.T
    mdot = max(float(op.mdot_bank), 0.0)
    # global damping multiplier and a flow-independent junction loss floor:
    # real exhaust resonances stay damped at zero flow (viscous/thermal losses
    # in the gas column), so R_ac must not vanish when mdot -> 0.
    ls = float(sim.get("loss_scale", 1.0))
    mdot_floor = float(sim.get("junction_mdot_floor", 0.0))
    net_mdot = mdot + mdot_floor

    # ---------------- primaries merging into the collector ------------------
    hd = ex["header"]
    d_p = hd["primary_d"] * MM
    L_p = hd["primary_L"] * MM
    d_c = hd["collector_d"] * MM
    n_prim = len(params["engine"]["bank_a"]) if "engine" in params else 3
    net.node("col")
    src_nodes = []
    for i in range(n_prim):
        sn = f"src{i}"
        net.node(sn)
        src_nodes.append(net.node_index[sn])
        net.add(Edge(a=sn, b=f"pc{i}", length=L_p, diam=d_p, T_in=T(0.0), T_out=T(L_p),
                     mdot=mdot / n_prim, nseg=6, label=f"primary{i}"))
        R = _res_ac(net_mdot, d_p, d_c, True)
        if R > 1e-6:
            net.add(Edge(a=f"pc{i}", b="col", length=0.0, diam=d_p, R_ac=R))
        else:
            net.add(Edge(a=f"pc{i}", b="col", length=1e-6, diam=d_p))

    L_col = hd["collector_L"] * MM
    net.add(Edge(a="col", b="cat_in", length=L_col, diam=d_c,
                 T_in=T(L_p), T_out=T(L_p + L_col), mdot=mdot, nseg=4, label="collector"))

    st = {"node": "cat_in", "d": d_c, "x": L_p + L_col}

    def add_chain(label, L_mm, d_mm, loss_a=0.0, loss_p=1.5, nseg=4, junc=True):
        loss_a = loss_a * ls
        """Append a uniform duct, inserting junction loss and end correction."""
        d = d_mm * MM
        ec = 0.0
        if junc and abs(d - st["d"]) > 1e-4:
            S1, S2 = _area(st["d"]), _area(d)
            small, big = min(S1, S2), max(S1, S2)
            R = _res_ac(net_mdot, st["d"], d, expand=(S2 > S1))
            if R > 1e-6:
                jn = f"j_{label}"
                net.add(Edge(a=st["node"], b=jn, length=0.0,
                             diam=float(np.sqrt(4.0 * small / np.pi)), R_ac=R))
                st["node"] = jn
            ec = 0.6 * float(np.sqrt(small / np.pi))
        nx = f"n_{label}"
        L = L_mm * MM
        x0, x1 = st["x"], st["x"] + L
        if L > 1e-9:
            net.add(Edge(a=st["node"], b=nx, length=L, diam=d, T_in=T(x0), T_out=T(x1),
                         mdot=mdot, loss_a=loss_a, loss_p=loss_p, nseg=nseg, end_corr=ec,
                         label=label))
            st["node"], st["d"], st["x"] = nx, d, x1
        else:
            net.node(nx)
            net.add(Edge(a=st["node"], b=nx, length=1e-6, diam=d, T_in=T(x0), T_out=T(x0),
                         mdot=mdot, nseg=1, label=label))
            st["node"] = nx
        return nx

    # ---------------- catalyst (US: one can per bank, 2 monoliths) ----------
    cat = ex.get("cat", {})
    if cat.get("enabled", True) and cat.get("L", 0.0) > 0:
        add_chain("cat", cat["L"], cat["body_d"], loss_a=cat.get("loss_a", 1.0),
                  loss_p=cat.get("loss_p", 0.5), nseg=3)

    # ---------------- section 1 ---------------------------------------------
    s1 = ex.get("section1", {})
    if s1.get("L", 0.0) > 0:
        add_chain("s1", s1["L"], s1["d"], loss_a=s1.get("loss_a", 0.05), loss_p=1.5, nseg=4)

    # ---------------- H / interference pipe ---------------------------------
    hp = ex.get("hpipe", {})
    if hp.get("enabled", True) and hp.get("L", 0.0) > 0:
        d_h = hp["d"] * MM
        L_h = hp["L"] * MM
        # The H pipe is a short cross tube between the two parallel bank pipes.  The
        # preset's L is the centre-to-centre spacing of those pipes (the owner
        # measured 9/16 in = 14.3 mm between 63.5 mm tubes -> c/c ~77 mm), so the
        # clear gap between the two bores is L_h - main_od.  Each bank sees one T
        # junction; the branch from the main bore to the symmetry plane is half that
        # gap.  A sharp T junction adds a side-branch end correction delta = D_b/3
        # (Bruggeman 1987; Tonon 2011, p. 121: delta_up,down = D_side/2 for the main
        # arms, delta_side = D_side/3 for the branch); at 100 Hz ka ~ 0.04, so the
        # lumped inertance is valid.  The main-arm corrections are not applied (the
        # rest of the network also carries no junction inertance for straight arms);
        # their effect is a ~1 % main-path lengthening, far smaller than the stub.
        D_main = float(hp.get("main_od", hp["d"] + 3.0)) * MM
        gap = max(L_h - D_main, 0.0)
        ec_tee = float(hp.get("end_corr_r", 2.0 / 3.0)) * 0.5 * d_h
        # The crossing pipe is shared by the two banks, so the symmetry plane sits at
        # the middle of the gap for both modes.  Symmetric (in-phase) mode: no flow
        # crosses the centre plane (U = 0 -> closed stub).  Antisymmetric
        # (bank-to-bank) mode: the plane is a pressure node (p = 0 -> grounded stub).
        # Both half-models therefore use the same stub length; using the full L_h for
        # the antisymmetric branch (as this code did) doubled the crossing pipe.
        L_stub = 0.5 * gap + ec_tee
        net.node("h_center")
        if mode == "sym":
            # symmetric mode: no flow crosses the centre plane -> closed stub
            net.add(Edge(a=st["node"], b="h_center", length=L_stub, diam=d_h,
                         T_in=T(st["x"]), T_out=T(st["x"] + L_stub),
                         mdot=hp.get("flow_frac", 0.0) * mdot,
                         loss_a=hp.get("loss_a", 1.5) * ls, loss_p=hp.get("loss_p", 1.2),
                         nseg=1, end_corr=0.0, label="h_stub"))
        else:
            # antisymmetric mode: pressure node on the centre plane -> grounded stub
            net.add(Edge(a=st["node"], b="h_center", length=L_stub, diam=d_h,
                         T_in=T(st["x"]), T_out=T(st["x"] + L_stub),
                         mdot=hp.get("flow_frac", 0.0) * mdot,
                         loss_a=hp.get("loss_a", 1.5) * ls, loss_p=hp.get("loss_p", 1.2),
                         nseg=1, end_corr=0.0, label="h_pipe"))
            grounded.append("h_center")

    # ---------------- section 2: front, resonator, rear ---------------------
    mf = ex.get("mid_front", {})
    if mf.get("L", 0.0) > 0:
        add_chain("mf", mf["L"], mf["d"], loss_a=mf.get("loss_a", 0.05), loss_p=1.5, nseg=4)

    rs = ex.get("resonator", {})
    if rs.get("enabled", True) and rs.get("L", 0.0) > 0:
        add_chain("res", rs["L"], rs["body_d"], loss_a=rs.get("loss_a", 1.0),
                  loss_p=rs.get("loss_p", 1.1), nseg=4)

    mr = ex.get("mid_rear", {})
    if mr.get("L", 0.0) > 0:
        add_chain("mr", mr["L"], mr["d"], loss_a=mr.get("loss_a", 0.05), loss_p=1.5, nseg=4)

    # ---------------- rear muffler: half can, stage chain -------------------
    d_muf = None
    mu = ex.get("muffler", {})
    if mu.get("enabled", True) and mu.get("L", 0.0) > 0:
        A_half = 0.5 * mu["width"] * MM * mu["height"] * MM
        d_muf = diam_eq_rect(mu["width"] * MM, mu["height"] * MM) / np.sqrt(2.0)
        stages = mu.get("stages", [{"type": "chamber", "frac": 1.0}])
        frac_sum = sum(s.get("frac", 1.0) for s in stages) or 1.0
        for k, stg in enumerate(stages):
            Ls = float(stg.get("frac", 1.0)) / frac_sum * mu["L"]
            if stg.get("type", "chamber") == "chamber":
                d_st = stg.get("d_eq", d_muf / MM)
                x_in = st["x"]
                n_in = st["node"]
                add_chain(f"mu{k}", Ls, d_st, loss_a=stg.get("loss_a", 0.15),
                          loss_p=stg.get("loss_p", 1.2), nseg=6)
                # The perforated core tube of a real chambered silencer runs straight
                # through the chamber in parallel with the expansion volume.  Without
                # that parallel path the 1-D expansion gives unphysically deep
                # transmission zeroes; the perforate keeps a (lossy) direct path.
                if stg.get("core", False):
                    d_core = stg.get("core_d", mu.get("inlet_d", 57.0))
                    net.add(Edge(a=n_in, b=st["node"], length=Ls * MM,
                                 diam=d_core * MM, T_in=T(x_in), T_out=T(st["x"]),
                                 mdot=mdot,
                                 loss_a=stg.get("core_loss_a", 6.0),
                                 loss_p=stg.get("loss_p", 1.2), nseg=4,
                                 label=f"core{k}"))
            else:  # absorber: perforated tube + packing keeps the bore
                add_chain(f"mu{k}", Ls, stg.get("d", mu.get("inlet_d", 57.0)),
                          loss_a=stg.get("loss_a", 3.0), loss_p=stg.get("loss_p", 1.2), nseg=4)

    # ---------------- tailpipes (n per side) + observer geometry ------------
    tp = ex.get("tailpipe", {})
    mic = sim.get("mic", {})
    d_mic = float(mic.get("dist", 1.0))         # m behind the tip plane
    y_mic = float(mic.get("offset", 0.0))       # m lateral offset of the mic
    z_mic = float(mic.get("height", 0.35))
    n_tips = int(tp.get("n_per_side", 1))
    y_tips = float(tp.get("y_tip", 0.35))       # m lateral position of each tip pair
    z_tip = float(tp.get("z_tip", z_mic))
    pitch = float(tp.get("y_pitch", 0.12))
    d_tip = tp.get("d", 60.0) * MM
    L_tp = tp.get("L", 160.0) * MM
    tails = []

    def _tail_geom(y_src):
        """Observer geometry for one tailpipe at lateral position y_src.

        The ground plane is z = 0, the image source sits at z = -z_tip, so the
        reflected path distance uses (z_tip + z_mic).  cos_g is the angle of the
        reflected path from the surface normal; cos_d1 / cos_d2 are the angles
        of the direct / reflected paths from the tailpipe axis (the mic is
        behind the tip plane, dx = d_mic).  exterior.tail_factor uses these for
        the spherical-wave image-source reflection and the mouth directivity.
        """
        dy = y_src - y_mic
        dz = z_tip - z_mic
        r1 = float(np.sqrt(d_mic ** 2 + dy ** 2 + dz ** 2))
        up = z_tip + z_mic
        r2 = float(np.sqrt(d_mic ** 2 + dy ** 2 + up ** 2))
        return {"r": r1, "r2": r2, "cos_g": float(up / r2),
                "cos_d1": float(d_mic / r1), "cos_d2": float(d_mic / r2)}

    d_tip_obs = tp.get("tip_d", tp.get("d", 60.0)) * MM
    for i in range(n_tips):
        tn = f"tail{i}"
        x0, x1 = st["x"], st["x"] + L_tp
        net.add(Edge(a=st["node"], b=tn, length=L_tp, diam=d_tip, T_in=T(x0), T_out=T(x1),
                     mdot=mdot / max(n_tips, 1), nseg=3, label=f"tail{i}"))
        st["x"] = x1
        y_i = y_tips + (i - (n_tips - 1) / 2.0) * pitch
        node = net.node_index[tn]
        tails.append({"node": node, "diam": d_tip_obs, "side": +1, "rad": True,
                      "y": y_i, **_tail_geom(y_i)})
        # mirror side: same tip node (symmetry), different distance to the mic
        tails.append({"node": node, "diam": d_tip_obs, "side": -1, "rad": False,
                      "y": y_i, **_tail_geom(-y_i)})

    meta = {"x_total": st["x"], "src_nodes": src_nodes, "tails": tails,
            "d_muffler_eq": d_muf, "n_prim": n_prim, "mode": mode, "grounded": grounded}
    return net, src_nodes, tails, meta


def load_params(path):
    with open(path) as fh:
        return json.load(fh)
