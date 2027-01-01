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


_TOPOLOGY_TYPES = ("duct", "chamber", "perforated", "helmholtz", "quarter_wave")


def _add_topology(net: AcousticNetwork, st: dict, comp_key: str, comp: dict,
                  topo: dict, T, mdot: float, net_mdot: float, ls: float,
                  area_scale: float):
    """Build a Branch 5 directed-graph component into ``net`` and advance ``st``.

    All preset lengths are mm, volumes litres, diameters inner; conversion to
    SI happens here.  ``area_scale`` is 0.5 for the shared rear muffler (half
    can convention) and 1.0 for the per-bank resonator.

    Lumped elements are represented by two new Edge kinds:
      * ``lumped_shunt`` : one-port shunt admittance 1/Z(f) at node ``a``
        (Helmholtz branch); its far end is the pressure reference p=0.
      * ``lumped_series``: two-terminal series impedance Z(f) between ``a``
        and ``b`` (perforate coupling, baffle-turn loss).
    """
    if not isinstance(topo, dict):
        raise ValueError(f"{comp_key}.topology must be an object")
    in_name = topo.get("in")
    out_name = topo.get("out")
    if not isinstance(in_name, str) or not in_name:
        raise ValueError(f"{comp_key}.topology: 'in' must be a non-empty node name")
    if not isinstance(out_name, str) or not out_name:
        raise ValueError(f"{comp_key}.topology: 'out' must be a non-empty node name")
    if in_name == out_name:
        raise ValueError(f"{comp_key}.topology: 'in' and 'out' must be different "
                         f"nodes (got {in_name!r} both)")
    raw_elements = topo.get("elements")
    if not isinstance(raw_elements, list) or not raw_elements:
        raise ValueError(f"{comp_key}.topology: 'elements' must be a non-empty list")

    def pn(name):
        return f"top_{comp_key}_{name}"

    adj: dict[str, list[tuple[str, float]]] = {}
    directed: dict[str, set] = {}
    degree: dict[str, int] = {}
    dead_nodes: set[str] = set()

    def touch(n):
        if n not in adj:
            adj[n] = []
            directed[n] = set()
            degree[n] = 0

    for n in (in_name, out_name):
        touch(n)

    def require_node(raw, key, i, typ):
        v = raw.get(key)
        if not isinstance(v, str) or not v:
            raise ValueError(f"{comp_key}.topology element[{i}] ({typ}): "
                             f"missing/invalid node name {key!r}")
        touch(v)
        return v

    def num(raw, key, i, typ, positive=True, default=None):
        v = raw.get(key, default)
        if v is None:
            raise ValueError(f"{comp_key}.topology element[{i}] ({typ}): "
                             f"missing numeric field {key!r}")
        try:
            v = float(v)
        except (TypeError, ValueError):
            raise ValueError(f"{comp_key}.topology element[{i}] ({typ}): "
                             f"field {key!r} must be numeric, got {raw.get(key)!r}")
        if positive and not v > 0.0:
            raise ValueError(f"{comp_key}.topology element[{i}] ({typ}): "
                             f"{key!r} must be > 0, got {v}")
        return v

    parsed = []
    for i, raw in enumerate(raw_elements):
        if not isinstance(raw, dict):
            raise ValueError(f"{comp_key}.topology element[{i}] must be an object")
        typ = raw.get("type")
        if typ not in _TOPOLOGY_TYPES:
            raise ValueError(f"{comp_key}.topology element[{i}]: unknown element "
                             f"type {typ!r} (known: {', '.join(_TOPOLOGY_TYPES)})")
        p = {"typ": typ, "idx": i, "raw": raw}
        if typ in ("duct", "chamber", "perforated"):
            a = require_node(raw, "a", i, typ)
            b = require_node(raw, "b", i, typ)
            if a == b:
                raise ValueError(f"{comp_key}.topology element[{i}] ({typ}): "
                                 f"connects node {a!r} to itself (duplicate node misuse)")
            L_mm = num(raw, "L", i, typ, positive=True)
            p["a"], p["b"], p["L_mm"] = a, b, L_mm
            adj[a].append((b, L_mm))
            adj[b].append((a, L_mm))
            directed[a].add(b)
            degree[a] += 1
            degree[b] += 1
            if typ == "duct":
                p["d"] = num(raw, "d", i, typ) * MM
                p["port_d"] = p["d"]
            elif typ == "chamber":
                w_mm = num(raw, "width", i, typ)
                h_mm = num(raw, "height", i, typ)
                baffle = raw.get("baffle", "none")
                if baffle is None:
                    baffle = "none"
                if not isinstance(baffle, str) or baffle.lower() not in ("none", "reversal"):
                    raise ValueError(f"{comp_key}.topology element[{i}] (chamber): "
                                     f"baffle must be 'none' or 'reversal', got {baffle!r}")
                baffle = baffle.lower()
                A_ch = area_scale * w_mm * MM * h_mm * MM
                d_eq = float(raw["d_eq"]) * MM if raw.get("d_eq") else float(np.sqrt(4.0 * A_ch / np.pi))
                p.update({"width": w_mm * MM, "height": h_mm * MM,
                          "baffle": baffle, "A_ch": A_ch, "d_eq": d_eq,
                          "port_d": d_eq})
            else:  # perforated
                d = num(raw, "d", i, typ) * MM
                phi = num(raw, "porosity", i, typ, positive=True)
                if phi > 1.0:
                    raise ValueError(f"{comp_key}.topology element[{i}] (perforated): "
                                     f"porosity must be <= 1, got {phi}")
                hole_d = num(raw, "hole_d", i, typ) * MM
                wall_mm = num(raw, "wall_mm", i, typ, positive=False)
                cav = raw.get("cavity")
                if not isinstance(cav, dict):
                    raise ValueError(f"{comp_key}.topology element[{i}] (perforated): "
                                     f"'cavity' object with width/height is required")
                cw = float(cav.get("width", 0.0)) * MM
                ch = float(cav.get("height", 0.0)) * MM
                if cw <= 0.0 or ch <= 0.0:
                    raise ValueError(f"{comp_key}.topology element[{i}] (perforated): "
                                     f"cavity width/height must be > 0")
                A_ann = area_scale * cw * ch - _area(d)
                if A_ann <= 0.0:
                    raise ValueError(f"{comp_key}.topology element[{i}] (perforated): "
                                     f"cavity area {area_scale*cw*ch:.6g} m^2 is not larger "
                                     f"than the core area {_area(d):.6g} m^2")
                d_cav = float(np.sqrt(4.0 * A_ann / np.pi))
                p.update({"d": d, "porosity": phi, "hole_d": hole_d,
                          "wall_m": wall_mm * MM, "A_ann": A_ann,
                          "d_cav": d_cav, "port_d": d,
                          "packing": raw.get("packing") or {}})
            parsed.append(p)
        elif typ == "helmholtz":
            at = require_node(raw, "at", i, typ)
            if "a" in raw or "b" in raw:
                raise ValueError(f"{comp_key}.topology element[{i}] (helmholtz): "
                                 f"uses 'at', not 'a'/'b' (duplicate node misuse)")
            neck_L = num(raw, "neck_L", i, typ) * MM
            neck_d = num(raw, "neck_d", i, typ) * MM
            vol_L = num(raw, "volume_L", i, typ)
            loss = num(raw, "loss", i, typ, positive=False, default=0.0)
            p.update({"at": at, "neck_L": neck_L, "neck_d": neck_d,
                      "volume_L": vol_L * 1e-3, "loss": loss})
            parsed.append(p)
        else:  # quarter_wave
            at = require_node(raw, "at", i, typ)
            if "a" in raw or "b" in raw:
                raise ValueError(f"{comp_key}.topology element[{i}] (quarter_wave): "
                                 f"uses 'at', not 'a'/'b' (duplicate node misuse)")
            L_mm = num(raw, "L", i, typ, positive=True)
            d = num(raw, "d", i, typ) * MM
            dead = f"__dead_qw{i}"
            while dead in adj:
                dead = "_" + dead
            touch(dead)
            dead_nodes.add(dead)
            adj[at].append((dead, L_mm))
            adj[dead].append((at, L_mm))
            degree[at] += 1
            degree[dead] += 1
            p.update({"at": at, "L_mm": L_mm, "d": d, "dead": dead,
                      "port_d": d})
            parsed.append(p)

    # ---- graph validation ------------------------------------------------
    dangling = sorted(n for n, d in degree.items() if d < 1)
    if dangling:
        raise ValueError(f"{comp_key}.topology: dangling node(s) with degree 0: "
                         f"{', '.join(dangling)}")
    # undirected connectivity
    seen = {in_name}
    stack = [in_name]
    while stack:
        u = stack.pop()
        for v, _w in adj[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    unreachable = sorted(set(adj) - seen)
    if unreachable:
        raise ValueError(f"{comp_key}.topology: graph is disconnected; "
                         f"unreachable node(s): {', '.join(unreachable)}")
    # directed path in -> out
    dseen = {in_name}
    stack = [in_name]
    while stack:
        u = stack.pop()
        for v in directed[u]:
            if v not in dseen:
                dseen.add(v)
                stack.append(v)
    if out_name not in dseen:
        raise ValueError(f"{comp_key}.topology: no directed path from in "
                         f"{in_name!r} to out {out_name!r}")

    # shortest distance from 'in' (mm) drives the T(x) cooling profile
    import heapq
    dist = {in_name: 0.0}
    heap = [(0.0, in_name)]
    while heap:
        du, u = heapq.heappop(heap)
        if du > dist.get(u, np.inf):
            continue
        for v, w in adj[u]:
            nd = du + w
            if nd < dist.get(v, np.inf):
                dist[v] = nd
                heapq.heappush(heap, (nd, v))

    x0 = float(st["x"])
    node_x = {n: x0 + dist[n] * MM for n in adj}

    def Tnode(n):
        return float(T(node_x[n]))

    def port_d_at(node, exclude_idx=None, main_only=False):
        for q in parsed:
            if q["idx"] == exclude_idx:
                continue
            if q["typ"] in ("duct", "chamber", "perforated"):
                if q["a"] == node:
                    return q["port_d"]
                if q["b"] == node:
                    return q["port_d"]
            elif q["typ"] == "quarter_wave" and not main_only and q["at"] == node:
                return q["port_d"]
        return None

    d_in = port_d_at(in_name, main_only=True) or port_d_at(in_name)
    d_out = port_d_at(out_name, main_only=True) or port_d_at(out_name)

    # ---- external upstream connector (same junction/end-correction rule as
    # the stage chain) -------------------------------------------------------
    old_node = st["node"]
    d_up = float(st["d"])
    ec_in = 0.0
    if d_in is None:
        d_in = d_up
    if abs(d_in - d_up) > 1e-4:
        S1, S2 = _area(d_up), _area(d_in)
        small, big = min(S1, S2), max(S1, S2)
        Rj = _res_ac(net_mdot, d_up, d_in, expand=(S2 > S1))
        if Rj > 1e-6:
            net.add(Edge(a=old_node, b=pn(in_name), length=0.0,
                         diam=float(np.sqrt(4.0 * small / np.pi)), R_ac=Rj,
                         label=f"{comp_key}_inlet_junc"))
        else:
            net.add(Edge(a=old_node, b=pn(in_name), length=1e-6, diam=d_in,
                         T_in=Tnode(in_name), T_out=Tnode(in_name), mdot=mdot,
                         nseg=1, label=f"{comp_key}_inlet"))
        ec_in = 0.6 * float(np.sqrt(small / np.pi))
    else:
        net.add(Edge(a=old_node, b=pn(in_name), length=1e-6, diam=d_in,
                     T_in=Tnode(in_name), T_out=Tnode(in_name), mdot=mdot,
                     nseg=1, label=f"{comp_key}_inlet"))

    # ---- build element edges ------------------------------------------------
    for p in parsed:
        i = p["idx"]
        typ = p["typ"]
        raw = p["raw"]
        if typ == "duct":
            a, b = p["a"], p["b"]
            ec = ec_in if a == in_name else 0.0
            net.add(Edge(a=pn(a), b=pn(b), length=p["L_mm"] * MM, diam=p["d"],
                         T_in=Tnode(a), T_out=Tnode(b),
                         mdot=mdot * float(raw.get("mdot_frac", 1.0)),
                         loss_a=float(raw.get("loss_a", 0.05)) * ls,
                         loss_p=float(raw.get("loss_p", 1.5)),
                         nseg=int(raw.get("nseg", 4)), end_corr=ec,
                         label=f"{comp_key}_duct{i}"))
        elif typ == "chamber":
            a, b = p["a"], p["b"]
            d_eq = p["d_eq"]
            L_m = p["L_mm"] * MM
            ec_a = ec_in if a == in_name else 0.0
            ec_b = 0.0
            R_a = 0.0
            R_b = 0.0
            da_neigh = port_d_at(a, exclude_idx=i, main_only=True)
            db_neigh = port_d_at(b, exclude_idx=i, main_only=True)
            if p["baffle"] == "reversal":
                # Both ports on the same end wall: Borda-Carnot expansion at
                # each port + K=1.0 180-deg turn loss + end correction on both
                # ports.  Engineering estimate, not a validated 3-D result.
                da = da_neigh or d_eq
                db = db_neigh or d_eq
                R_a = (_res_ac(net_mdot, da, d_eq, expand=True)
                       + _res_ac(net_mdot, db, d_eq, expand=True)
                       + ph.baffle_turn_loss(net_mdot, min(da, db),
                                             K=ph.BAFFLE_TURN_K))
                ec_a += 0.6 * 0.5 * da
                ec_b += 0.6 * 0.5 * db
            else:
                if da_neigh is not None:
                    R_a = _res_ac(net_mdot, da_neigh, d_eq,
                                  expand=(_area(d_eq) > _area(da_neigh)))
                if db_neigh is not None:
                    R_b = _res_ac(net_mdot, d_eq, db_neigh,
                                  expand=(_area(db_neigh) > _area(d_eq)))
            n0 = pn(a)
            n_ch_b = pn(b)
            if R_a > 1e-6:
                mid = f"{pn('__ch')}{i}_a"
                net.add(Edge(a=n0, b=mid, length=0.0, diam=d_eq, T_in=Tnode(a),
                             T_out=Tnode(a), mdot=0.0, nseg=1, kind="lumped_series",
                             Z_model="resistance", Z_params={"R": R_a},
                             label=f"{comp_key}_baffle_a{i}"))
                n0 = mid
            if R_b > 1e-6:
                n_ch_b = f"{pn('__ch')}{i}_b"
            net.add(Edge(a=n0, b=n_ch_b, length=L_m, diam=d_eq,
                         T_in=Tnode(a), T_out=Tnode(b),
                         mdot=mdot * float(raw.get("mdot_frac", 1.0)),
                         loss_a=float(raw.get("loss_a", 0.1)) * ls,
                         loss_p=float(raw.get("loss_p", 1.2)),
                         nseg=int(raw.get("nseg", 4)),
                         end_corr=ec_a + ec_b,
                         label=f"{comp_key}_chamber{i}"))
            if R_b > 1e-6:
                net.add(Edge(a=n_ch_b, b=pn(b), length=0.0, diam=d_eq,
                             T_in=Tnode(b), T_out=Tnode(b), mdot=0.0, nseg=1,
                             kind="lumped_series", Z_model="resistance",
                             Z_params={"R": R_b},
                             label=f"{comp_key}_baffle_b{i}"))
            if raw.get("core", False):
                d_core = float(raw.get("core_d", comp.get("inlet_d", 57.0))) * MM
                net.add(Edge(a=pn(a), b=pn(b), length=L_m, diam=d_core,
                             T_in=Tnode(a), T_out=Tnode(b), mdot=mdot,
                             loss_a=float(raw.get("core_loss_a", 6.0)) * ls,
                             loss_p=float(raw.get("loss_p", 1.2)),
                             nseg=int(raw.get("core_nseg", 4)),
                             label=f"{comp_key}_core{i}"))
        elif typ == "perforated":
            a, b = p["a"], p["b"]
            L_m = p["L_mm"] * MM
            nseg = max(1, int(raw.get("nseg", 4)))
            seg_len = L_m / nseg
            d = p["d"]
            d_cav = p["d_cav"]
            pack = p["packing"] if isinstance(p["packing"], dict) else {}
            pack_la = float(pack.get("loss_a", 0.0)) * ls
            pack_lp = float(pack.get("loss_p", 1.2))
            core_la = float(raw.get("loss_a", 0.05)) * ls
            core_lp = float(raw.get("loss_p", 1.5))
            mf = float(raw.get("mdot_frac", 1.0))
            xa_m = node_x[a]
            xb_m = node_x[b]
            c_prev = pn(a)
            v_prev = f"{pn('__p')}{i}_v0"
            net.node(v_prev)
            for k in range(nseg):
                t0 = k / nseg
                tm = (k + 0.5) / nseg
                t1 = (k + 1) / nseg
                xmid_m = xa_m + (xb_m - xa_m) * tm
                Tm = float(T(xmid_m))
                c_mid = f"{pn('__p')}{i}_cm{k}"
                v_mid = f"{pn('__p')}{i}_vm{k}"
                c_next = pn(b) if k == nseg - 1 else f"{pn('__p')}{i}_c{k+1}"
                v_next = f"{pn('__p')}{i}_v{k+1}"
                x0m = xa_m + (xb_m - xa_m) * t0
                x1m = xa_m + (xb_m - xa_m) * t1
                T0m, T1m = float(T(x0m)), float(T(x1m))
                ec_here = (ec_in if (k == 0 and a == in_name) else 0.0)
                net.add(Edge(a=c_prev, b=c_mid, length=0.5 * seg_len, diam=d,
                             T_in=T0m, T_out=Tm, mdot=mdot * mf,
                             loss_a=core_la, loss_p=core_lp, nseg=1,
                             end_corr=ec_here,
                             label=f"{comp_key}_perfcore{i}_{k}a"))
                net.add(Edge(a=c_mid, b=c_next, length=0.5 * seg_len, diam=d,
                             T_in=Tm, T_out=T1m, mdot=mdot * mf,
                             loss_a=core_la, loss_p=core_lp, nseg=1,
                             label=f"{comp_key}_perfcore{i}_{k}b"))
                net.add(Edge(a=v_prev, b=v_mid, length=0.5 * seg_len, diam=d_cav,
                             T_in=T0m, T_out=Tm, mdot=0.0,
                             loss_a=pack_la, loss_p=pack_lp, nseg=1,
                             label=f"{comp_key}_perfcav{i}_{k}a"))
                net.add(Edge(a=v_mid, b=v_next, length=0.5 * seg_len, diam=d_cav,
                             T_in=Tm, T_out=T1m, mdot=0.0,
                             loss_a=pack_la, loss_p=pack_lp, nseg=1,
                             label=f"{comp_key}_perfcav{i}_{k}b"))
                net.add(Edge(a=c_mid, b=v_mid, length=0.0, diam=d,
                             T_in=Tm, T_out=Tm, mdot=0.0, nseg=1,
                             kind="lumped_series", Z_model="perforate_seg",
                             Z_params={"d_core": d, "seg_len": seg_len,
                                       "porosity": p["porosity"],
                                       "hole_d": p["hole_d"],
                                       "wall_m": p["wall_m"],
                                       "loss": float(raw.get("perf_loss", 0.0))},
                             label=f"{comp_key}_perf{i}_seg{k}"))
                c_prev, v_prev = c_next, v_next
        elif typ == "helmholtz":
            at = p["at"]
            net.add(Edge(a=pn(at), b="", length=0.0, diam=p["neck_d"],
                         T_in=Tnode(at), T_out=Tnode(at), mdot=0.0, nseg=1,
                         kind="lumped_shunt", Z_model="helmholtz",
                         Z_params={"neck_L": p["neck_L"], "neck_d": p["neck_d"],
                                   "volume_L": p["volume_L"], "loss": p["loss"]},
                         label=f"{comp_key}_helmholtz{i}"))
        else:  # quarter_wave: ordinary closed-end stub duct
            at, dead = p["at"], p["dead"]
            net.add(Edge(a=pn(at), b=pn(dead), length=p["L_mm"] * MM, diam=p["d"],
                         T_in=Tnode(at), T_out=Tnode(dead),
                         mdot=mdot * float(raw.get("mdot_frac", 0.0)),
                         loss_a=float(raw.get("loss_a", 0.1)) * ls,
                         loss_p=float(raw.get("loss_p", 1.2)),
                         nseg=int(raw.get("nseg", 2)),
                         label=f"{comp_key}_quarterwave{i}"))

    # ---- advance state ------------------------------------------------------
    st["node"] = pn(out_name)
    st["x"] = x0 + dist[out_name] * MM
    st["d"] = d_out if d_out is not None else st["d"]
    return st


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
    d_c = hd["collector_d"] * MM
    n_prim = len(params["engine"]["bank_a"]) if "engine" in params else 3

    # Branch 4 finding: slight primary-runner asymmetry breaks exact two-bank
    # cancellation.  ``primary_L`` / ``primary_d`` may be a scalar (legacy) or
    # a per-primary list in mm (bank_a order).  ``primary_spread_mm`` (only
    # when ``primary_L`` is a scalar) expands deterministically to a linear
    # spread over [-spread, +spread] across the primaries, e.g. [-15, 0, +15]
    # mm for 3 cylinders.  No randomness: the same preset always gives the
    # same ordered lengths.
    spread_mm = float(hd.get("primary_spread_mm", 0.0) or 0.0)
    if spread_mm < 0.0:
        raise ValueError(f"header.primary_spread_mm must be >= 0, got {spread_mm}")

    def _per_primary(raw, name, allow_spread=False):
        if isinstance(raw, (list, tuple)):
            if len(raw) != n_prim:
                raise ValueError(
                    f"header.{name} list has {len(raw)} entries but the engine "
                    f"has {n_prim} primary cylinders (bank_a order)")
            vals = [float(x) for x in raw]
            if any(not v > 0.0 for v in vals):
                raise ValueError(f"header.{name} entries must all be > 0, got {vals}")
            return vals
        if not isinstance(raw, (int, float)) or isinstance(raw, bool):
            raise ValueError(f"header.{name} must be a number or a list of "
                             f"{n_prim} numbers, got {raw!r}")
        base = float(raw)
        if not base > 0.0:
            raise ValueError(f"header.{name} must be > 0, got {base}")
        if allow_spread and spread_mm > 0.0:
            if n_prim == 1:
                offs = [0.0]
            else:
                offs = list(np.linspace(-spread_mm, spread_mm, n_prim))
            vals = [base + o for o in offs]
            if any(not v > 0.0 for v in vals):
                raise ValueError(f"header.primary_spread_mm {spread_mm} makes "
                                 f"{name} non-positive: {vals}")
            return vals
        return [base] * n_prim

    L_p_mm_list = _per_primary(hd["primary_L"], "primary_L", allow_spread=True)
    d_p_mm_list = _per_primary(hd["primary_d"], "primary_d")
    L_p_list = [x * MM for x in L_p_mm_list]
    d_p_list = [x * MM for x in d_p_mm_list]
    # downstream T(x) main path starts at the longest runner (identical to the
    # scalar L_p when the header is symmetric -> bit-identical legacy path)
    L_p = max(L_p_list)
    d_p = d_p_list[0]

    net.node("col")
    src_nodes = []
    for i in range(n_prim):
        sn = f"src{i}"
        net.node(sn)
        src_nodes.append(net.node_index[sn])
        Li = L_p_list[i]
        di = d_p_list[i]
        net.add(Edge(a=sn, b=f"pc{i}", length=Li, diam=di, T_in=T(0.0), T_out=T(Li),
                     mdot=mdot / n_prim, nseg=6, label=f"primary{i}"))
        R = _res_ac(net_mdot, di, d_c, True)
        if R > 1e-6:
            net.add(Edge(a=f"pc{i}", b="col", length=0.0, diam=di, R_ac=R))
        else:
            net.add(Edge(a=f"pc{i}", b="col", length=1e-6, diam=di))

    L_col = hd["collector_L"] * MM
    net.add(Edge(a="col", b="cat_in", length=L_col, diam=d_c,
                 T_in=T(L_p), T_out=T(L_p + L_col), mdot=mdot, nseg=4, label="collector"))

    st = {"node": "cat_in", "d": d_c, "x": L_p + L_col}
    header_meta = {
        "primary_L_mm": [float(x) for x in L_p_mm_list],
        "primary_d_mm": [float(x) for x in d_p_mm_list],
        "primary_spread_mm": spread_mm,
        "delta_mm": float(max(L_p_mm_list) - min(L_p_mm_list)),
        "asym": bool(max(L_p_mm_list) - min(L_p_mm_list) > 1e-9
                     or max(d_p_mm_list) - min(d_p_mm_list) > 1e-9),
    }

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
        if str(cat.get("model", "lossy_pipe")) == "monolith":
            from .monolith import monolith_geometry
            mg = monolith_geometry(cat)
            L_can = float(cat["L"]) * MM
            n_brick = int(cat.get("n_sec", 2))
            L_brick = float(cat.get("brick_L", 120.0)) * MM
            if n_brick < 1 or L_brick <= 0.0:
                raise ValueError("cat.n_sec / cat.brick_L must define >= 1 brick")
            gap = (L_can - n_brick * L_brick) / (n_brick + 1)
            if gap < -1e-9:
                raise ValueError(
                    f"cat.L={cat['L']} mm cannot hold {n_brick} x {L_brick/MM:g} mm "
                    "bricks")
            gap = max(gap, 0.0)
            d_body = float(cat["body_d"]) * MM
            # inlet expansion + first gas gap; add_chain supplies the collector
            # junction loss and the 0.6*sqrt(S_small/pi) area-change end corr.
            add_chain("cat", gap / MM, cat["body_d"], nseg=1)
            zparams = {
                "cell_density_cpsi": mg["cpsi"], "wall_mm": mg["wall_m"] / MM,
                "open_area_ratio": mg["open_area_ratio"],
                "brick_d": mg["brick_d_m"] / MM,
            }
            for k in range(n_brick):
                lab = f"cat_brick{k}"
                nx = f"n_{lab}"
                x0, x1 = st["x"], st["x"] + L_brick
                net.add(Edge(a=st["node"], b=nx, length=L_brick, diam=d_body,
                             T_in=T(x0), T_out=T(x1), mdot=mdot,
                             end_corr=mg["end_corr_m"], nseg=1,
                             kind="monolith", Z_model="narrow_channel",
                             Z_params=dict(zparams), label=lab))
                st["node"], st["d"], st["x"] = nx, d_body, x1
                if k < n_brick - 1:
                    add_chain(f"cat_gap{k}", gap / MM, cat["body_d"],
                              nseg=1, junc=False)
            # outlet gas gap to the can exit
            add_chain("cat_out", gap / MM, cat["body_d"], nseg=1, junc=False)
        else:
            add_chain("cat", cat["L"], cat["body_d"],
                      loss_a=cat.get("loss_a", 1.0),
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
    if rs.get("enabled", True) and (rs.get("topology") or rs.get("L", 0.0) > 0):
        if rs.get("topology"):
            _add_topology(net, st, "res", rs, rs["topology"], T, mdot, net_mdot,
                          ls, area_scale=1.0)
        else:
            add_chain("res", rs["L"], rs["body_d"], loss_a=rs.get("loss_a", 1.0),
                      loss_p=rs.get("loss_p", 1.1), nseg=4)

    mr = ex.get("mid_rear", {})
    if mr.get("L", 0.0) > 0:
        add_chain("mr", mr["L"], mr["d"], loss_a=mr.get("loss_a", 0.05), loss_p=1.5, nseg=4)

    # ---------------- rear muffler: half can, stage chain -------------------
    d_muf = None
    mu = ex.get("muffler", {})
    if mu.get("enabled", True) and (mu.get("topology") or mu.get("L", 0.0) > 0):
        if mu.get("topology"):
            if mu.get("width") and mu.get("height"):
                d_muf = diam_eq_rect(mu["width"] * MM, mu["height"] * MM) / np.sqrt(2.0)
            _add_topology(net, st, "muf", mu, mu["topology"], T, mdot, net_mdot,
                          ls, area_scale=0.5)
        else:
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
        return tail_geometry(params, y_src, y_mic)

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
            "d_muffler_eq": d_muf, "n_prim": n_prim, "mode": mode,
            "grounded": grounded, "header": header_meta}
    # ---- Branch 6: vibroacoustic pipe-shell (only when sim.shell present) --
    # The whole branch hangs off ``sim.shell``: absent => nothing is added to
    # ``tails`` or ``meta`` and the legacy return value is bit-identical.
    shells = []
    if sim.get("shell") is not None:
        from . import shell_vib as sv
        tip_nodes = [t["node"] for t in tails if t.get("rad", True)]
        xs = sv.axial_positions(net, tip_nodes, st["x"])
        shells = sv.shell_sections(
            params, net, sim, {"d_mic": d_mic, "y_mic": y_mic, "z_mic": z_mic},
            xs, st["x"])
        for sd in shells:
            tails.append({"node": sd["node_a"], "node_b": sd["node_b"],
                          "diam": sd["d"], "r": sd["r_mic"], "side": 1,
                          "rad": False, "shell": sd})
        meta["shells"] = shells
    return net, src_nodes, tails, meta


def tail_geometry(params, y_src, y_mic=None):
    """Observer geometry for one tailpipe tip at lateral position ``y_src``.

    Shared by :func:`build_network` (which stores these keys in every tail dict
    as ``r`` / ``r2`` / ``cos_g`` / ``cos_d1`` / ``cos_d2``) and by the stereo
    observer (``exhaustsim/stereo.py``), so the single-ear and dual-ear
    geometries can never drift apart.  ``y_mic`` lets the caller move the
    observer laterally (the left/right ear of Upgrade 5) without touching the
    preset.
    """
    tp = params.get("exhaust", {}).get("tailpipe", {})
    mic = params.get("sim", {}).get("mic", {})
    d_mic = float(mic.get("dist", 1.0))         # m behind the tip plane
    if y_mic is None:
        y_mic = float(mic.get("offset", 0.0))   # m lateral offset of the mic
    z_mic = float(mic.get("height", 0.35))
    z_tip = float(tp.get("z_tip", z_mic))
    dy = y_src - y_mic
    dz = z_tip - z_mic
    r1 = float(np.sqrt(d_mic ** 2 + dy ** 2 + dz ** 2))
    up = z_tip + z_mic
    r2 = float(np.sqrt(d_mic ** 2 + dy ** 2 + up ** 2))
    return {"r": r1, "r2": r2, "cos_g": float(up / r2),
            "cos_d1": float(d_mic / r1), "cos_d2": float(d_mic / r2)}


def observer_tails(params, y_mic=None):
    """All tailpipe tips of a preset with their observer geometry (no network).

    Returns a list of dicts {side, y, r, r2, cos_g, cos_d1, cos_d2} in the same
    order as ``meta["tails"]`` of :func:`build_network`: for every tip the
    radiating side (+1, y = y_i) and its mirror ghost (-1, y = -y_i).
    """
    tp = params.get("exhaust", {}).get("tailpipe", {})
    n_tips = int(tp.get("n_per_side", 1))
    y_tips = float(tp.get("y_tip", 0.35))
    pitch = float(tp.get("y_pitch", 0.12))
    out = []
    for i in range(n_tips):
        y_i = y_tips + (i - (n_tips - 1) / 2.0) * pitch
        out.append({"side": +1, "y": y_i, **tail_geometry(params, y_i, y_mic)})
        out.append({"side": -1, "y": -y_i, **tail_geometry(params, -y_i, y_mic)})
    return out


def load_params(path):
    with open(path) as fh:
        return json.load(fh)
