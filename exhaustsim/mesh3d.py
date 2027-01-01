"""Branch 7 Phase 0 — preset JSON -> 3-D geometry (watertight STL + LBM voxel mask).

Pure numpy + stdlib: no mesh library, no CAD kernel, no new dependency.
Design note: ``docs/research/branch7_phase0_mesh_notes.md``.

Conventions
-----------
* Every length is **millimetres**; every volume is **mm^3**.
* Vehicle frame (spec §4.3): **x aft, y lateral (+ = right), z up**, ``z = 0`` the
  ground plane, origin on the rear-axle centreline.  The presets carry no routing,
  so every *placement* constant is an ``[estimate]`` collected in :data:`LAYOUT`;
  the *dimensions* (lengths, diameters, wall, cavity, topology element lengths)
  come from the preset verbatim.
* Each solid is a closed triangulated surface (every edge shared by exactly two
  triangles, outwards normals, positive enclosed volume) and carries the analytic
  primitive it was meshed from, so point-in-solid tests, analytic volumes and
  station cross-sections are exact rather than sampled.
* ``role`` is ``"fluid"`` (the acoustic domain: duct bores, chambers, the muffler
  cavity) or ``"material"`` (can wall, baffle plates, perforated sleeve, resonator
  shell).  ``voxelize`` returns the **fluid** mask: union of the fluid solids
  minus the material solids.  ``write_stl`` writes the ``export=True`` solids
  (fluid pipe bodies as closed cylinders, structure as closed shells; no internal
  faces, coincident surfaces suppressed — see ``Solid.export``).

Preset key -> 3-D solid mapping (see the notes doc for the full table)
----------------------------------------------------------------------
``exhaust.header.primary_L[i]``, ``primary_d``  -> ``header.primary.i``  cylinder
                                        (+ one 90 deg port elbow, same centreline
                                        length) - one per cylinder of the bank
``exhaust.header.collector_L``, ``collector_d`` -> ``header.collector``  cone
                                        frustum, entry = 3-boar tangent packing
``exhaust.cat``                         -> ``cat``        cylinder
``exhaust.section1``                    -> ``section1``   cylinder
``exhaust.hpipe``                       -> ``hpipe``      transverse cylinder
``exhaust.mid_front``                   -> ``mid_front``  cylinder
``exhaust.resonator``                   -> ``resonator.can`` (fluid), ``.shell``
                                        (material tube), ``.core`` (fluid)
``exhaust.mid_rear``                    -> ``mid_rear``   cylinder
``exhaust.muffler`` + ``.topology``     -> ``muffler.shell`` (box shell),
                                        ``.cavity``, ``.inlet_duct``, ``.core``,
                                        ``.sleeve`` (annulus), ``.outlet_duct``,
                                        ``.baffle.k`` (plate with round hole)
``exhaust.tailpipe``                    -> ``tailpipe.k`` cylinder, ``n_per_side``
                                        per side at ``y_tip +/- y_pitch/2``,
                                        ``z = z_tip``
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import struct
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

__all__ = [
    "BUDGET_WASTE", "LAYOUT", "Solid", "Scene", "Cylinder", "Frustum", "Tube",
    "Box", "BoxShell", "PlateHole", "Elbow", "build_scene", "build_module_scene",
    "voxelize", "station_slices", "write_stl", "read_stl", "scene_stats", "main",
]

#: spec §2.2 cell budget: ``N = 1.35 * V_fluid / dx^3`` (cut-cell/staircase waste
#: ~1.27 for a 57-60 mm bore, ~1.05 for a boxy can, plus the sponge).
BUDGET_WASTE = 1.35

#: 3 equal circles of diameter d tangent inside a circle: D = d (1 + 2/sqrt(3)).
_MERGE_PACKING = 1.0 + 2.0 / math.sqrt(3.0)

#: Layout constants that the presets do not define.  All ``[estimate]``.
LAYOUT = {
    "bank_y_mm": 40.0,          # bank centreline lateral offset; 2*40 = 80 ~ h-pipe c/c 77
    "axis_z_mm": 330.0,         # exhaust centreline height (z_tip = 350 mm, can 175 tall)
    "can_center_x_mm": 0.0,     # rear axle at the can mid-depth
    "cat_stagger_mm": 130.0,    # longitudinal stagger so the two 120 mm cats clear
    "primary_bend_r_mm": 60.0,  # primary port bend radius
    "primary_bend_deg": 90.0,   # primary port bend angle
    "res_shell_wall_mm": 1.0,   # resonator shell wall when the topology has no wall_mm
    "stub_default_mm": 120.0,   # inlet/outlet stub length when there is no topology
    "module_duct_L_mm": 1000.0,  # spec §2.2 budget case: can + 1.0 m of 60 mm duct
    "module_duct_d_mm": 60.0,
}


# --------------------------------------------------------------------------- #
# geometry helpers
# --------------------------------------------------------------------------- #
def _unit(v):
    v = np.asarray(v, dtype=np.float64)
    n = float(np.linalg.norm(v))
    if not n > 0.0:
        raise ValueError("zero-length direction")
    return v / n


def _orth_basis(u):
    """Right-handed orthonormal (e1, e2) with e1 x e2 = u."""
    a = np.array([1.0, 0.0, 0.0]) if abs(float(u[0])) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = a - float(a @ u) * u
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    return e1, e2


class _MB:
    """Triangle-mesh builder with coordinate-keyed vertex welding."""

    __slots__ = ("v", "_map", "f")

    def __init__(self):
        self.v = []
        self._map = {}
        self.f = []

    def vid(self, p):
        key = (round(float(p[0]), 4), round(float(p[1]), 4), round(float(p[2]), 4))
        i = self._map.get(key)
        if i is None:
            i = len(self.v)
            self._map[key] = i
            self.v.append((float(p[0]), float(p[1]), float(p[2])))
        return i

    def tri(self, a, b, c):
        n = len({a, b, c})
        if n == 3:
            self.f.append((a, b, c))
        elif n == 0:
            return

    def quad(self, a, b, c, d):
        # a,b,c,d CCW seen from outside.  Degenerate corners collapse to a tri.
        ids = [a, b, c, d]
        if len(set(ids)) == 4:
            self.f.append((a, b, c))
            self.f.append((a, c, d))
        elif len(set(ids)) == 3:
            keep = [x for i, x in enumerate(ids) if ids[i] != ids[i - 1]]
            if len(keep) == 3:
                self.f.append(tuple(keep))

    def arrays(self):
        V = np.asarray(self.v, dtype=np.float64).reshape(-1, 3)
        F = np.asarray(self.f, dtype=np.int64).reshape(-1, 3)
        return V, F


class _Prim:
    """Analytic primitive: exact inside test + watertight triangulation."""

    kind = "prim"

    def bounds(self):
        raise NotImplementedError

    def inside(self, X, Y, Z):
        raise NotImplementedError

    def build(self, mb):
        raise NotImplementedError

    def volume(self):
        raise NotImplementedError


class Cylinder(_Prim):
    kind = "cylinder"

    def __init__(self, p0, p1, d, n=64, cap0=True, cap1=True):
        self.p0 = np.asarray(p0, dtype=np.float64)
        self.p1 = np.asarray(p1, dtype=np.float64)
        self.d = float(d)
        self.r = 0.5 * self.d
        self.n = int(n)
        self.cap0 = bool(cap0)
        self.cap1 = bool(cap1)
        v = self.p1 - self.p0
        self.L = float(np.linalg.norm(v))
        if not self.L > 0.0:
            raise ValueError("Cylinder: zero length")
        if not self.r > 0.0:
            raise ValueError("Cylinder: non-positive diameter")
        self.u = v / self.L
        self.e1, self.e2 = _orth_basis(self.u)

    def bounds(self):
        return (np.minimum(self.p0, self.p1) - self.r,
                np.maximum(self.p0, self.p1) + self.r)

    def _ring(self, c, r):
        a = 2.0 * np.pi * np.arange(self.n) / self.n
        return c[None, :] + r * (np.cos(a)[:, None] * self.e1[None, :]
                                 + np.sin(a)[:, None] * self.e2[None, :])

    def inside(self, X, Y, Z):
        ax = X - self.p0[0]
        ay = Y - self.p0[1]
        az = Z - self.p0[2]
        t = ax * self.u[0] + ay * self.u[1] + az * self.u[2]
        px = ax - t * self.u[0]
        py = ay - t * self.u[1]
        pz = az - t * self.u[2]
        return (t >= 0.0) & (t <= self.L) & (px * px + py * py + pz * pz <= self.r * self.r)

    def build(self, mb):
        r0 = [mb.vid(p) for p in self._ring(self.p0, self.r)]
        r1 = [mb.vid(p) for p in self._ring(self.p1, self.r)]
        n = self.n
        for i in range(n):
            j = (i + 1) % n
            mb.quad(r0[i], r0[j], r1[j], r1[i])
        if self.cap0:
            c = mb.vid(self.p0)
            for i in range(n):
                mb.tri(c, r0[(i + 1) % n], r0[i])
        if self.cap1:
            c = mb.vid(self.p1)
            for i in range(n):
                mb.tri(c, r1[i], r1[(i + 1) % n])

    def volume(self):
        return math.pi * self.r * self.r * self.L


class Frustum(_Prim):
    kind = "frustum"

    def __init__(self, p0, p1, d0, d1, n=64, cap0=True, cap1=True):
        self.p0 = np.asarray(p0, dtype=np.float64)
        self.p1 = np.asarray(p1, dtype=np.float64)
        self.d0 = float(d0)
        self.d1 = float(d1)
        self.r0 = 0.5 * self.d0
        self.r1 = 0.5 * self.d1
        self.n = int(n)
        self.cap0 = bool(cap0)
        self.cap1 = bool(cap1)
        v = self.p1 - self.p0
        self.L = float(np.linalg.norm(v))
        if not self.L > 0.0:
            raise ValueError("Frustum: zero length")
        self.u = v / self.L
        self.e1, self.e2 = _orth_basis(self.u)

    def bounds(self):
        rmax = max(self.r0, self.r1)
        return (np.minimum(self.p0, self.p1) - rmax,
                np.maximum(self.p0, self.p1) + rmax)

    def _ring(self, c, r):
        a = 2.0 * np.pi * np.arange(self.n) / self.n
        return c[None, :] + r * (np.cos(a)[:, None] * self.e1[None, :]
                                 + np.sin(a)[:, None] * self.e2[None, :])

    def inside(self, X, Y, Z):
        ax = X - self.p0[0]
        ay = Y - self.p0[1]
        az = Z - self.p0[2]
        t = ax * self.u[0] + ay * self.u[1] + az * self.u[2]
        px = ax - t * self.u[0]
        py = ay - t * self.u[1]
        pz = az - t * self.u[2]
        r = self.r0 + (self.r1 - self.r0) * np.clip(t / self.L, 0.0, 1.0)
        return (t >= 0.0) & (t <= self.L) & (px * px + py * py + pz * pz <= r * r)

    def build(self, mb):
        r0 = [mb.vid(p) for p in self._ring(self.p0, self.r0)]
        r1 = [mb.vid(p) for p in self._ring(self.p1, self.r1)]
        n = self.n
        for i in range(n):
            j = (i + 1) % n
            mb.quad(r0[i], r0[j], r1[j], r1[i])
        if self.cap0:
            c = mb.vid(self.p0)
            for i in range(n):
                mb.tri(c, r0[(i + 1) % n], r0[i])
        if self.cap1:
            c = mb.vid(self.p1)
            for i in range(n):
                mb.tri(c, r1[i], r1[(i + 1) % n])

    def volume(self):
        return (math.pi * self.L / 12.0) * (self.d0 ** 2 + self.d0 * self.d1 + self.d1 ** 2)


class Tube(_Prim):
    """Concentric annulus along a segment (pipe wall / perforated sleeve)."""

    kind = "tube"

    def __init__(self, p0, p1, d_in, d_out, n=64):
        self.p0 = np.asarray(p0, dtype=np.float64)
        self.p1 = np.asarray(p1, dtype=np.float64)
        self.d_in = float(d_in)
        self.d_out = float(d_out)
        self.ri = 0.5 * self.d_in
        self.ro = 0.5 * self.d_out
        if not self.ro > self.ri > 0.0:
            raise ValueError("Tube: need 0 < d_in < d_out")
        self.n = int(n)
        v = self.p1 - self.p0
        self.L = float(np.linalg.norm(v))
        if not self.L > 0.0:
            raise ValueError("Tube: zero length")
        self.u = v / self.L
        self.e1, self.e2 = _orth_basis(self.u)

    def bounds(self):
        return (np.minimum(self.p0, self.p1) - self.ro,
                np.maximum(self.p0, self.p1) + self.ro)

    def _ring(self, c, r):
        a = 2.0 * np.pi * np.arange(self.n) / self.n
        return c[None, :] + r * (np.cos(a)[:, None] * self.e1[None, :]
                                 + np.sin(a)[:, None] * self.e2[None, :])

    def inside(self, X, Y, Z):
        ax = X - self.p0[0]
        ay = Y - self.p0[1]
        az = Z - self.p0[2]
        t = ax * self.u[0] + ay * self.u[1] + az * self.u[2]
        px = ax - t * self.u[0]
        py = ay - t * self.u[1]
        pz = az - t * self.u[2]
        rr = px * px + py * py + pz * pz
        return ((t >= 0.0) & (t <= self.L) & (rr <= self.ro * self.ro)
                & (rr >= self.ri * self.ri))

    def build(self, mb):
        o0 = [mb.vid(p) for p in self._ring(self.p0, self.ro)]
        o1 = [mb.vid(p) for p in self._ring(self.p1, self.ro)]
        i0 = [mb.vid(p) for p in self._ring(self.p0, self.ri)]
        i1 = [mb.vid(p) for p in self._ring(self.p1, self.ri)]
        n = self.n
        for k in range(n):
            j = (k + 1) % n
            mb.quad(o0[k], o0[j], o1[j], o1[k])      # outer, normal outwards
            mb.quad(i0[k], i1[k], i1[j], i0[j])      # inner, normal inwards
            mb.quad(i0[k], i0[j], o0[j], o0[k])      # end face at p0, normal -u
            mb.quad(i1[k], o1[k], o1[j], i1[j])      # end face at p1, normal +u

    def volume(self):
        return (math.pi / 4.0) * (self.d_out ** 2 - self.d_in ** 2) * self.L


class Box(_Prim):
    kind = "box"

    def __init__(self, lo, hi):
        self.lo = np.minimum(np.asarray(lo, dtype=np.float64), np.asarray(hi, dtype=np.float64))
        self.hi = np.maximum(np.asarray(lo, dtype=np.float64), np.asarray(hi, dtype=np.float64))
        if not np.all(self.hi > self.lo):
            raise ValueError("Box: empty")

    def bounds(self):
        return self.lo, self.hi

    def inside(self, X, Y, Z):
        return ((X >= self.lo[0]) & (X <= self.hi[0])
                & (Y >= self.lo[1]) & (Y <= self.hi[1])
                & (Z >= self.lo[2]) & (Z <= self.hi[2]))

    def build(self, mb):
        self._build_into(mb, flip=False)

    def _build_into(self, mb, flip):
        lo, hi = self.lo, self.hi
        p = {}
        for ix in (0, 1):
            for iy in (0, 1):
                for iz in (0, 1):
                    p[(ix, iy, iz)] = mb.vid((hi[0] if ix else lo[0],
                                              hi[1] if iy else lo[1],
                                              hi[2] if iz else lo[2]))
        quads = [
            ((1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)),   # +x
            ((0, 1, 0), (0, 0, 0), (0, 0, 1), (0, 1, 1)),   # -x
            ((1, 1, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)),   # +y
            ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)),   # -y
            ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)),   # +z
            ((0, 1, 0), (1, 1, 0), (1, 0, 0), (0, 0, 0)),   # -z
        ]
        for q in quads:
            ids = [p[k] for k in q]
            if flip:
                ids = ids[::-1]
            mb.quad(*ids)

    def volume(self):
        d = self.hi - self.lo
        return float(d[0] * d[1] * d[2])


class BoxShell(_Prim):
    """Closed box wall: outer box minus the inner box inset by ``wall``."""

    kind = "box_shell"

    def __init__(self, lo, hi, wall):
        self.outer = Box(lo, hi)
        w = float(wall)
        self.wall = w
        inner_lo = self.outer.lo + w
        inner_hi = self.outer.hi - w
        self.has_cavity = bool(np.all(inner_hi > inner_lo))
        self.inner = Box(inner_lo, inner_hi) if self.has_cavity else None

    def bounds(self):
        return self.outer.bounds()

    def inside(self, X, Y, Z):
        m = self.outer.inside(X, Y, Z)
        if self.inner is not None:
            m = m & ~self.inner.inside(X, Y, Z)
        return m

    def build(self, mb):
        self.outer._build_into(mb, flip=False)
        if self.inner is not None:
            self.inner._build_into(mb, flip=True)

    def volume(self):
        v = self.outer.volume()
        if self.inner is not None:
            v -= self.inner.volume()
        return v


class PlateHole(_Prim):
    """Rectangular plate normal to a coordinate axis with a round through-hole."""

    kind = "plate_hole"

    def __init__(self, axis, centre, half_u, half_v, hole_u, hole_v, thickness, hole_d,
                 n=64):
        self.axis = int(axis)
        self.centre = np.asarray(centre, dtype=np.float64)
        self.hu = float(half_u)
        self.hv = float(half_v)
        self.hole_u = float(hole_u)
        self.hole_v = float(hole_v)
        self.t = float(thickness)
        self.r = 0.5 * float(hole_d)
        self.n = int(n)
        if abs(self.hole_u) + self.r >= self.hu or abs(self.hole_v) + self.r >= self.hv:
            raise ValueError("PlateHole: hole does not fit inside the plate")
        self._other = [a for a in (0, 1, 2) if a != self.axis]

    def bounds(self):
        lo = self.centre.copy()
        hi = self.centre.copy()
        lo[self.axis] -= 0.5 * self.t
        hi[self.axis] += 0.5 * self.t
        lo[self._other[0]] -= self.hu
        hi[self._other[0]] += self.hu
        lo[self._other[1]] -= self.hv
        hi[self._other[1]] += self.hv
        return lo, hi

    def _local(self, X, Y, Z):
        P0 = (X, Y, Z)
        w = P0[self.axis] - self.centre[self.axis]
        u = P0[self._other[0]] - self.centre[self._other[0]]
        v = P0[self._other[1]] - self.centre[self._other[1]]
        return u, v, w

    def _world(self, u, v, w):
        p = np.zeros(3)
        p[self.axis] = self.centre[self.axis] + w
        p[self._other[0]] = self.centre[self._other[0]] + u
        p[self._other[1]] = self.centre[self._other[1]] + v
        return p

    def inside(self, X, Y, Z):
        u, v, w = self._local(X, Y, Z)
        du = u - self.hole_u
        dv = v - self.hole_v
        return ((np.abs(w) <= 0.5 * self.t)
                & (np.abs(du) <= self.hu) & (np.abs(dv) <= self.hv)
                & (du * du + dv * dv >= self.r * self.r))

    def _loop(self):
        """Circle (holes) and matching star-shaped rectangle boundary points."""
        n = self.n
        # phase offset so no ray hits a rectangle corner exactly
        ang = 2.0 * np.pi * (np.arange(n) + 0.37) / n
        dx_ = np.cos(ang)
        dy_ = np.sin(ang)
        circ = np.stack([self.hole_u + self.r * dx_, self.hole_v + self.r * dy_], axis=1)
        tu = np.where(dx_ > 0, (self.hu - self.hole_u) / np.where(dx_ > 0, dx_, 1.0),
                      (-self.hu - self.hole_u) / np.where(dx_ > 0, 1.0, dx_))
        tv = np.where(dy_ > 0, (self.hv - self.hole_v) / np.where(dy_ > 0, dy_, 1.0),
                      (-self.hv - self.hole_v) / np.where(dy_ > 0, 1.0, dy_))
        t = np.minimum(tu, tv)
        rect = np.stack([self.hole_u + t * dx_, self.hole_v + t * dy_], axis=1)
        return circ, rect

    def build(self, mb):
        h = 0.5 * self.t
        circ, rect = self._loop()
        n = self.n
        cf = [mb.vid(self._world(c[0], c[1], h)) for c in circ]
        cb = [mb.vid(self._world(c[0], c[1], -h)) for c in circ]
        rf = [mb.vid(self._world(c[0], c[1], h)) for c in rect]
        rb = [mb.vid(self._world(c[0], c[1], -h)) for c in rect]
        # local triple (u, v, w): +w is the plate normal; flip the winding when
        # (u, v, w) is left-handed (axis = 1) so the normals stay outward.
        sgn = 1.0 if float(np.dot(np.cross(self._e_u(), self._e_v()), self._e_w())) > 0 else -1.0
        for i in range(n):
            j = (i + 1) % n
            quads = [
                (cf[i], rf[i], rf[j], cf[j]),        # front face (+w), normal +w
                (cb[i], cb[j], rb[j], rb[i]),        # back face (-w), normal -w
                (rf[i], rb[i], rb[j], rf[j]),        # outer rim, normal outwards
                (cf[i], cf[j], cb[j], cb[i]),        # hole wall, normal towards hole axis
            ]
            for q in quads:
                mb.quad(*(q if sgn > 0 else q[::-1]))

    def _e_u(self):
        e = np.zeros(3)
        e[self._other[0]] = 1.0
        return e

    def _e_v(self):
        e = np.zeros(3)
        e[self._other[1]] = 1.0
        return e

    def _e_w(self):
        e = np.zeros(3)
        e[self.axis] = 1.0
        return e

    def volume(self):
        return (4.0 * self.hu * self.hv - math.pi * self.r ** 2) * self.t


class Elbow(_Prim):
    """Torus-segment elbow (bent cylinder) of circular section.

    ``u`` is the incoming direction at ``start``, ``w`` the unit direction from
    ``start`` toward the bend centre (perpendicular to ``u``).  The centreline is
    ``C(phi) = C0 + R (cos(phi) * (-w) + sin(phi) * u)``, ``C0 = start + R w``,
    ``phi`` in ``[0, theta]``.  The outgoing tangent at ``phi = theta`` is
    ``sin(theta) w + cos(theta) u``; a straight pipe of the same bore continues
    with the incoming direction rotated by ``theta`` toward ``w``.
    """

    kind = "elbow"

    def __init__(self, start, u, w, R, theta_deg, d, n=64, n_arc=16,
                 cap0=True, cap1=True):
        self.start = np.asarray(start, dtype=np.float64)
        self.u = _unit(u)
        wv = np.asarray(w, dtype=np.float64)
        wv = wv - float(wv @ self.u) * self.u
        self.w = _unit(wv)
        self.R = float(R)
        self.theta = math.radians(float(theta_deg))
        self.d = float(d)
        self.r = 0.5 * self.d
        self.n = int(n)
        self.n_arc = int(n_arc)
        self.cap0 = bool(cap0)
        self.cap1 = bool(cap1)
        if not self.R > self.r:
            raise ValueError("Elbow: bend radius must exceed the tube radius")
        if not 0.0 < self.theta <= math.pi:
            raise ValueError("Elbow: theta must be in (0, 180] deg")
        self.C0 = self.start + self.R * self.w
        self.nrm = np.cross(self.u, self.w)  # out-of-plane unit
        self.L_arc = self.R * self.theta

    def _frame(self, phi):
        c = self.C0 + self.R * (math.cos(phi) * (-self.w) + math.sin(phi) * self.u)
        t = math.sin(phi) * self.w + math.cos(phi) * self.u
        nr = math.cos(phi) * (-self.w) + math.sin(phi) * self.u   # radial, away from C0
        b = np.cross(t, nr)
        return c, t, nr, b

    def _centreline(self):
        phis = np.linspace(0.0, self.theta, self.n_arc + 1)
        return phis

    def _ring(self, phi):
        c, t, nr, b = self._frame(float(phi))
        a = 2.0 * np.pi * np.arange(self.n) / self.n
        return c[None, :] + self.r * (np.cos(a)[:, None] * nr[None, :]
                                      + np.sin(a)[:, None] * b[None, :])

    def bounds(self):
        pts = np.concatenate([self._ring(p) for p in self._centreline()], axis=0)
        return pts.min(axis=0), pts.max(axis=0)

    def inside(self, X, Y, Z):
        qx = X - self.C0[0]
        qy = Y - self.C0[1]
        qz = Z - self.C0[2]
        a = qx * self.u[0] + qy * self.u[1] + qz * self.u[2]
        b = qx * self.w[0] + qy * self.w[1] + qz * self.w[2]
        c = qx * self.nrm[0] + qy * self.nrm[1] + qz * self.nrm[2]
        s = -b
        phi = np.arctan2(a, s)
        phi = np.where(phi < -math.pi + self.theta * 0.5, phi + 2.0 * math.pi, phi)
        phi = np.clip(phi, 0.0, self.theta)
        ds = s - self.R * np.cos(phi)
        da = a - self.R * np.sin(phi)
        return ds * ds + da * da + c * c <= self.r * self.r

    def build(self, mb):
        phis = self._centreline()
        rings = [[mb.vid(p) for p in self._ring(p)] for p in phis]
        n = self.n
        for k in range(self.n_arc):
            ra, rb = rings[k], rings[k + 1]
            for i in range(n):
                j = (i + 1) % n
                mb.quad(ra[i], ra[j], rb[j], rb[i])
        if self.cap0:
            c0 = self._frame(0.0)[0]
            cid = mb.vid(c0)
            r0 = rings[0]
            for i in range(n):
                mb.tri(cid, r0[(i + 1) % n], r0[i])
        if self.cap1:
            c1 = self._frame(self.theta)[0]
            cid = mb.vid(c1)
            r1 = rings[-1]
            for i in range(n):
                mb.tri(cid, r1[i], r1[(i + 1) % n])

    def volume(self):
        # Pappus: the cross-section area times the arc length of the centroid path.
        return math.pi * self.r * self.r * self.L_arc


# --------------------------------------------------------------------------- #
# solids and scenes
# --------------------------------------------------------------------------- #
@dataclass
class Solid:
    """One closed body: a union of analytic primitives sharing the same role."""

    tag: str
    section: str
    role: str                 # "fluid" | "material"
    prims: tuple
    analytic_volume_mm3: float
    axis: str = "x"
    export: bool = True
    gross_volume_mm3: float | None = None
    meta: dict = field(default_factory=dict)
    _mesh: tuple | None = field(default=None, repr=False, compare=False)

    # -- geometry ---------------------------------------------------------
    def mesh(self):
        if self._mesh is None:
            mb = _MB()
            for p in self.prims:
                p.build(mb)
            self._mesh = mb.arrays()
        return self._mesh

    @property
    def verts(self):
        return self.mesh()[0]

    @property
    def faces(self):
        return self.mesh()[1]

    @property
    def n_triangles(self):
        return int(len(self.faces))

    def bounds(self):
        """Exact axis-aligned bounds of the triangulated body (mesh vertices)."""
        V = self.verts
        if len(V) == 0:
            los, his = [], []
            for p in self.prims:
                lo, hi = p.bounds()
                los.append(lo)
                his.append(hi)
            return np.min(np.stack(los), axis=0), np.max(np.stack(his), axis=0)
        return V.min(axis=0), V.max(axis=0)

    def inside(self, X, Y, Z):
        m = self.prims[0].inside(X, Y, Z)
        for p in self.prims[1:]:
            m = m | p.inside(X, Y, Z)
        return m

    # -- measures ---------------------------------------------------------
    def volume_mm3(self):
        V, F = self.mesh()
        a = V[F[:, 0]]
        b = V[F[:, 1]]
        c = V[F[:, 2]]
        return float(np.sum(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6.0)

    def area_mm2(self):
        V, F = self.mesh()
        a = V[F[:, 0]]
        b = V[F[:, 1]]
        c = V[F[:, 2]]
        return float(0.5 * np.sum(np.linalg.norm(np.cross(b - a, c - a), axis=1)))

    def topology(self):
        V, F = self.mesh()
        nv = len(V)
        if len(F) == 0:
            return {"n_tri": 0, "n_edge": 0, "n_bad_edges": 0, "oriented": False,
                    "euler": 0, "watertight": False}
        e = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]], axis=0)
        und = np.sort(e, axis=1)
        key = und[:, 0] * nv + und[:, 1]
        uq, cnt = np.unique(key, return_counts=True)
        n_bad = int(np.sum(cnt != 2))
        dkey = e[:, 0] * nv + e[:, 1]
        duq, dcnt = np.unique(dkey, return_counts=True)
        oriented = bool(np.all(dcnt == 1))
        euler = int(nv - len(uq) + len(F))
        return {"n_tri": int(len(F)), "n_edge": int(len(uq)), "n_bad_edges": n_bad,
                "oriented": oriented, "euler": euler,
                "watertight": bool(n_bad == 0 and oriented)}

    def is_watertight(self):
        return self.topology()["watertight"]


@dataclass
class Scene:
    name: str
    preset_name: str
    part: str
    solids: list
    dx_default_mm: float = 4.0

    def bounds(self, solids=None):
        sol = list(self.solids if solids is None else solids)
        if not sol:
            raise ValueError("empty scene")
        los, his = [], []
        for s in sol:
            lo, hi = s.bounds()
            los.append(lo)
            his.append(hi)
        return np.min(np.stack(los), axis=0), np.max(np.stack(his), axis=0)

    def select(self, roles=None, exported_only=True):
        out = []
        for s in self.solids:
            if roles is not None and s.role not in roles:
                continue
            if exported_only and not s.export:
                continue
            out.append(s)
        return out

    def by_tag(self, tag):
        for s in self.solids:
            if s.tag == tag:
                return s
        raise KeyError(tag)


# --------------------------------------------------------------------------- #
# preset -> scene
# --------------------------------------------------------------------------- #
def _load_preset(preset):
    if isinstance(preset, (str, Path)):
        return json.loads(Path(preset).read_text())
    if isinstance(preset, dict):
        return preset
    raise TypeError("preset must be a dict or a path to a preset JSON")


def _bank_y(ex, lay):
    """Bank centreline offset: half the h-pipe centre-to-centre length when the
    h-pipe is present (so the cross tube lands exactly on both centrelines)."""
    hp = ex.get("hpipe", {}) or {}
    if hp.get("enabled", True) and float(hp.get("L", 0.0) or 0.0) > 0.0:
        return 0.5 * float(hp["L"])
    return float(lay["bank_y_mm"])


def _stations(ex, lay):
    """Longitudinal stations (x, mm) of the per-bank chain, walked back from the can."""
    mu = ex.get("muffler", {}) or {}
    can_l = float(mu.get("L", 0.0) or 0.0)
    st = {"can_front": lay["can_center_x_mm"] - 0.5 * can_l,
          "can_rear": lay["can_center_x_mm"] + 0.5 * can_l}
    x = st["can_front"]
    mr = ex.get("mid_rear", {}) or {}
    x -= float(mr.get("L", 0.0) or 0.0)
    st["mid_rear"] = x
    rs = ex.get("resonator", {}) or {}
    if rs.get("enabled", True):
        x -= float(rs.get("L", 0.0) or 0.0)
    st["resonator"] = x
    mf = ex.get("mid_front", {}) or {}
    x -= float(mf.get("L", 0.0) or 0.0)
    st["mid_front"] = x
    st["hpipe"] = x
    s1 = ex.get("section1", {}) or {}
    x -= float(s1.get("L", 0.0) or 0.0)
    st["section1"] = x
    cat = ex.get("cat", {}) or {}
    if cat.get("enabled", True):
        x -= float(cat.get("L", 0.0) or 0.0)
    st["cat"] = x
    hd = ex.get("header", {}) or {}
    x -= float(hd.get("collector_L", 0.0) or 0.0)
    st["collector"] = x
    st["merge"] = x
    return st


def _primary_lengths(hd):
    raw = hd.get("primary_L", [])
    if isinstance(raw, (int, float)):
        return [float(raw)] * 3
    out = [float(v) for v in raw]
    if not out:
        raise ValueError("header.primary_L is empty")
    if len(out) != 3:
        raise ValueError("header.primary_L must have 3 entries (one per cylinder)")
    return out


def _merge_entry_d(hd, lay, ex=None):
    """Collector entry diameter: tight (tangent) packing of the 3 equal bores.

    Three circles of diameter d tangent to each other and to the enclosing
    circle: centres at radius d/sqrt(3), enclosing diameter d (1 + 2/sqrt(3)).
    Nothing is capped: the two banks' cones are 77 mm apart (h-pipe c/c) and
    their entry circles (79.7 mm) therefore interfere by 1.4 mm per side over
    the first ~14 mm of the cone - physically a siamesed pair, noted in the
    notes doc as an [estimate] layout consequence.
    """
    return _MERGE_PACKING * float(hd["primary_d"])


def _cyl(tag, section, p0, p1, d, n, role="fluid", axis="x", export=True,
         meta=None, cap0=True, cap1=True):
    prim = Cylinder(p0, p1, d, n=n, cap0=cap0, cap1=cap1)
    m = {"d_mm": float(d), "L_mm": prim.L, "bore_area_mm2": math.pi * 0.25 * float(d) ** 2}
    if meta:
        m.update(meta)
    return Solid(tag=tag, section=section, role=role, prims=(prim,),
                 analytic_volume_mm3=prim.volume(), axis=axis, export=export, meta=m)


def _header_solids(ex, lay, n, bank, x_merge):
    """3 primaries of one bank: straight bore + one 90 deg port elbow each."""
    hd = ex.get("header", {}) or {}
    Ls = _primary_lengths(hd)
    d = float(hd["primary_d"])
    yb = _bank_y(ex, lay) * (1.0 if bank == 0 else -1.0)
    zc = lay["axis_z_mm"]
    d_entry = _merge_entry_d(hd, lay, ex)
    rc = d / math.sqrt(3.0)          # tangent packing of three equal bores
    theta = float(lay["primary_bend_deg"])
    R = float(lay["primary_bend_r_mm"])
    arc = R * math.radians(theta)
    out = []
    for i in range(3):
        L = Ls[i]
        ang = math.radians(90.0 + 120.0 * i)
        yi = yb + rc * math.cos(ang)
        zi = zc + rc * math.sin(ang)
        use_elbow = L > arc * 1.05
        s = L - arc if use_elbow else L
        p_a = np.array([x_merge - s, yi, zi])
        p_b = np.array([x_merge, yi, zi])
        prims = []
        if use_elbow:
            # port above, pipe bends through theta from -z to +x
            p_port = np.array([x_merge - s - R * math.sin(math.radians(theta)),
                               yi, zi + R * (1.0 - math.cos(math.radians(theta)))])
            u_in = np.array([0.0, 0.0, -1.0])
            el = Elbow(p_port, u_in, np.array([1.0, 0.0, 0.0]), R, theta, d,
                       n=n, n_arc=16, cap0=True, cap1=False)
            prims.append(el)
            cyl = Cylinder(p_a, p_b, d, n=n, cap0=False, cap1=True)
            prims.append(cyl)
        else:
            cyl = Cylinder(p_a, p_b, d, n=n, cap0=True, cap1=True)
            prims.append(cyl)
        prims = tuple(prims)
        vol = sum(p.volume() for p in prims)
        out.append(Solid(
            tag=f"header.primary.{i}", section="header.primary", role="fluid",
            prims=prims, analytic_volume_mm3=vol, axis="x",
            meta={"d_mm": d, "L_mm": L, "bore_area_mm2": math.pi * 0.25 * d * d,
                  "bank": bank, "port_x_mm": float(p_a[0] - (R if use_elbow else 0.0)),
                  "bend_deg": theta if use_elbow else 0.0,
                  "bend_r_mm": R if use_elbow else None,
                  "offset_y_mm": yi, "offset_z_mm": zi}))
    return out


def _collector_solid(ex, lay, n, bank, x_col):
    hd = ex.get("header", {}) or {}
    d0 = _merge_entry_d(hd, lay, ex)
    d1 = float(hd["collector_d"])
    L = float(hd["collector_L"])
    yb = _bank_y(ex, lay) * (1.0 if bank == 0 else -1.0)
    p0 = np.array([x_col, yb, lay["axis_z_mm"]])
    p1 = np.array([x_col + L, yb, lay["axis_z_mm"]])
    fr = Frustum(p0, p1, d0, d1, n=n)
    return Solid(tag="header.collector", section="header.collector", role="fluid",
                 prims=(fr,), analytic_volume_mm3=fr.volume(), axis="x",
                 meta={"d_entry_mm": d0, "d_exit_mm": d1, "L_mm": L, "bank": bank,
                       "note": "3-into-1 merge cone; entry = tight tangent packing "
                               "D = d_primary (1 + 2/sqrt3)"})


def _muffler_solids(ex, lay, n):
    """Can (box shell, long axis = x, flow direction) + cavity + internals."""
    mu = ex.get("muffler", {}) or {}
    if not (mu.get("enabled", True) and float(mu.get("L", 0.0) or 0.0) > 0.0):
        return []
    L = float(mu["L"])
    W = float(mu["width"])
    H = float(mu["height"])
    wall = float(mu.get("wall", 1.0) or 0.0)
    xc = lay["can_center_x_mm"]
    zc = lay["axis_z_mm"]
    x_front, x_rear = xc - 0.5 * L, xc + 0.5 * L
    outer_lo = np.array([x_front, -0.5 * W, zc - 0.5 * H])
    outer_hi = np.array([x_rear, 0.5 * W, zc + 0.5 * H])
    inner_lo = outer_lo + wall
    inner_hi = outer_hi - wall

    out = []
    shell = BoxShell(outer_lo, outer_hi, wall)
    out.append(Solid(
        tag="muffler.shell", section="muffler.shell", role="material", prims=(shell,),
        analytic_volume_mm3=shell.volume(), axis="x", export=True,
        gross_volume_mm3=L * W * H,
        meta={"L_mm": L, "width_mm": W, "height_mm": H, "wall_mm": wall,
              "gross_volume_L": L * W * H / 1e6,
              "note": "closed 1 mm box shell incl. both end caps; L along x (flow), "
                      "width along y, height along z"}))
    cav = Box(inner_lo, inner_hi)
    out.append(Solid(
        tag="muffler.cavity", section="muffler", role="fluid", prims=(cav,),
        analytic_volume_mm3=cav.volume(), axis="x", export=False,
        gross_volume_mm3=L * W * H,
        meta={"L_mm": L - 2 * wall, "width_mm": W - 2 * wall, "height_mm": H - 2 * wall,
              "bore_area_mm2": (W - 2 * wall) * (H - 2 * wall),
              "gross_volume_L": L * W * H / 1e6, "fluid_volume_L": cav.volume() / 1e6}))

    # -- internal path along x from the topology elements ------------------------
    topo = mu.get("topology") or {}
    els = list(topo.get("elements", []) or [])
    u = x_front + wall
    u_end = x_rear - wall
    k_baf = 0
    k_duct = 0
    path = []

    def _dia(el):
        if not isinstance(el, dict):
            return None
        for key in ("d", "neck_d"):
            v = el.get(key)
            if v:
                return float(v)
        return None

    if els:
        for idx, el in enumerate(els):
            typ = el.get("type")
            L_el = float(el.get("L", 0.0) or 0.0)
            next_el = els[idx + 1] if idx + 1 < len(els) else None
            if typ == "duct":
                d_el = float(el["d"])
                c = Cylinder(np.array([u, 0.0, zc]), np.array([u + L_el, 0.0, zc]),
                             d_el, n=n)
                out.append(Solid(tag=f"muffler.duct.{k_duct}", section="muffler.internal",
                                 role="fluid", prims=(c,), analytic_volume_mm3=c.volume(),
                                 axis="x", export=False,
                                 meta={"d_mm": d_el, "L_mm": L_el, "x0_mm": u,
                                       "element": el.get("a"), "kind": "duct"}))
                u += L_el
                k_duct += 1
                path.append({"type": typ, "L_mm": L_el, "d_mm": d_el, "x0_mm": u - L_el})
            elif typ == "perforated":
                d_el = float(el["d"])
                w_mm = float(el.get("wall_mm", 1.0) or 0.0)
                pa = np.array([u, 0.0, zc])
                pb = np.array([u + L_el, 0.0, zc])
                c = Cylinder(pa, pb, d_el, n=n)
                out.append(Solid(tag="muffler.core", section="muffler.internal",
                                 role="fluid", prims=(c,), analytic_volume_mm3=c.volume(),
                                 axis="x", export=False,
                                 meta={"d_mm": d_el, "L_mm": L_el, "x0_mm": u,
                                       "kind": "perforated core bore",
                                       "porosity": el.get("porosity"),
                                       "hole_d_mm": el.get("hole_d")}))
                if w_mm > 0.0:
                    sl = Tube(pa, pb, d_el, d_el + 2.0 * w_mm, n=n)
                    out.append(Solid(tag="muffler.sleeve", section="muffler.internal",
                                     role="material", prims=(sl,),
                                     analytic_volume_mm3=sl.volume(), axis="x",
                                     export=True,
                                     meta={"d_in_mm": d_el, "d_out_mm": d_el + 2 * w_mm,
                                           "wall_mm": w_mm, "L_mm": L_el, "x0_mm": u,
                                           "note": "perforated sleeve as a concentric "
                                                   "annulus (holes unresolved)"}))
                u += L_el
                path.append({"type": typ, "L_mm": L_el, "d_mm": d_el, "x0_mm": u - L_el})
            elif typ == "chamber":
                u += L_el
                path.append({"type": typ, "L_mm": L_el, "x0_mm": u - L_el})
            elif typ == "helmholtz":
                path.append({"type": typ, "neck_L_mm": el.get("neck_L"),
                             "neck_d_mm": el.get("neck_d"),
                             "volume_L": el.get("volume_L")})
            else:
                raise ValueError(f"muffler topology: unsupported element {typ!r}")
            # baffle at every internal element boundary; the round hole is the
            # passage bore that crosses it (min of the two adjacent diameters)
            if next_el is not None and typ != "helmholtz" and u < u_end - 0.5 * wall \
                    and next_el.get("type") != "helmholtz":
                da, db = _dia(el), _dia(next_el)
                d_hole = da if db is None else (db if da is None else min(da, db))
                out += _baffle(xc, u, zc, W, H, wall, d_hole or 0.0, n, k_baf)
                k_baf += 1
    else:
        # no topology (stages-only presets): two stubs + one straight core
        stub = min(float(lay["stub_default_mm"]), 0.25 * L)
        d_in = float(mu.get("inlet_d", 57.0))
        d_out = float(mu.get("outlet_d", 60.0))
        x_in, x_out = x_front + wall, x_rear - wall
        for k, (d_el, L_el, x0) in enumerate([(d_in, stub, x_in), (d_in, 0.0, x_in + stub),
                                             (d_out, stub, x_out - stub)]):
            if k == 1:
                L_el = (x_out - stub) - (x_in + stub)
            c = Cylinder(np.array([x0, 0.0, zc]), np.array([x0 + L_el, 0.0, zc]), d_el, n=n)
            out.append(Solid(tag=f"muffler.duct.{k}", section="muffler.internal",
                             role="fluid", prims=(c,), analytic_volume_mm3=c.volume(),
                             axis="x", export=False,
                             meta={"d_mm": d_el, "L_mm": L_el, "x0_mm": x0,
                                   "kind": "stage-fallback bore"}))
        path = [{"type": "stages"}] + [{"type": t.get("type", "chamber"),
                                        "frac": t.get("frac")}
                                       for t in (mu.get("stages") or [])]
        u = x_out

    out[1].meta["end_pocket_mm"] = max(u_end - u, 0.0)
    out[1].meta["path"] = path
    out[1].meta["n_baffles"] = k_baf
    return out


def _baffle(xc, u, zc, W, H, wall, d_hole, n, k):
    """1 mm baffle plate across the can bore at station x = u (normal = x)."""
    if d_hole and d_hole > 0.0:
        prim = PlateHole(0, (u, 0.0, zc), 0.5 * W - wall, 0.5 * H - wall,
                         0.0, 0.0, wall, d_hole, n=n)
    else:
        prim = Box((u - 0.5 * wall, -0.5 * W + wall, zc - 0.5 * H + wall),
                   (u + 0.5 * wall, 0.5 * W - wall, zc + 0.5 * H - wall))
    sol = Solid(tag=f"muffler.baffle.{k}", section="muffler.baffle", role="material",
                prims=(prim,), analytic_volume_mm3=prim.volume(), axis="x",
                export=True,
                meta={"u_mm": float(u), "hole_d_mm": float(d_hole or 0.0),
                      "wall_mm": wall, "kind": "baffle plate"})
    return [sol]


def _resonator_shell_d(rs):
    topo = rs.get("topology") or {}
    for el in (topo.get("elements") or []):
        if el.get("type") == "perforated" and isinstance(el.get("cavity"), dict):
            cav = el["cavity"]
            a = float(cav.get("width", 0.0)) * float(cav.get("height", 0.0))
            if a > 0.0:
                # shared can: both banks see the same cavity (2 x per-bank area)
                return math.sqrt(4.0 * 2.0 * a / math.pi), "2 x perforated cavity area", a
    return None, None, None


def _resonator_solids(ex, lay, n, x0):
    """Shared centre silencer: can (fluid), shell (material), core (fluid)."""
    rs = ex.get("resonator", {}) or {}
    if not (rs.get("enabled", True) and float(rs.get("L", 0.0) or 0.0) > 0.0):
        return []
    L = float(rs["L"])
    d_core = float(rs["body_d"])
    zc = lay["axis_z_mm"]
    out = []
    d_shell, src, a_cav = _resonator_shell_d(rs)
    if d_shell is None:
        # no topology: the 1-D model treats it as a plain perforated-core pipe
        p0 = np.array([x0, 0.0, zc])
        p1 = np.array([x0 + L, 0.0, zc])
        out.append(_cyl("resonator.can", "resonator", p0, p1, d_core, n, axis="x",
                        meta={"d_mm": d_core, "L_mm": L,
                              "note": "no topology: plain core bore"}))
        return out
    wall = float(lay["res_shell_wall_mm"])
    topo = rs.get("topology") or {}
    for el in (topo.get("elements") or []):
        if el.get("type") == "perforated":
            wall = float(el.get("wall_mm", wall) or wall)
            break
    p0 = np.array([x0, 0.0, zc])
    p1 = np.array([x0 + L, 0.0, zc])
    can = Cylinder(p0, p1, d_shell, n=n)
    out.append(Solid(tag="resonator.can", section="resonator", role="fluid",
                     prims=(can,), analytic_volume_mm3=can.volume(), axis="x",
                     export=False,
                     meta={"d_mm": d_shell, "L_mm": L, "bore_area_mm2":
                           math.pi * 0.25 * d_shell ** 2,
                           "gross_volume_L": can.volume() / 1e6,
                           "shell_d_source": src, "cavity_area_mm2": a_cav}))
    sh = Tube(p0, p1, d_shell - 2.0 * wall, d_shell, n=n)
    out.append(Solid(tag="resonator.shell", section="resonator.shell", role="material",
                     prims=(sh,), analytic_volume_mm3=sh.volume(), axis="x",
                     export=True,
                     meta={"d_out_mm": d_shell, "wall_mm": wall, "L_mm": L,
                           "note": "open-ended 1 mm tube"}))
    core = Cylinder(p0, p1, d_core, n=n)
    out.append(Solid(tag="resonator.core", section="resonator.core", role="fluid",
                     prims=(core,), analytic_volume_mm3=core.volume(), axis="x",
                     export=False,
                     meta={"d_mm": d_core, "L_mm": L, "annular_gap_mm":
                           0.5 * (d_shell - 2.0 * wall - d_core)}))
    return out


def build_scene(preset, part="system", n_sides=64, layout=None):
    """Build a 3-D scene from a preset.

    ``part`` is one of ``"header"`` (one bank's three primaries), ``"collector"``
    (that bank's merge cone), ``"muffler"`` (the can with its internals) or
    ``"system"`` (both banks, everything, in vehicle coordinates).  Standalone
    parts keep their absolute vehicle-frame coordinates so they overlay the
    system STL.
    """
    pd = _load_preset(preset)
    ex = pd.get("exhaust", {}) or {}
    lay = dict(LAYOUT)
    if layout:
        lay.update(layout)
    n = int(n_sides)
    if part not in ("header", "collector", "muffler", "system"):
        raise ValueError(f"part must be header|collector|muffler|system, got {part!r}")
    st = _stations(ex, lay)
    banks = (0, 1) if part == "system" else (0,)
    solids = []

    if part in ("header", "system"):
        for b in banks:
            solids += _header_solids(ex, lay, n, b, st["merge"])
    if part in ("collector", "system"):
        for b in banks:
            solids.append(_collector_solid(ex, lay, n, b, st["collector"]))
    if part == "muffler":
        solids += _muffler_solids(ex, lay, n)

    if part == "system":
        zc = lay["axis_z_mm"]
        cat = ex.get("cat", {}) or {}
        s1 = ex.get("section1", {}) or {}
        mf = ex.get("mid_front", {}) or {}
        mr = ex.get("mid_rear", {}) or {}
        hp = ex.get("hpipe", {}) or {}
        tp = ex.get("tailpipe", {}) or {}

        for b in banks:
            yb = _bank_y(ex, lay) * (1.0 if b == 0 else -1.0)
            # bank B is staggered forward so the two 120 mm cats clear at 80 mm c/c
            stagger = float(lay["cat_stagger_mm"]) if b == 1 else 0.0
            if cat.get("enabled", True) and float(cat.get("L", 0.0) or 0.0) > 0.0:
                p0 = np.array([st["cat"] - stagger, yb, zc])
                p1 = p0 + np.array([float(cat["L"]), 0.0, 0.0])
                solids.append(_cyl(f"cat.{b}", "cat", p0, p1, float(cat["body_d"]), n,
                                   meta={"bank": b}))
            if float(s1.get("L", 0.0) or 0.0) > 0.0:
                p0 = np.array([st["section1"] - stagger, yb, zc])
                p1 = p0 + np.array([float(s1["L"]) + stagger, 0.0, 0.0])
                solids.append(_cyl(f"section1.{b}", "section1", p0, p1,
                                   float(s1["d"]), n,
                                   meta={"bank": b, "L_preset_mm": float(s1["L"]),
                                         "stagger_mm": stagger,
                                         "note": "bank B +stagger so the chain closes "
                                                 "at the common h-pipe station"}))
            if float(mf.get("L", 0.0) or 0.0) > 0.0:
                p0 = np.array([st["mid_front"], yb, zc])
                p1 = p0 + np.array([float(mf["L"]), 0.0, 0.0])
                solids.append(_cyl(f"mid_front.{b}", "mid_front", p0, p1,
                                   float(mf["d"]), n, meta={"bank": b}))
            if float(mr.get("L", 0.0) or 0.0) > 0.0:
                p0 = np.array([st["mid_rear"], yb, zc])
                p1 = p0 + np.array([float(mr["L"]), 0.0, 0.0])
                solids.append(_cyl(f"mid_rear.{b}", "mid_rear", p0, p1,
                                   float(mr["d"]), n, meta={"bank": b}))
        if hp.get("enabled", True) and float(hp.get("L", 0.0) or 0.0) > 0.0:
            Lh = float(hp["L"])
            pa = np.array([st["hpipe"], -0.5 * Lh, zc])
            pb = np.array([st["hpipe"], 0.5 * Lh, zc])
            solids.append(_cyl("hpipe", "hpipe", pa, pb, float(hp["d"]), n, axis="y",
                               meta={"L_preset_mm": Lh,
                                     "note": "cross tube, axis = y, spans the bank "
                                             "centre-to-centre spacing"}))

        solids += _resonator_solids(ex, lay, n, st["resonator"])
        solids += _muffler_solids(ex, lay, n)

        # tailpipes: n_per_side per side at y_tip +/- y_pitch/2, z = z_tip
        n_tip = int(tp.get("n_per_side", 2))
        y_tip = float(tp.get("y_tip", 0.68)) * 1000.0
        z_tip = float(tp.get("z_tip", 0.35)) * 1000.0
        pitch = float(tp.get("y_pitch", 0.14)) * 1000.0
        d_tip = float(tp.get("d", 60.0))
        L_tip = float(tp.get("L", 160.0))
        k = 0
        for sgn in (+1.0, -1.0):
            for i in range(n_tip):
                y_i = sgn * y_tip + (i - 0.5 * (n_tip - 1)) * pitch
                p0 = np.array([st["can_rear"], y_i, z_tip])
                p1 = p0 + np.array([L_tip, 0.0, 0.0])
                solids.append(_cyl(f"tailpipe.{k}", "tailpipe", p0, p1, d_tip, n,
                                   meta={"tip_y_mm": y_i, "tip_z_mm": z_tip,
                                         "side": "right" if sgn > 0 else "left"}))
                k += 1

    _dedupe_tags(solids)
    return Scene(name=part, preset_name=str(pd.get("name", "")), part=part,
                 solids=solids)


def _dedupe_tags(solids):
    """Make solid tags unique within a scene: the second bank's copy of
    ``header.primary.0`` becomes ``header.primary.0#1`` (same rule as
    :func:`station_slices`).  Bank 0 keeps the plain tag."""
    seen = {}
    for s in solids:
        n = seen.get(s.tag, 0)
        seen[s.tag] = n + 1
        if n:
            s.tag = f"{s.tag}#{n}"


def build_module_scene(preset, kind="muffler", n_sides=64, layout=None):
    """The spec §2.2 budget modules as standalone scenes.

    ``"muffler"`` = the can (gross 42.0 L) + 1.0 m of 60 mm duct (2.83 L), i.e.
    the spec's 44.8 L case.  ``"manifold"`` = one bank's three primaries + the
    collector + the two 550 mm mid-front pipes, i.e. the spec §2.2 4.12 L case
    (4.26 L here: the spec counts the collector as a 56 mm tube, 0.30 L, while
    a geometric 3-into-1 must enter at 79.7 mm to contain three tangent 37 mm
    bores, 0.44 L).
    """
    pd = _load_preset(preset)
    ex = pd.get("exhaust", {}) or {}
    lay = dict(LAYOUT)
    if layout:
        lay.update(layout)
    n = int(n_sides)
    if kind == "muffler":
        sc = build_scene(pd, part="muffler", n_sides=n, layout=lay)
        sc.part = "muffler_module"
        Ld = float(lay["module_duct_L_mm"])
        dd = float(lay["module_duct_d_mm"])
        x_rear = lay["can_center_x_mm"] + 0.5 * float(ex["muffler"]["L"])
        p0 = np.array([x_rear, 0.0, lay["axis_z_mm"]])
        p1 = p0 + np.array([Ld, 0.0, 0.0])
        sc.solids.append(_cyl("module_duct", "module.duct", p0, p1, dd, n, axis="x",
                              meta={"L_mm": Ld, "d_mm": dd,
                                    "note": "spec §2.2 budget case: 1.0 m of 60 mm duct"}))
        return sc
    if kind == "manifold":
        # exactly the spec §2.2 module: one bank's 3 primaries + collector plus
        # the two 550 mm mid-front pipes (one per bank)
        st = _stations(ex, lay)
        solids = _header_solids(ex, lay, n, 0, st["merge"])
        solids.append(_collector_solid(ex, lay, n, 0, st["collector"]))
        mf = ex.get("mid_front", {}) or {}
        L = float(mf.get("L", 550.0))
        d = float(mf.get("d", 57.0))
        yb = _bank_y(ex, lay)
        for b, sgn in ((0, 1.0), (1, -1.0)):
            p0 = np.array([st["mid_front"], sgn * yb, lay["axis_z_mm"]])
            p1 = p0 + np.array([L, 0.0, 0.0])
            solids.append(_cyl(f"module_pipe.{b}", "module.pipe", p0, p1, d, n,
                               meta={"L_mm": L, "d_mm": d, "bank": b,
                                     "note": "one of the spec's 2x550 mm pipes"}))
        return Scene(name="manifold_module", preset_name=str(pd.get("name", "")),
                     part="manifold_module", solids=solids)
    raise ValueError("kind must be muffler|manifold")


# --------------------------------------------------------------------------- #
# voxelisation
# --------------------------------------------------------------------------- #
def _grid(scene, dx_mm, solids=None):
    dx = float(dx_mm)
    if not dx > 0.0:
        raise ValueError("dx must be > 0")
    lo, hi = scene.bounds(solids)
    lo = np.asarray(lo, dtype=np.float64) - 0.5 * dx
    hi = np.asarray(hi, dtype=np.float64) + 0.5 * dx
    n = np.maximum(np.ceil((hi - lo) / dx).astype(int), 1)
    return lo, n


def _sub_mask(solid, lo, shape, dx):
    slo, shi = solid.bounds()
    i0 = max(int(math.floor((slo[0] - lo[0]) / dx)), 0)
    i1 = min(int(math.ceil((shi[0] - lo[0]) / dx)) + 1, shape[0])
    j0 = max(int(math.floor((slo[1] - lo[1]) / dx)), 0)
    j1 = min(int(math.ceil((shi[1] - lo[1]) / dx)) + 1, shape[1])
    k0 = max(int(math.floor((slo[2] - lo[2]) / dx)), 0)
    k1 = min(int(math.ceil((shi[2] - lo[2]) / dx)) + 1, shape[2])
    if i1 <= i0 or j1 <= j0 or k1 <= k0:
        return None
    xs = lo[0] + (np.arange(i0, i1) + 0.5) * dx
    ys = lo[1] + (np.arange(j0, j1) + 0.5) * dx
    zs = lo[2] + (np.arange(k0, k1) + 0.5) * dx
    m = solid.inside(xs[:, None, None], ys[None, :, None], zs[None, None, :])
    return (i0, i1, j0, j1, k0, k1), np.asarray(m, dtype=bool)


def voxelize(scene, dx_mm, roles=None, include_material_cut=True):
    """Rasterise the fluid domain on a Cartesian grid of cell size ``dx_mm``.

    Cell centres are tested against the analytic primitives.  Cells inside any
    ``fluid`` solid are set, then cells inside any ``material`` solid are cleared
    (baffles, perforated sleeve, can wall, resonator shell).  Returns
    ``(mask, meta)`` with ``mask`` a bool array (i, j, k) over the bounding box.
    """
    dx = float(dx_mm)
    lo, shape = _grid(scene, dx)
    shape = tuple(int(v) for v in shape)
    mask = np.zeros(shape, dtype=bool)
    for s in scene.solids:
        if s.role != "fluid":
            continue
        if roles is not None and s.role not in roles:
            continue
        sub = _sub_mask(s, lo, shape, dx)
        if sub is None:
            continue
        (i0, i1, j0, j1, k0, k1), m = sub
        mask[i0:i1, j0:j1, k0:k1] |= m
    if include_material_cut:
        for s in scene.solids:
            if s.role != "material":
                continue
            sub = _sub_mask(s, lo, shape, dx)
            if sub is None:
                continue
            (i0, i1, j0, j1, k0, k1), m = sub
            mask[i0:i1, j0:j1, k0:k1] &= ~m
    n_fluid = int(np.count_nonzero(mask))
    vol = n_fluid * dx ** 3
    meta = {
        "dx_mm": dx,
        "origin_mm": [float(v) for v in lo],
        "shape": list(shape),
        "n_fluid_cells": n_fluid,
        "n_cells_bbox": int(np.prod(shape)),
        "fluid_volume_mm3": vol,
        "fluid_volume_L": vol / 1e6,
        "budget_factor": BUDGET_WASTE,
        "budget_cells": BUDGET_WASTE * n_fluid,
        "sha256": hashlib.sha256(np.ascontiguousarray(mask).tobytes()).hexdigest(),
    }
    return mask, meta


def station_slices(scene, dx_mm, axis=None):
    """Per-section cross-section area versus axial station (at voxel resolution).

    Every ``fluid`` solid is rasterised on the same grid as :func:`voxelize`; the
    number of fluid cells per axial slice times ``dx^2`` is the cross-section
    area at that station.  Solids are grouped by ``Solid.section`` (areas summed:
    the solids of a group do not overlap in a slice) and the per-solid profiles
    are reported too, so the 3-D profile can be compared slice by slice with the
    1-D network (area ``pi D^2/4`` per duct, ``W*H`` per chamber).

    Material solids are *not* subtracted here: these are the gross duct/chamber
    passages, which is what the 1-D model calls area.

    Returns ``{section: {"axis", "station_mm", "area_mm2", "solids": {tag: {
    "station_mm", "area_mm2", "analytic_area_mm2"}}, "n_occupied", "length_mm",
    "mean_area_mm2", "min_area_mm2", "max_area_mm2", "volume_mm3"}}``.
    """
    dx = float(dx_mm)
    lo, shape = _grid(scene, dx)
    shape = tuple(int(v) for v in shape)
    ax_name = ("x", "y", "z")
    groups = {}
    for s in scene.solids:
        if s.role != "fluid":
            continue
        ax = int(ax_name.index(axis if axis is not None else s.axis))
        sub = _sub_mask(s, lo, shape, dx)
        if sub is None:
            continue
        (i0, i1, j0, j1, k0, k1), m = sub
        trans = tuple(a for a in (0, 1, 2) if a != ax)
        areas = m.sum(axis=trans).astype(np.float64) * dx * dx
        start = (i0, j0, k0)[ax]
        g = groups.get(s.section)
        if g is None:
            g = {"axis": ax_name[ax], "area_mm2": np.zeros(shape[ax]),
                 "solids": {}}
            groups[s.section] = g
        elif g["axis"] != ax_name[ax]:
            raise ValueError(f"section {s.section!r} mixes axes")
        g["area_mm2"][start:start + len(areas)] += areas
        key = s.tag
        k = 1
        while key in g["solids"]:          # same tag in both banks (system scene)
            key = f"{s.tag}#{k}"
            k += 1
        g["solids"][key] = {"area_mm2": areas,
                            "analytical_area_mm2": s.meta.get("bore_area_mm2"),
                            "analytic_area_mm2": s.meta.get("bore_area_mm2"),
                            "analytic_volume_mm3": float(s.analytic_volume_mm3)}
    for key, g in groups.items():
        a = g["area_mm2"]
        occ = a > 0.0
        g["station_mm"] = lo[int(ax_name.index(g["axis"]))] + (
            np.arange(len(a)) + 0.5) * dx
        g["n_stations"] = int(len(a))
        g["n_occupied"] = int(np.count_nonzero(occ))
        g["length_mm"] = float(g["n_occupied"] * dx)
        g["mean_area_mm2"] = float(a[occ].mean()) if np.any(occ) else 0.0
        g["min_area_mm2"] = float(a[occ].min()) if np.any(occ) else 0.0
        g["max_area_mm2"] = float(a[occ].max()) if np.any(occ) else 0.0
        g["volume_mm3"] = float(a.sum() * dx)
    return groups


# --------------------------------------------------------------------------- #
# STL
# --------------------------------------------------------------------------- #
_STL_HEADER = b"exhaustsim.mesh3d binary STL - units mm, vehicle frame (x aft, y right, z up)"


def _stl_triangles(solids):
    tris = []
    for s in solids:
        V, F = s.mesh()
        tris.append(V[F])
    if not tris:
        return np.zeros((0, 3, 3), dtype=np.float64)
    return np.concatenate(tris, axis=0)


def write_stl(scene, path, roles=None, exported_only=True):
    """Write the scene's solids as one binary STL (millimetres, outward normals).

    Deterministic: the 80-byte header carries no timestamp, so identical input
    gives identical bytes.
    """
    solids = scene.select(roles=roles, exported_only=exported_only)
    T = _stl_triangles(solids)
    n = int(len(T))
    nrm = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    ln = np.linalg.norm(nrm, axis=1)
    ln[ln == 0.0] = 1.0
    nrm = nrm / ln[:, None]
    dt = np.dtype([("f", "<f4", 12), ("a", "<u2")])
    rec = np.zeros(n, dtype=dt)
    rec["f"][:, 0:3] = nrm
    rec["f"][:, 3:12] = T.reshape(n, 9)
    header = (_STL_HEADER + b"\0" * 80)[:80]
    buf = header + struct.pack("<I", n) + rec.tobytes()
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(buf)
    return len(buf)


def read_stl(path):
    """Parse a binary STL back into triangles (for round-trip validation)."""
    raw = Path(path).read_bytes()
    if len(raw) < 84:
        raise ValueError("not a binary STL")
    n = struct.unpack_from("<I", raw, 80)[0]
    if len(raw) != 84 + 50 * n:
        raise ValueError("binary STL size does not match its triangle count")
    arr = np.frombuffer(raw, dtype=[("f", "<f4", 12), ("a", "<u2")], count=n, offset=84)
    return {
        "n_triangles": int(n),
        "normals": arr["f"][:, 0:3].astype(np.float64),
        "vertices": arr["f"][:, 3:12].reshape(n, 3, 3).astype(np.float64),
        "bytes": len(raw),
    }


def _tri_volume(T):
    if len(T) == 0:
        return 0.0
    a, b, c = T[:, 0], T[:, 1], T[:, 2]
    return float(np.sum(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6.0)


def scene_stats(scene, roles=None, exported_only=False):
    """Validation table: analytic vs meshed volume, topology, triangle count."""
    rows = []
    for s in scene.select(roles=roles, exported_only=exported_only):
        topo = s.topology()
        vol = s.volume_mm3()
        av = float(s.analytic_volume_mm3)
        rel = (vol - av) / av if av else 0.0
        lo, hi = s.bounds()
        rows.append({
            "tag": s.tag, "section": s.section, "role": s.role, "axis": s.axis,
            "export": bool(s.export), "n_triangles": int(s.n_triangles),
            "analytic_volume_mm3": av, "mesh_volume_mm3": vol,
            "rel_err": float(rel), "gross_volume_mm3": s.gross_volume_mm3,
            "area_mm2": s.area_mm2(), "watertight": bool(topo["watertight"]),
            "n_bad_edges": int(topo["n_bad_edges"]), "euler": int(topo["euler"]),
            "bounds_min_mm": [float(v) for v in lo],
            "bounds_max_mm": [float(v) for v in hi],
        })
    return rows


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _fmt_row(cols, widths):
    return "  ".join(str(c).ljust(w) for c, w in zip(cols, widths))


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="python3 -m exhaustsim.mesh3d",
        description="Branch 7 Phase 0: preset JSON -> watertight STL solids, LBM "
                    "voxel mask and station cross-section profiles.")
    ap.add_argument("--preset", default="data/e46m3_stock.json",
                    help="preset JSON (default data/e46m3_stock.json)")
    ap.add_argument("--out-dir", default="assets", help="output directory")
    ap.add_argument("--dx", type=float, default=4.0, help="voxel size in mm")
    ap.add_argument("--n-sides", type=int, default=64,
                    help="circle facet count for the triangulation")
    ap.add_argument("--stem", default=None,
                    help="STL file stem (default e46m3_stock)")
    ap.add_argument("--no-voxel", action="store_true",
                    help="skip the voxelisation / station report")
    args = ap.parse_args(argv)

    preset_path = Path(args.preset)
    pd = _load_preset(preset_path)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = args.stem
    if stem is None:
        stem = preset_path.stem

    parts = [("header", "header_primaries"), ("collector", "collector"),
             ("muffler", "muffler"), ("system", "system")]
    manifest = {"preset": str(preset_path), "preset_name": pd.get("name", ""),
                "dx_mm": args.dx, "n_sides": args.n_sides, "files": {}, "scenes": {},
                "layout": dict(LAYOUT)}
    print(f"preset: {preset_path}  ({pd.get('name', '')})")
    print(f"{'file':28s} {'tris':>8s} {'bytes':>10s} {'vol_L':>9s} {'area_mm2':>12s} "
          f"{'watertight':>10s}")
    for part, suffix in parts:
        sc = build_scene(pd, part=part, n_sides=args.n_sides)
        roles = ("material",) if part == "muffler" else None
        path = out_dir / f"{stem}_{suffix}.stl"
        nbytes = write_stl(sc, path, roles=roles)
        st = scene_stats(sc)
        T = _stl_triangles(sc.select(roles=roles))
        vol = _tri_volume(T)
        area = float(0.5 * np.sum(np.linalg.norm(
            np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1))) if len(T) else 0.0
        wt = all(r["watertight"] for r in st)
        print(f"{path.name:28s} {len(T):8d} {nbytes:10d} {vol/1e6:9.4f} {area:12.1f} "
              f"{str(wt):>10s}")
        sidecar = {
            "file": path.name, "bytes": nbytes, "units": "mm", "format": "binary STL",
            "frame": "vehicle: x aft, y right, z up, z=0 ground, origin rear-axle centreline",
            "part": part, "roles_written": list(roles) if roles else ["fluid", "material"],
            "n_triangles": int(len(T)), "volume_mm3": vol, "area_mm2": area,
            "watertight": bool(wt),
            "dimension_source": {
                "header": "exhaust.header.primary_L[], primary_d, collector_L, collector_d",
                "collector": "exhaust.header.collector_L, collector_d, primary_d",
                "muffler": "exhaust.muffler.L, width, height, wall, topology.elements",
                "system": "all exhaust.* keys; layout constants are [estimate] (LAYOUT)",
            }[part],
            "solids": st,
        }
        (out_dir / f"{stem}_{suffix}.json").write_text(json.dumps(sidecar, indent=1))
        manifest["files"][part] = {
            "file": path.name, "bytes": nbytes, "n_triangles": int(len(T)),
            "volume_mm3": vol, "area_mm2": area, "watertight": bool(wt),
            "solids": [{"tag": r["tag"], "role": r["role"],
                        "n_triangles": r["n_triangles"],
                        "analytic_volume_mm3": r["analytic_volume_mm3"],
                        "mesh_volume_mm3": r["mesh_volume_mm3"],
                        "rel_err": r["rel_err"], "watertight": r["watertight"],
                        "export": r["export"], "axis": r["axis"]}
                       for r in st],
        }

    if not args.no_voxel:
        print()
        print(f"voxel masks at dx = {args.dx} mm (budget = {BUDGET_WASTE} x fluid cells):")
        for kind in ("muffler", "manifold"):
            sc = build_module_scene(pd, kind=kind, n_sides=args.n_sides)
            mask, meta = voxelize(sc, args.dx)
            print(f"  {kind}_module: cells={meta['n_fluid_cells']:9d} "
                  f"V={meta['fluid_volume_L']:7.3f} L  "
                  f"budget={meta['budget_cells']/1e6:6.3f} M  "
                  f"bbox={meta['shape']}  sha256={meta['sha256'][:16]}")
            manifest["scenes"][f"{kind}_module"] = {
                k: v for k, v in meta.items() if k != "sha256"}
            manifest["scenes"][f"{kind}_module"]["sha256"] = meta["sha256"]
        sc = build_scene(pd, part="system", n_sides=args.n_sides)
        mask, meta = voxelize(sc, args.dx)
        print(f"  system:        cells={meta['n_fluid_cells']:9d} "
              f"V={meta['fluid_volume_L']:7.3f} L  "
              f"budget={meta['budget_cells']/1e6:6.3f} M  "
              f"bbox={meta['shape']}  sha256={meta['sha256'][:16]}")
        manifest["scenes"]["system"] = {k: v for k, v in meta.items() if k != "sha256"}
        manifest["scenes"]["system"]["sha256"] = meta["sha256"]

        print()
        print("station cross-sections (mean area over occupied stations):")
        for sc_name, sc in (("system", build_scene(pd, part="system",
                                                   n_sides=args.n_sides)),):
            sl = station_slices(sc, args.dx)
            print(f"  [{sc_name}]")
            for key in sorted(sl):
                g = sl[key]
                ana = [v["analytic_area_mm2"] for v in g["solids"].values()
                       if v["analytic_area_mm2"]]
                ana_s = f"{min(ana):8.1f}-{max(ana):8.1f}" if ana else "     n/a"
                print(f"    {key:18s} axis={g['axis']} occ={g['n_occupied']:4d} "
                      f"len={g['length_mm']:7.1f} mm  mean A={g['mean_area_mm2']:9.1f} "
                      f"mm2  analytic {ana_s}")

    man_path = out_dir / f"{stem}_mesh_manifest.json"
    man_path.write_text(json.dumps(manifest, indent=1))
    total = sum(v["bytes"] for v in manifest["files"].values())
    print(f"\nSTL total: {total} bytes ({total/1e6:.2f} MB) -> {out_dir}")
    print(f"manifest: {man_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())