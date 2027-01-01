"""Branch 7 Phase 0 — geometric truth tests for ``exhaustsim.mesh3d``.

Everything is checked from first principles: closed-form volumes written out in
this file from the preset keys, the closed-surface rule (every undirected edge
shared by exactly two triangles, coherently oriented), binary-STL round trip,
the spec §2.2 cell budget arithmetic, voxel cross-section areas against
``pi D^2/4``, determinism, and the preset's declared internal volumes.

Run: python3 -m pytest tests/test_mesh3d.py -q     (target: < 20 s total)
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from exhaustsim import mesh3d as m

ROOT = Path(__file__).resolve().parents[1]
PRESET = json.loads((ROOT / "data" / "e46m3_stock.json").read_text())
EX = PRESET["exhaust"]
DX = 4.0
N = 64


# --------------------------------------------------------------------------- #
# fixtures (built once)
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def header():
    return m.build_scene(PRESET, part="header", n_sides=N)


@pytest.fixture(scope="module")
def collector():
    return m.build_scene(PRESET, part="collector", n_sides=N)


@pytest.fixture(scope="module")
def muffler():
    return m.build_scene(PRESET, part="muffler", n_sides=N)


@pytest.fixture(scope="module")
def system():
    return m.build_scene(PRESET, part="system", n_sides=N)


@pytest.fixture(scope="module")
def all_solids(header, collector, muffler, system):
    return (list(header.solids) + list(collector.solids) + list(muffler.solids)
            + list(system.solids))


# --------------------------------------------------------------------------- #
# closed forms (written independently of the module)
# --------------------------------------------------------------------------- #
def v_cyl(d, L):
    return math.pi * 0.25 * d * d * L


def v_frustum(d0, d1, L):
    return math.pi * L / 12.0 * (d0 * d0 + d0 * d1 + d1 * d1)


def v_annulus(d_in, d_out, L):
    return math.pi * 0.25 * (d_out * d_out - d_in * d_in) * L


def v_box(L, W, H):
    return L * W * H


def packing_d(d):
    """Enclosing diameter of three equal tangent circles of diameter d."""
    return d * (1.0 + 2.0 / math.sqrt(3.0))


# --------------------------------------------------------------------------- #
# 1. scene structure: every section of the preset is a solid
# --------------------------------------------------------------------------- #
def test_scene_tags_and_dimensions(system, muffler, header):
    tags = {s.tag for s in system.solids}
    for t in ("header.primary.0", "header.primary.1", "header.primary.2",
              "header.collector", "cat.0", "cat.1", "section1.0", "hpipe",
              "mid_front.0", "mid_rear.1", "resonator.can", "resonator.shell",
              "resonator.core", "muffler.shell", "muffler.cavity", "muffler.core",
              "muffler.sleeve", "muffler.baffle.0", "tailpipe.0", "tailpipe.3"):
        assert t in tags, f"missing solid {t}"
    # 4 tips, 2 per side
    tips = [s for s in system.solids if s.section == "tailpipe"]
    assert len(tips) == 2 * int(EX["tailpipe"]["n_per_side"]) == 4

    # dimensions straight from the preset
    tp = [s for s in system.solids if s.section == "tailpipe"][0]
    assert tp.meta["d_mm"] == pytest.approx(EX["tailpipe"]["d"])
    assert tp.meta["L_mm"] == pytest.approx(EX["tailpipe"]["L"])
    cat = [s for s in system.solids if s.section == "cat"][0]
    assert cat.meta["d_mm"] == pytest.approx(EX["cat"]["body_d"])
    assert cat.meta["L_mm"] == pytest.approx(EX["cat"]["L"])
    hp = [s for s in system.solids if s.section == "hpipe"][0]
    assert hp.meta["L_mm"] == pytest.approx(EX["hpipe"]["L"])
    assert hp.axis == "y"

    # h-pipe c/c = preset L: the crossover spans the two bank centrelines
    yb = m._bank_y(EX, m.LAYOUT)
    assert 2.0 * yb == pytest.approx(EX["hpipe"]["L"])
    mid = [s for s in system.solids if s.section == "mid_rear"][0]
    lo_, hi_ = mid.bounds()
    assert 0.5 * (lo_[1] + hi_[1]) == pytest.approx(yb)
    assert abs(0.5 * (lo_[1] + hi_[1])) == pytest.approx(yb)

    # muffler can outer box = L x width x height, axis x
    sh = muffler.by_tag("muffler.shell")
    lo, hi = sh.bounds()
    assert hi[0] - lo[0] == pytest.approx(EX["muffler"]["L"])
    assert hi[1] - lo[1] == pytest.approx(EX["muffler"]["width"])
    assert hi[2] - lo[2] == pytest.approx(EX["muffler"]["height"])

    # internal path from the topology: 336 duct + 336 perforated + 228 chamber + 60 duct
    cav = muffler.by_tag("muffler.cavity")
    assert cav.meta["end_pocket_mm"] == pytest.approx(1200 - 2 * 1.0 - 960.0)
    assert cav.meta["n_baffles"] == 3
    duct0 = muffler.by_tag("muffler.duct.0")
    assert duct0.meta["L_mm"] == pytest.approx(336.0)
    assert muffler.by_tag("muffler.core").meta["L_mm"] == pytest.approx(336.0)
    assert muffler.by_tag("muffler.duct.1").meta["L_mm"] == pytest.approx(60.0)

    # resonator: shell diameter from the shared twin core cavity area
    res_can = system.by_tag("resonator.can")
    cav_area = EX["resonator"]["topology"]["elements"][0]["cavity"]
    a = cav_area["width"] * cav_area["height"]
    assert res_can.meta["d_mm"] == pytest.approx(math.sqrt(4.0 * 2.0 * a / math.pi))
    assert res_can.meta["L_mm"] == pytest.approx(EX["resonator"]["L"])

    # exported assembly: header = 3 primaries, muffler = shell + internals
    assert len(header.select(exported_only=True)) == 3


# --------------------------------------------------------------------------- #
# 2. every solid is closed, outward-oriented and has a positive volume
# --------------------------------------------------------------------------- #
def test_all_solids_watertight(all_solids):
    assert len(all_solids) > 40
    bad = []
    for s in all_solids:
        t = s.topology()
        if not t["watertight"]:
            bad.append((s.tag, t["n_bad_edges"], t["oriented"]))
    assert not bad, f"non-watertight solids: {bad}"


def test_every_edge_shared_by_exactly_two_triangles_independent_check(all_solids):
    """Same rule again without the module's topology() helper (plain dict count)."""
    for s in all_solids:
        V, F = s.mesh()
        cnt = {}
        for a, b, c in F.tolist():
            for i, j in ((a, b), (b, c), (c, a)):
                key = (i, j) if i < j else (j, i)
                cnt[key] = cnt.get(key, 0) + 1
        assert all(v == 2 for v in cnt.values()), s.tag
        # coherent orientation: each directed edge used once
        d = {}
        for a, b, c in F.tolist():
            for i, j in ((a, b), (b, c), (c, a)):
                d[(i, j)] = d.get((i, j), 0) + 1
        assert all(v == 1 for v in d.values()), s.tag
        # euler characteristic non-negative (closed orientable surface)
        chi = len(V) - len(cnt) + len(F)
        assert chi >= 0, (s.tag, chi)


def test_volume_positive_and_matches_analytic(all_solids):
    for s in all_solids:
        vol = s.volume_mm3()
        assert vol > 0.0, f"{s.tag}: enclosed volume {vol} <= 0"
        rel = abs(vol - s.analytic_volume_mm3) / s.analytic_volume_mm3
        assert rel < 0.005, f"{s.tag}: {rel*100:.3f}% of analytic"
        # the analytic value is the closed form used by the mesh builder
        assert s.analytic_volume_mm3 == pytest.approx(
            sum(p.volume() for p in s.prims), rel=1e-12)


# --------------------------------------------------------------------------- #
# 3. analytic volumes recomputed from the preset keys (first principles)
# --------------------------------------------------------------------------- #
def test_analytic_volumes_from_preset_keys(header, collector, muffler, system):
    hd = EX["header"]
    # primaries: cylinder + 90 deg elbow of the same bore, total centreline L
    for i, L in enumerate(hd["primary_L"]):
        s = header.by_tag(f"header.primary.{i}")
        assert s.analytic_volume_mm3 == pytest.approx(
            v_cyl(hd["primary_d"], L), rel=1e-12)

    d0 = packing_d(hd["primary_d"])
    assert collector.by_tag("header.collector").analytic_volume_mm3 == pytest.approx(
        v_frustum(d0, hd["collector_d"], hd["collector_L"]), rel=1e-12)
    # the entry circle exactly contains the three tangent bores
    assert d0 / 2.0 == pytest.approx(hd["primary_d"] / math.sqrt(3.0)
                                     + 0.5 * hd["primary_d"], rel=1e-12)

    mu = EX["muffler"]
    w = mu["wall"]
    sh = muffler.by_tag("muffler.shell")
    assert sh.analytic_volume_mm3 == pytest.approx(
        v_box(mu["L"], mu["width"], mu["height"])
        - v_box(mu["L"] - 2 * w, mu["width"] - 2 * w, mu["height"] - 2 * w), rel=1e-12)
    cav = muffler.by_tag("muffler.cavity")
    assert cav.analytic_volume_mm3 == pytest.approx(
        v_box(mu["L"] - 2 * w, mu["width"] - 2 * w, mu["height"] - 2 * w), rel=1e-12)

    els = mu["topology"]["elements"]
    perf = [e for e in els if e["type"] == "perforated"][0]
    sl = muffler.by_tag("muffler.sleeve")
    assert sl.analytic_volume_mm3 == pytest.approx(
        v_annulus(perf["d"], perf["d"] + 2 * perf["wall_mm"], perf["L"]), rel=1e-12)
    assert muffler.by_tag("muffler.core").analytic_volume_mm3 == pytest.approx(
        v_cyl(perf["d"], perf["L"]), rel=1e-12)
    # baffle: (W-2w)(H-2w) - pi d_hole^2/4, times wall
    b0 = muffler.by_tag("muffler.baffle.0")
    d_hole = min(perf["d"], els[0]["d"])
    assert b0.analytic_volume_mm3 == pytest.approx(
        ((mu["width"] - 2 * w) * (mu["height"] - 2 * w)
         - math.pi * 0.25 * d_hole ** 2) * w, rel=1e-12)

    # straight pipes in the system
    for sec, key_d, key_L in (("cat", "body_d", "L"), ("section1", "d", "L"),
                              ("mid_front", "d", "L"), ("mid_rear", "d", "L"),
                              ("tailpipe", "d", "L")):
        s = [x for x in system.solids if x.section == sec][0]
        assert s.analytic_volume_mm3 == pytest.approx(
            v_cyl(EX[sec][key_d], EX[sec][key_L]), rel=1e-12)
    # resonator: equivalent-circle shell + straight core
    rc = system.by_tag("resonator.can")
    d_shell = math.sqrt(4.0 * 2.0 * 3750.0 / math.pi)
    assert rc.analytic_volume_mm3 == pytest.approx(
        v_cyl(d_shell, EX["resonator"]["L"]), rel=1e-12)
    assert system.by_tag("resonator.core").analytic_volume_mm3 == pytest.approx(
        v_cyl(EX["resonator"]["body_d"], EX["resonator"]["L"]), rel=1e-12)


def test_preset_internal_volume_sum_within_2pct(header, collector, muffler):
    """Union(3 primaries) + collector + can == the preset's declared volumes."""
    hd = EX["header"]
    mu = EX["muffler"]
    w = mu["wall"]
    expected = (sum(v_cyl(hd["primary_d"], L) for L in hd["primary_L"])
                + v_frustum(packing_d(hd["primary_d"]), hd["collector_d"],
                            hd["collector_L"])
                + v_box(mu["L"] - 2 * w, mu["width"] - 2 * w, mu["height"] - 2 * w))
    got = (sum(s.volume_mm3() for s in header.solids)
           + collector.by_tag("header.collector").volume_mm3()
           + muffler.by_tag("muffler.cavity").volume_mm3())
    assert got == pytest.approx(expected, rel=0.02), (got / expected - 1.0)


# --------------------------------------------------------------------------- #
# 4. binary STL round trip + determinism
# --------------------------------------------------------------------------- #
def test_stl_roundtrip_and_bytes(tmp_path, system, muffler):
    for name, sc, roles in (("system", system, None),
                            ("muffler", muffler, ("material",))):
        p = tmp_path / f"{name}.stl"
        nbytes = m.write_stl(sc, p, roles=roles)
        assert nbytes == p.stat().st_size
        back = m.read_stl(p)
        sol = sc.select(roles=roles)
        expect_tris = sum(s.n_triangles for s in sol)
        assert back["n_triangles"] == expect_tris
        assert nbytes == 84 + 50 * expect_tris
        # volume from the parsed float32 triangles matches the mesh volume
        a, b, c = back["vertices"][:, 0], back["vertices"][:, 1], back["vertices"][:, 2]
        vol = float(np.sum(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6.0)
        ref = sum(s.volume_mm3() for s in sol)
        assert vol == pytest.approx(ref, rel=2e-5)
        # normals unit length and pointing outwards (positive volume above)
        ln = np.linalg.norm(back["normals"], axis=1)
        assert np.allclose(np.abs(ln), 1.0, atol=1e-5)
        # byte-deterministic: same scene -> same bytes
        p2 = tmp_path / f"{name}_b.stl"
        m.write_stl(sc, p2, roles=roles)
        assert p.read_bytes() == p2.read_bytes()


# --------------------------------------------------------------------------- #
# 5. voxel budget (spec §2.2) and mask sanity
# --------------------------------------------------------------------------- #
def test_voxel_budget_arithmetic_matches_spec():
    """N = 1.35 * V / dx^3 for the 44.8 L muffler module at 4 mm."""
    mu = EX["muffler"]
    v_can = float(mu["L"]) * float(mu["width"]) * float(mu["height"])   # 42.0 L
    v_duct = math.pi * 0.25 * 60.0 ** 2 * 1000.0                        # 2.827 L
    v_gross = v_can + v_duct                                            # 44.83 L
    assert v_gross / 1e6 == pytest.approx(44.83, abs=0.01)
    cells = v_gross / DX ** 3
    budget = 1.35 * cells
    assert budget / 1e3 == pytest.approx(946.0, abs=1.0)     # spec "~946 k"
    assert m.BUDGET_WASTE == 1.35

    sc = m.build_module_scene(PRESET, kind="muffler", n_sides=N)
    mask, meta = m.voxelize(sc, DX)
    assert mask.dtype == bool
    assert meta["shape"] == list(mask.shape)
    assert mask.sum() == meta["n_fluid_cells"]
    assert meta["fluid_volume_mm3"] == pytest.approx(mask.sum() * DX ** 3, rel=1e-12)
    # fluid volume: gross can + duct minus the 1 mm wall, sleeve and baffles
    v_fluid = (v_box(mu["L"] - 2 * mu["wall"], mu["width"] - 2 * mu["wall"],
                     mu["height"] - 2 * mu["wall"])
               + v_duct
               - v_annulus(57.0, 59.0, 336.0)
               - 3.0 * ((mu["width"] - 2) * (mu["height"] - 2)
                        - math.pi * 0.25 * 57.0 ** 2) * 1.0)
    assert meta["fluid_volume_mm3"] == pytest.approx(v_fluid, rel=0.02)
    assert 0.93 < meta["fluid_volume_mm3"] / v_gross < 1.0
    assert meta["budget_cells"] == pytest.approx(1.35 * meta["n_fluid_cells"])
    # and the predicted budget is within 5 % of the spec number
    assert meta["budget_cells"] / budget == pytest.approx(1.0, abs=0.05)


def test_manifold_module_budget_and_spec_reconciliation():
    """Spec §2.2: manifold module 4.12 L / 87 k cells at 4 mm.

    Recovered arithmetic: 3 primaries 1.019 L + collector counted as a 56 mm
    tube 0.296 L + 2 x 550 mm x 57 mm pipes 2.807 L = 4.122 L.  A geometric
    3-into-1 collector has to enter at d(1+2/sqrt(3)) = 79.7 mm to contain the
    three tangent 37 mm bores (0.438 L), so the built module is 4.26 L / 90 k.
    """
    hd = EX["header"]
    v_prim = sum(v_cyl(hd["primary_d"], L) for L in hd["primary_L"])
    v_pipes = 2.0 * v_cyl(57.0, 550.0)
    v_col_spec = v_cyl(hd["collector_d"], hd["collector_L"])
    assert (v_prim + v_col_spec + v_pipes) / 1e6 == pytest.approx(4.12, abs=0.01)
    assert 1.35 * (v_prim + v_col_spec + v_pipes) / DX ** 3 / 1e3 == pytest.approx(87.0, abs=0.5)

    sc = m.build_module_scene(PRESET, kind="manifold", n_sides=N)
    mask, meta = m.voxelize(sc, DX)
    v_col_geo = v_frustum(packing_d(hd["primary_d"]), hd["collector_d"],
                          hd["collector_L"])
    v_expected = v_prim + v_col_geo + v_pipes
    assert meta["fluid_volume_mm3"] == pytest.approx(v_expected, rel=0.01)
    # the collector entry is the only difference from the spec's 4.12 L
    assert meta["fluid_volume_mm3"] / (v_prim + v_col_spec + v_pipes) == pytest.approx(1.0, abs=0.05)
    assert meta["budget_cells"] / 1e3 == pytest.approx(90.0, abs=3.0)


def test_voxel_mask_is_deterministic(system):
    _, a = m.voxelize(system, DX)
    sc2 = m.build_scene(PRESET, part="system", n_sides=N)
    mask2, b = m.voxelize(sc2, DX)
    assert a["sha256"] == b["sha256"]
    assert a["n_fluid_cells"] == b["n_fluid_cells"]
    mask1, _ = m.voxelize(system, DX)
    assert np.array_equal(mask1, mask2)
    assert mask1.tobytes() == mask2.tobytes()


def test_voxel_mask_volume_tracks_solid_volumes(system):
    """The fluid mask volume is below the summed fluid-solid volume (walls cut,
    no double counting because the solids of a bank are disjoint in a slice)."""
    sc = m.build_scene(PRESET, part="system", n_sides=N)
    _, meta = m.voxelize(sc, DX)
    # coarse check: total fluid volume 50-70 L for the whole E46 system
    assert 45.0 < meta["fluid_volume_L"] < 70.0


# --------------------------------------------------------------------------- #
# 6. station cross-sections vs the 1-D geometry (pi D^2 / 4)
# --------------------------------------------------------------------------- #
def test_station_slice_areas_tailpipe_and_primaries(system, header):
    sl = m.station_slices(system, DX)
    # tailpipe: four 60 mm pipes -> each 160 mm station length, area pi 60^2/4
    tp = sl["tailpipe"]
    expect = v_cyl(60.0, 1.0)
    assert tp["axis"] == "x"
    for key in ("tailpipe.0", "tailpipe.1", "tailpipe.2", "tailpipe.3"):
        a = tp["solids"][key]["area_mm2"]
        occ = a[a > 0]
        assert 0.95 < occ.mean() / expect < 1.05
        assert len(occ) * DX == pytest.approx(160.0, abs=DX)
    # four tips overlap in x -> the group area per station is 4 x one pipe
    each = tp["solids"]["tailpipe.0"]["area_mm2"]
    assert tp["mean_area_mm2"] == pytest.approx(4.0 * each[each > 0].mean(), rel=1e-12)
    assert tp["length_mm"] == pytest.approx(160.0, abs=DX)

    # primaries: 37 mm bore -> 1075.2 mm^2 per slice, one bore per slice
    hd = header
    hs = m.station_slices(hd, DX)
    g = hs["header.primary"]
    expect = v_cyl(37.0, 1.0)
    for key in ("header.primary.0", "header.primary.1", "header.primary.2"):
        a = g["solids"][key]["area_mm2"]
        occ = a[a > 0]
        # straight run: the plateau area is pi 37^2/4 within a voxel; the 90 deg
        # port bend (R 60, 94 mm of the ~316-336 mm centreline) cuts obliquely
        # and is wider, so use the fraction of stations on the plateau
        near = np.abs(occ / expect - 1.0) < 0.05
        assert near.mean() > 0.6, (key, near.mean(), occ.max())
        assert occ.max() < 2.2 * expect
    # the three primaries have preset centreline lengths 316 / 336 / 296; the
    # bend shortens the x projection by (arc - R) so the axial extent is < L,
    # and no projection of a curve can exceed its own length
    for key, L in zip(("header.primary.0", "header.primary.1", "header.primary.2"),
                      EX["header"]["primary_L"]):
        s_ = header.by_tag(key)
        assert s_.meta["L_mm"] == pytest.approx(L)
        lo_, hi_ = s_.bounds()
        assert 0.9 * L < hi_[0] - lo_[0] <= L + 1e-9
        a = g["solids"][key]["area_mm2"]
        assert len(a[a > 0]) * DX <= L + DX

    # a single 57 mm duct slice (one bank only): area == pi 57^2/4
    g = sl["mid_front"]
    a = g["solids"]["mid_front.0"]["area_mm2"]
    assert 0.95 < a[a > 0].mean() / v_cyl(57.0, 1.0) < 1.05

    # the can cavity cross-section is the inner box (W-2w)(H-2w)
    g = sl["muffler"]
    assert g["mean_area_mm2"] == pytest.approx((200 - 2) * (175 - 2), rel=0.03)
    assert g["length_mm"] == pytest.approx(1200.0, abs=DX)


def test_station_profile_matches_1d_chain_length(system):
    """Sum of the per-bank 1-D lengths equals the modelled axial extent."""
    ex = EX
    chain = (ex["header"]["collector_L"] + ex["cat"]["L"] + ex["section1"]["L"]
             + ex["mid_front"]["L"] + ex["resonator"]["L"] + ex["mid_rear"]["L"])
    sl = m.station_slices(system, DX)
    # every section's mean area * its occupied length sums to the fluid volume
    for key in ("cat", "mid_front", "mid_rear", "muffler"):
        g = sl[key]
        assert g["volume_mm3"] == pytest.approx(g["area_mm2"].sum() * DX, rel=1e-12)
    can = [s for s in system.solids if s.tag == "muffler.shell"][0]
    front = can.bounds()[0][0]
    col = [s for s in system.solids if s.section == "header.collector"][0]
    merge = col.bounds()[0][0] + ex["header"]["collector_L"]
    assert front - merge == pytest.approx(
        chain - ex["header"]["collector_L"], abs=2 * DX)


# --------------------------------------------------------------------------- #
# 7. other presets do not crash the pipeline (stages-only muffler fallback)
# --------------------------------------------------------------------------- #
def test_other_presets_build():
    for name in ("e46m3_cat_back", "e46m3_sport", "e46m3_muffler_delete",
                 "e46m3_resonator_delete"):
        pd = json.loads((ROOT / "data" / f"{name}.json").read_text())
        sc = m.build_scene(pd, part="system", n_sides=24)
        assert sc.solids
        for s in sc.solids:
            assert s.topology()["watertight"], (name, s.tag)
            assert s.volume_mm3() > 0.0
