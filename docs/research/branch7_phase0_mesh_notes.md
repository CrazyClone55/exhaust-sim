# Branch 7 — Phase 0 mesh pipeline: notes and validation

Status: **done** (2026-01-01).  Modules: `exhaustsim/mesh3d.py` (pure numpy + stdlib,
no mesh library, no new dependency), `tests/test_mesh3d.py` (14 tests, 1.4 s),
`assets/e46m3_stock_*.stl` + sidecar `.json` + `e46m3_stock_mesh_manifest.json`.

    python3 -m exhaustsim.mesh3d --preset data/e46m3_stock.json --out-dir assets --dx 4.0
    python3 -m pytest tests/test_mesh3d.py -q          # 14 passed in ~1.4 s
Units mm / mm³; frame x aft (flow), y right, z up, z = 0 ground, origin on the rear-axle
centreline at the can mid-depth.  Every solid is a closed triangulated surface (each
undirected edge in exactly 2 triangles, coherently oriented, outward normals) that
remembers its analytic primitive, so volume, point-in-solid and station area are exact.
`role` is `fluid` (bores, chambers, cavity) or `material` (wall, sleeve, baffles).

## 1. Geometry mapping (preset key -> 3-D solid)

| preset keys | solid tag(s) | primitive | closed form |
|---|---|---|---|
| `header.primary_L[3]`, `header.primary_d` | `header.primary.0/1/2` (fluid, x) | straight cylinder + 90° torus elbow, R = 60 mm `[estimate]`; centreline length = `primary_L[i]` | `π d² L / 4` |
| `header.primary_d`, `collector_d`, `collector_L` | `header.collector` (fluid, x) | cone frustum, entry `d(1+2/√3)` (three tangent bores), exit `collector_d` | `πL/12 (d0²+d0d1+d1²)` |
| `cat.body_d`, `cat.L`, `cat.n_sec`, `cat_stagger_mm` | `cat.0`, `cat.1` (fluid, x) | straight cylinder, staggered 130 mm so the 120 mm bodies clear | `π d² L / 4` |
| `section1.d`, `section1.L` | `section1.0/1` | straight cylinder (bank 0 length `L`, bank 1 `L + stagger`) | `π d² L / 4` |
| `hpipe.L`, `hpipe.d`, `hpipe.enabled` | `hpipe` (fluid, **y**) | straight cylinder centred on y = 0, axis y, spanning ±`L/2` = both bank centrelines | `π d² L / 4` |
| `mid_front`, `mid_rear` (`d`, `L`) | `mid_front.0/1`, `mid_rear.0/1` | straight cylinders at y = ±`hpipe.L/2` | `π d² L / 4` |
| `resonator.L/body_d`, `topology[p].cavity`, `wall_mm` | `resonator.can` (fluid), `resonator.core` (fluid), `resonator.shell` (material) | equivalent-diameter cylinder `D = √(8·cavity_area/π)` (twin cores in one 98 mm shell), inner bore `body_d`, annular shell bore→bore+2`wall` | `π d² L / 4`, annulus |
| `muffler.L/width/height/wall`, `muffler.topology.elements` | `muffler.shell` (material, 24 tri), `muffler.cavity` (fluid, 12 tri), `muffler.duct.0/1`, `muffler.core`, `muffler.sleeve` (material), `muffler.baffle.0/1/2` (material) | can along **x**: `L = 1200` x, `width = 200` y, `height = 175` z; cavity = inner box `(L-2w)(W-2w)(H-2w)`; element path walked from the front face: duct 336/57, perforated 336/57 + sleeve annulus 57→59, chamber 228 (empty), duct 60/60; baffles `PlateHole` = (W-2w)(H-2w) − π d_hole²/4, 1 mm thick; 120 mm end pocket after the last element | box shell, annuli, plate − hole |
| `tailpipe.L/d/n_per_side/y_tip/z_tip/y_pitch` | `tailpipe.0..3` | 4 straight cylinders from the can rear face at `±y_tip ± pitch/2`, z = `z_tip` | `π d² L / 4` |

Only *dimensions* come from the preset; every *placement* constant is an `[estimate]` in
`LAYOUT` and copied into the manifest (`bank_y_mm 40`, `axis_z_mm 330`, `can_center_x_mm 0`,
`cat_stagger_mm 130`, `primary_bend_r_mm 60`, `stub_default_mm 120`, `res_shell_wall_mm 1`,
`module_duct_*`).  With the h-pipe enabled the bank offset is `hpipe.L/2 = 38.5`, so the
cross tube lands exactly on both centrelines.  The `topology` graph is authoritative for the
can internals; `stages`-only presets fall back to one bore (tested, all watertight).

## 2. Validation table (n_sides = 64, the default; 33 solids in the system scene)

| solid | role | tris | analytic mm³ | built mm³ | err | χ | bad edges | watertight |
|---|---|---|---|---|---|---|---|---|
| header.primary.0 / 1 / 2 | fluid | 2304 | 339 766 / 361 271 / 318 262 | 339 058 / 360 528 / 317 589 | −0.21 % | 2 | 0 | yes |
| header.collector | fluid | 256 | 438 455 | 437 751 | −0.16 % | 2 | 0 | yes |
| cat.0/1, hpipe | fluid | 256 | 2 940 531 / 196 485 | 2 935 809 / 196 170 | −0.16 % | 2 | 0 | yes |
| section1.0 / 1 (bank 1 + stagger) | fluid | 256 | 801 577 / 1 099 306 | 800 290 / 1 097 541 | −0.16 % | 2 | 0 | yes |
| mid_front.0/1, mid_rear.0/1 | fluid | 256 | 1 403 467 / 1 786 231 | … | −0.16 % | 2 | 0 | yes |
| resonator.can / .core / .shell | fluid/fluid/mat | 256/256/512 | 1 725 000 / 586 905 / 69 887 | 1 722 230 / 585 962 / 69 775 | −0.16 % | 2/2/0 | 0 | yes |
| muffler.shell / .cavity | mat / fluid | 24 / 12 | 963 708 / 41 036 292 | identical | 0.000 % | 4 / 2 | 0 | yes |
| muffler.duct.0 / .core / .duct.1 | fluid | 256 | 857 391 / 857 391 / 169 646 | … | −0.16 % | 2 | 0 | yes |
| muffler.sleeve | material | 512 | 61 223 | 61 125 | −0.16 % | 0 | 0 | yes |
| muffler.baffle.0/1/2 | material | 512 | 31 702 / 31 702 / 31 427 | 31 624 / 31 624 / 31 349 | −0.25 % | 0 | 0 | yes |
| tailpipe.0..3 | fluid | 256 | 452 389 | 451 663 | −0.16 % | 2 | 0 | yes |

Error is the inscribed-polygon discretisation (−(1−cos(π/n))·2 ≈ 0.2 % at 64 facets); boxes
and the 12-tri cavity are exact.  χ = 2 genus-0, 0 for annuli (sleeve, holed baffles), 4 for
the box shell.  `tests/test_mesh3d.py` re-derives every closed form from the preset keys and
requires |err| < 0.5 %, every edge in exactly 2 triangles, positive enclosed volume.

## 3. STL assets (committed, 1.51 MB total incl. sidecars; manifest has sha/solid list)

| file | tris | bytes | Σ volume L | area mm² | watertight |
|---|---|---|---|---|---|
| e46m3_stock_header_primaries.stl | 6 912 | 345 684 | 1.017 | 116 558 | yes |
| e46m3_stock_collector.stl | 256 | 12 884 | 0.438 | 33 140 | yes |
| e46m3_stock_muffler.stl (material only: shell + sleeve + 3 baffles) | 2 072 | 103 684 | 1.119 | 2 242 117 | yes |
| e46m3_stock_system.stl (all 33 solids, both banks) | 20 248 | 1 012 484 | 20.241 | 3 702 786 | yes |

Binary STL, mm, vehicle frame, size = 84 + 50·tris, byte-deterministic; round trip verified
(triangle count, volume to 2·10⁻⁵, unit normals).  The assembly is closed bodies that
**interpenetrate where they must** (h-pipe crossing the bank pipes, siamesed collector
entries) — per-body watertight, no boolean union in Phase 0.  The muffler file is the
structural set; the gas volume is the cavity box minus these solids, from `voxelize`.

## 4. Voxel masks (`voxelize(scene, dx)`; budget = 1.35 · V / dx³, spec §2.2)

| scene | fluid L | 4 mm cells | 4 mm budget | 2 mm cells | 2 mm budget |
|---|---|---|---|---|---|
| muffler module (can + 1.0 m of 60 mm duct) | 43.06 / 44.01 | 672 815 | 0.908 M | 5 501 795 | 7.43 M |
| manifold module (3 primaries + collector + 2×550 mm) | 4.268 / 4.253 | 66 693 | 0.090 M | 531 608 | 0.72 M |
| whole system (33 solids) | 59.97 / 60.81 | 937 088 | 1.265 M | 7 601 187 | 10.26 M |

(fluid L at 4 mm / 2 mm; gross preset volumes 44.83 L and 60.9 L.)  Mask is bool; its sha-256
is in the manifest; rebuild is byte-identical.

## 5. Discrepancies with `branch7_aeroacoustic_cfd_fem.md` (checked, not matched)

1. **Muffler module 44.8 L / 946 k at 4 mm**: the arithmetic is right —
   1.35·44.8 dm³/0.064 cm³ = 945 731 ≈ 946 k — but 44.8 L is the *gross* volume
   (can 42.0 + 1.0 m of 60 mm duct 2.83).  The *fluid* volume the solver actually
   fills is 43.06 L at 4 mm (wall, sleeve and baffles cut away, staircase loss), i.e.
   0.908 M cells, −4 %.  At 2 mm it converges to 44.01 L / 7.43 M (spec 7.6 M).
2. **Manifold module 4.12 L / 87 k**: 4.122 L is reproduced exactly only if the
   collector is counted as a 56 mm tube (0.296 L): 1.019 + 0.296 + 2.807 = 4.122.
   A geometric 3-into-1 must *enter* at `d(1+2/√3) = 79.7 mm` to contain the three
   tangent 37 mm bores, which is 0.438 L → 4.268 L / 90 k cells (+3.5 %).  The spec's
   number is a collector-volume underestimate, not a mesh error.
3. **Whole system 60.9 L**: confirmed — 60.81 L of fluid at 2 mm, 10.26 M budget cells.
4. **Cut-on frequency (gate 2.1)**: the gate quotes f_c = 1.75 kHz for m = 1 in the
   *reduced chamber* 400 x 150 x 175 mm.  Fresh calculation with the code's
   `c = 462.1 m/s` (551 K, gamma = 1.35): (1,0) 1.54 kHz, (0,1) 1.32 kHz, oblique
   (1,1) 2.03 kHz (circular equivalent D 182.8 mm: 1.48 kHz).  1.754 kHz is the
   **(1,1) of the 200 x 175 mm production can** — the rig's own (1,1) is 15 % higher
   (2.03 kHz; 2.07 kHz at gamma = 1.4, c = 471).  Gate 2.1 must be re-based on 2.03 kHz
   (or the rig's 1.32 kHz first transverse mode) before it is used as a pass/fail.
   The can's table in the spec is right: (1,0) 1.16, (0,1) 1.32, (1,1) 1.75 kHz.
5. **STL names**: the spec's Phase 4 files (`e46_underbody_rear.stl`, `e46_muffler_shell.stl`)
   need boolean-cleaned *vehicle* surfaces; Phase 0 gives preset-derived equivalents.
6. Baffles are 1 mm thick, so at dx = 4 mm almost no cell centre falls inside one: the
   mask sees a transparent baffle (a 1-cell wall needs dx <= 1 mm).  Baffle loss must stay
   an impedance BC in Phase 1, as §2.2 already says for the 3 mm perforations.

## 6. What remains for Phase 1 (solver)

* `exhaustsim/cfd3d/`: D3Q19 TRT + WALE kernel over the mask (mask -> wall flags, bounce
  back, sponge from `meta["shape"]`), 1-D<->3-D characteristic interface.
* Gates 1.1-1.4: cut-cell volume (4.268 L, +1 %), 57 mm bore area +-3 % at 4 mm (the spec's
  +-1 % needs dx <= 2 mm), phase error <= 1 %/lambda, evanescent decay, attenuation;
  perforate / packing / cat-monolith Robin BCs (`physics.perforate_specific_impedance`).
* `out/cfd3d/<case>.json`, `sweep.py --cfd3d-dx`, `sim["cfd3d"]["enabled"]` opt-in guard:
  none exists yet; the default path must stay bit-identical (hash test).
* Phase 4 only: boolean-clean underbody / shell STL for FEM and BEM, `assets/README.md`,
  tracked checksums of the STL set.
