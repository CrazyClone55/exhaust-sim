"""Analytic invariants of the exhaust solver (exhaustsim).

Every test names the physical / mathematical invariant it checks and cites the
closed form it is compared against.  Nothing in exhaustsim/ is modified: the
tests drive the public API, and where no 2-port API exists for a standalone
element the element is built from network.Edge / AcousticNetwork.

Conventions (from exhaustsim/physics.py): SI units, phasors are *peak*
amplitudes with e^{+j w t}.
"""
from __future__ import annotations

import json
import math
import pathlib
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pytest

from exhaustsim import audio, geometry, noise, physics as ph, source, sweep
from exhaustsim.network import (
    AcousticNetwork,
    Edge,
    compute_response,
    edge_admittance,
    edge_transfer_matrix,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]
P_REF = 2e-5


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def _tail_factor(freqs, diam, r):
    """Far-field monopole factor used by compute_response (p_tail = p_node*fac)."""
    c_amb = float(ph.c_sound(ph.T_AMB, ph.GAMMA))
    rho_amb = float(ph.density(ph.P_ATM, ph.T_AMB))
    w = 2 * np.pi * np.asarray(freqs, float)
    k = w / c_amb
    S = np.pi * diam ** 2 / 4.0
    R, X = ph.radiation_impedance_norm(freqs, diam, c_amb)
    Yrad = (S / (rho_amb * c_amb)) / (R + 1j * X)
    return 1j * w * rho_amb / (4 * np.pi) * Yrad * np.exp(-1j * k * r) / r, Yrad


def _chamber_network(L_ch, d_duct, d_ch, gap=0.05):
    """Standalone duct -> chamber -> duct network with a matched termination."""
    net = AcousticNetwork()
    net.add(Edge(a="in", b="c1", length=gap, diam=d_duct, T_in=293.15,
                 T_out=293.15, nseg=1))
    net.add(Edge(a="c1", b="c2", length=L_ch, diam=d_ch, T_in=293.15,
                 T_out=293.15, nseg=1))
    net.add(Edge(a="c2", b="out", length=gap, diam=d_duct, T_in=293.15,
                 T_out=293.15, nseg=1))
    # A zero-length Edge with R_ac = Z0 = rho*c/S is a pure resistance equal to
    # the duct characteristic impedance, i.e. an exact anechoic termination
    # (reflection coefficient (R_ac - Z0)/(R_ac + Z0) = 0).
    c = float(ph.c_sound(293.15, ph.GAMMA))
    rho = float(ph.density(ph.P_ATM, 293.15))
    S = np.pi * d_duct ** 2 / 4.0
    Z0 = rho * c / S
    net.add(Edge(a="out", b="gnd", length=0.0, diam=d_duct, R_ac=Z0))
    return net, Z0


# ---------------------------------------------------------------------------
# Invariant 1 -- duct 2-port transfer matrix
# ---------------------------------------------------------------------------
def test_invariant1_duct_transfer_matrix_det_unity_and_reciprocity():
    """Uniform duct 2-port: det M = 1 and A = D (reciprocity) at zero flow.

    [p_a, U_a] = M [p_b, U_b],  M = [[A, B], [C, A]],
    det M = exp(i (k+ - k-) L).  With no mean flow the viscous/thermal
    attenuation -i*alpha enters k+ and k- identically, so it cancels from
    k+ - k- and det M = 1 exactly, lossy or lossless.  A = D is the
    reciprocity (self-reciprocal) condition for a two-port in (p, U).
    """
    f = np.array([50.0, 200.0, 700.0, 1500.0, 3000.0])
    for loss_a in (0.0, 1.5):
        e = Edge(a="a", b="b", length=0.35, diam=0.04, T_in=600.0, T_out=600.0,
                 mdot=0.0, loss_a=loss_a, nseg=1)
        M = edge_transfer_matrix(e, f)
        det = M[:, 0, 0] * M[:, 1, 1] - M[:, 0, 1] * M[:, 1, 0]
        assert np.allclose(det, 1.0, rtol=0.0, atol=1e-12), (
            f"det M != 1 for loss_a={loss_a}: max dev {np.max(np.abs(det - 1)):.3e}")
        assert np.allclose(M[:, 0, 0], M[:, 1, 1], rtol=1e-12, atol=0.0), (
            "duct 2-port is not reciprocal (A != D)")

    # multi-segment edge with a temperature gradient, still zero flow
    e = Edge(a="a", b="b", length=0.35, diam=0.04, T_in=900.0, T_out=500.0,
             mdot=0.0, loss_a=0.2, nseg=6)
    M = edge_transfer_matrix(e, f)
    det = M[:, 0, 0] * M[:, 1, 1] - M[:, 0, 1] * M[:, 1, 0]
    assert np.allclose(det, 1.0, rtol=0.0, atol=1e-11), (
        f"segmented duct det != 1: {np.max(np.abs(det - 1)):.3e}")

    # lossless eigenvalues of a single uniform segment are the two wave factors
    e = Edge(a="a", b="b", length=0.5, diam=0.05, T_in=500.0, T_out=500.0,
             mdot=0.0, loss_a=0.0, nseg=1)
    M = edge_transfer_matrix(e, f)
    c = float(ph.c_sound(500.0, ph.GAMMA))
    k = 2 * np.pi * f / c
    for i, fi in enumerate(f):
        ev = np.linalg.eigvals(M[i])
        ref = np.array([np.exp(1j * k[i] * 0.5), np.exp(-1j * k[i] * 0.5)])
        # pick the pairing closest to the analytic pair
        err = min(np.max(np.abs(ev - ref)), np.max(np.abs(ev - ref[::-1])))
        assert err < 5e-2, f"eigenvalues at {fi} Hz: {ev} vs {ref}"


def test_invariant1_det_with_mean_flow_follows_convected_wavenumber_split():
    """With mean flow det M = exp(i (k+ - k- )L) (unit modulus, NOT unity).

    k+ = w/(c+u), k- = w/(c-u).  The convected 1-D system
    d/dx [p; U] = K [p; U] has tr K = i (k- - k+), so
    det M = exp(tr K L) = exp(i (k- - k+) L).  Because k+ != k- the with-flow
    2-port is not reciprocal, so det M = 1 does NOT hold with flow; the
    correct analytic statement is |det M| = 1 and the phase above.  The two
    eigenvalues of M are the wave factors exp(+i k+ L) and exp(-i k- L).
    """
    f = np.array([100.0, 500.0, 1500.0, 2500.0])
    T = 700.0
    d = 0.05
    L = 0.4
    mdot = 0.12
    e = Edge(a="a", b="b", length=L, diam=d, T_in=T, T_out=T, mdot=mdot,
             loss_a=0.0, nseg=1)
    M = edge_transfer_matrix(e, f)

    S = np.pi * d * d / 4.0
    c = float(ph.c_sound(T, ph.GAMMA))
    rho = float(ph.density(ph.P_ATM, T))
    u = mdot / (rho * S)
    w = 2 * np.pi * f
    kp = w / (c + u)
    km = w / (c - u)
    M_flow = u / c

    det = M[:, 0, 0] * M[:, 1, 1] - M[:, 0, 1] * M[:, 1, 0]
    det_pred = np.exp(1j * (kp - km) * L)
    assert np.allclose(np.abs(det), 1.0, atol=1e-12), (
        f"|det M| != 1 with flow: {np.abs(det)}")
    assert np.allclose(det, det_pred, rtol=1e-12, atol=1e-12), (
        f"det M != exp(i(k+-k-)L): got {det} expected {det_pred} "
        f"(M={M_flow:.3f})")
    # sanity: the split really is nonzero at this Mach number
    assert np.max(np.abs(det - 1.0)) > 1e-3, (
        "test point has no flow effect; det == 1 anyway")

    # eigenvalues carry the Kirchhoff attenuation -i*alpha as well
    alpha = np.asarray(ph.alpha_viscothermal(f, T, d), float)
    for i, fi in enumerate(f):
        ev = np.linalg.eigvals(M[i])
        ref = np.array([np.exp(1j * (kp[i] - 1j * alpha[i]) * L),
                        np.exp(-1j * (km[i] - 1j * alpha[i]) * L)])
        err = min(np.max(np.abs(ev - ref)), np.max(np.abs(ev - ref[::-1])))
        assert err < 1e-12, f"eigenvalues at {fi} Hz: {ev} vs {ref}"


# ---------------------------------------------------------------------------
# Invariant 2 -- expansion chamber transmission loss
# ---------------------------------------------------------------------------
def test_invariant2_expansion_chamber_tl_closed_form_from_element_matrices():
    """Lossless simple expansion chamber TL = 10 log10(1 + 0.25 (m - 1/m)^2 sin^2 kL).

    Chamber of length L, area ratio m = S2/S1 between ducts of area S1 and
    characteristic impedance Z1 = rho c / S1; anechoic (reflection-free)
    terminations on both sides.  For the 2-port [A B; C D] of the whole
    element chain, the anechoid-terminated transmission loss is
        TL = 10 log10( |A + B/Z1 + C*Z1 + D|^2 / 4 ).
    The standalone chamber is built from network.Edge transfer matrices, which
    is the highest 2-port level the package exposes.
    """
    f = np.linspace(20.0, 2000.0, 400)
    d1, d2, L = 0.05, 0.10, 0.5
    m = (d2 / d1) ** 2
    c = float(ph.c_sound(293.15, ph.GAMMA))
    rho = float(ph.density(ph.P_ATM, 293.15))
    Z1 = rho * c / (np.pi * d1 ** 2 / 4.0)

    net, _ = _chamber_network(L, d1, d2)
    # only the three acoustic ducts: drop the matched termination edge
    M = np.zeros((f.size, 2, 2), complex)
    M[:, 0, 0] = 1.0
    M[:, 1, 1] = 1.0
    for e in net.edges[:3]:
        M = M @ edge_transfer_matrix(e, f)
    TL = 10 * np.log10(0.25 * np.abs(M[:, 0, 0] + M[:, 0, 1] / Z1
                                      + M[:, 1, 0] * Z1 + M[:, 1, 1]) ** 2)
    kL = 2 * np.pi * f / c * L
    TL_ref = 10 * np.log10(1.0 + 0.25 * (m - 1.0 / m) ** 2 * np.sin(kL) ** 2)
    err = np.max(np.abs(TL - TL_ref))
    assert err < 0.5, (
        f"expansion-chamber TL deviates from the closed form by {err:.3f} dB "
        f"(m={m:.2f}, L={L} m, band 20-2000 Hz)")


def test_invariant2_expansion_chamber_tl_through_full_network_solve():
    """Same TL, but through compute_response: the assembled nodal network.

    A zero-length Edge with R_ac = Z0 is a matched anechoic load at the outlet
    node; the inlet node is driven with a unit volume-velocity source.  Then
    in = p_in = p_inc + p_ref with U = (p_inc - p_ref)/Z0 = 1, i.e.
    p_inc = (p_in + Z0)/2, and TL = 20 log10 |p_inc / p_out| must reproduce
    10 log10(1 + 0.25 (m - 1/m)^2 sin^2 kL) within 0.5 dB.
    """
    f = np.linspace(20.0, 2000.0, 120)
    d1, d2, L = 0.05, 0.10, 0.5
    m = (d2 / d1) ** 2
    c = float(ph.c_sound(293.15, ph.GAMMA))
    net, Z0 = _chamber_network(L, d1, d2)
    tails = [
        {"node": net.node_index["in"], "diam": d1, "r": 1.0, "rad": False},
        {"node": net.node_index["out"], "diam": d1, "r": 1.0, "rad": False},
    ]
    H = compute_response(net, f, [net.node_index["in"]], tails, grounded=["gnd"])
    fac, _ = _tail_factor(f, d1, 1.0)
    p_in = H[:, 0, 0] / fac
    p_out = H[:, 0, 1] / fac
    p_inc = 0.5 * (p_in + Z0)
    TL = 20 * np.log10(np.abs(p_inc / p_out))
    kL = 2 * np.pi * f / c * L
    TL_ref = 10 * np.log10(1.0 + 0.25 * (m - 1.0 / m) ** 2 * np.sin(kL) ** 2)
    err = np.max(np.abs(TL - TL_ref))
    assert err < 0.5, (
        f"network-solved expansion-chamber TL deviates from the closed form by "
        f"{err:.2f} dB; at f={f[np.argmax(np.abs(TL - TL_ref))]:.0f} Hz "
        f"got {TL[np.argmax(np.abs(TL - TL_ref))]:.2f} dB, expected "
        f"{TL_ref[np.argmax(np.abs(TL - TL_ref))]:.2f} dB")


# ---------------------------------------------------------------------------
# Invariant 3 -- passivity and reciprocity
# ---------------------------------------------------------------------------
def test_invariant3_edge_admittance_is_reciprocal_and_passive(preset, eng):
    """Every passive duct edge: Y = Y^T and Re(p^H Y p) >= 0 for all p.

    edge_admittance documents [U_a; U_b] = Y [p_a; p_b] with U positive
    *leaving* the nodes.  With that convention:
      reciprocity (zero flow)  <=> Y symmetric, Y_01 = Y_10;
      passivity               <=> Hermitian part (Y + Y^H)/2 >= 0, i.e. the
                                  absorbed power 0.5 Re(p^H Y p) never goes
                                  negative (no element may produce gain).
    Checked on every duct edge of the stock preset at zero flow, so the
    balance is exact (no convective power flux terms).
    """
    src = source.bank_source(eng, 6000.0, 1.0)
    op = geometry.OpPoint(rpm=6000.0, load=1.0, mdot_bank=0.0,
                          T_port=src["T_port"], T_amb=ph.T_AMB, L_cool=4.0)
    net, _, _, _ = geometry.build_network(preset, op, mode="sym")
    f = np.array([100.0, 500.0, 1000.0, 2500.0])

    worst_recip = 0.0
    worst_eig = 0.0
    bad = []
    for e in net.edges:
        Ye = edge_admittance(e, f)
        scale = np.abs(Ye).max()
        for i in range(f.size):
            asym = np.abs(Ye[i, 0, 1] - Ye[i, 1, 0]) / scale
            ev = np.linalg.eigvalsh(0.5 * (Ye[i] + Ye[i].conj().T))
            worst_recip = max(worst_recip, asym)
            worst_eig = min(worst_eig, ev.min() / scale)
            if asym > 1e-9 or ev.min() < -1e-9 * scale:
                bad.append((e.label or f"R_ac={e.R_ac:.3g}", float(f[i]),
                            asym, ev.min() / scale))
    assert not bad, (
        f"passive edge admittances violate reciprocity/passivity on "
        f"{len(bad)} edge-frequency pairs; worst asymmetry {worst_recip:.3e}, "
        f"most negative Hermitian eigenvalue {worst_eig:.3e} (relative); "
        f"examples: {bad[:4]}")


def test_invariant3_reciprocity_between_source_and_tail_node(preset, eng):
    """Zero-flow two-port reciprocity: p_t/s_U == p_s/t_U.

    With mdot = 0 the whole network (ducts plus the symmetric radiation
    admittance) is reciprocal, so the transfer admittance is symmetric and
    the transfer from the source node s to the observation node t equals the
    transfer from t to s.  Both responses are read through compute_response
    using ghost tails (rad=False) at the same observer distance, so the
    monopole factors cancel.
    """
    src = source.bank_source(eng, 6000.0, 1.0)
    op = geometry.OpPoint(rpm=6000.0, load=1.0, mdot_bank=0.0,
                          T_port=src["T_port"], T_amb=ph.T_AMB, L_cool=4.0)
    net, src_nodes, tails, meta = geometry.build_network(preset, op, mode="sym")
    s = src_nodes[0]
    t = tails[0]["node"]
    f = np.array([100.0, 400.0, 900.0, 2000.0, 4000.0])
    tail_t = {"node": t, "diam": 0.06, "r": 1.0, "rad": False}
    tail_s = {"node": s, "diam": 0.06, "r": 1.0, "rad": False}
    H_st = compute_response(net, f, [s], [tail_t], grounded=meta["grounded"])[:, 0, 0]
    H_ts = compute_response(net, f, [t], [tail_s], grounded=meta["grounded"])[:, 0, 0]
    scale = float(max(np.abs(H_st).max(), np.abs(H_ts).max()))
    assert np.allclose(H_st, H_ts, rtol=1e-9, atol=1e-9 * scale), (
        "two-port between source node and radiation node is not reciprocal: "
        f"ratio {np.abs(H_st / H_ts)}")


def test_invariant3_network_power_balance_no_passive_gain(preset, eng):
    """Passivity at the terminals, zero flow: 0 <= P_rad <= P_in, |H| finite.

    A unit (peak) volume-velocity source at the source node delivers
    P_in = 0.5 Re(p_src conj(U)), with U = 1.  The only sinks are the
    radiating tails, each absorbing P_rad,j = 0.5 |p_j|^2 Re(Y_rad,j).
    A passive network must satisfy 0 <= sum(P_rad) <= P_in at every frequency:
    acoustic power cannot be created (Re(p^H Y p) >= 0 on the assembled Y).

    Checked at mdot = 0: with mean flow the conserved quantity is the
    convective acoustic energy flux, not 0.5 Re(p U*), so a moving medium can
    legitimately show Re(p U*) < 0 at a port.  With flow only finiteness of H
    is asserted.
    """
    src = source.bank_source(eng, 6000.0, 1.0)
    f = np.array([200.0, 800.0, 1500.0, 3000.0])
    for mode in ("sym", "anti"):
        for flow in (False, True):
            mdot = src["mdot_bank"] if flow else 0.0
            op = geometry.OpPoint(rpm=6000.0, load=1.0, mdot_bank=mdot,
                                  T_port=src["T_port"], T_amb=ph.T_AMB,
                                  L_cool=4.0)
            net, src_nodes, tails, meta = geometry.build_network(preset, op, mode=mode)
            ghost = {"node": src_nodes[0], "diam": 0.06, "r": 1.0, "rad": False}
            H = compute_response(net, f, [src_nodes[0]], [ghost] + list(tails),
                                 grounded=meta["grounded"])
            assert np.all(np.isfinite(H)), f"non-finite response mode={mode} flow={flow}"
            if flow:
                continue
            fac_s, _ = _tail_factor(f, 0.06, 1.0)
            p_src = H[:, 0, 0] / fac_s
            P_in = 0.5 * np.real(p_src)
            P_rad = np.zeros_like(P_in)
            for j, t in enumerate(tails):
                fac_j, Yrad_j = _tail_factor(f, t["diam"], t["r"])
                p_j = H[:, 0, j + 1] / fac_j
                if t.get("rad", True):
                    P_rad += 0.5 * np.abs(p_j) ** 2 * np.real(Yrad_j)
            ok = (P_in >= -1e-9 * np.maximum(np.abs(P_in), 1.0)) & (
                P_rad <= P_in + 1e-9 * np.maximum(np.abs(P_in), 1.0))
            assert np.all(ok), (
                f"mode={mode}: passive network creates power at zero flow; "
                f"P_in={P_in}, P_rad={P_rad}, P_in-P_rad={P_in - P_rad}")


# ---------------------------------------------------------------------------
# Invariant 4 -- Fourier bookkeeping of the exhaust source
# ---------------------------------------------------------------------------
def test_invariant4_bank_source_harmonics_vanish_off_multiples_of_three(eng):
    """Even-firing 6-cylinder bank: U[n] = 0 unless 3 | n, and U[0] = 0.

    A bank holds three cylinders firing 720/3 = 240 deg apart, so its
    spectrum is U_single[n] * sum_k exp(-i 2 pi n tdc_k / 720) and the sum
    is a geometric series that vanishes unless n is a multiple of 3.
    bank_source returns the *single-cylinder* coefficient array U_single plus
    the bank's firing TDC list; the bank sum below is the source actually
    injected into the network.  The DC term must be dropped explicitly.
    """
    src = source.bank_source(eng, 6000.0, 1.0)
    U = src["U_single"]
    tdc = src["tdc_deg"]
    assert U[0] == 0.0, f"U[0] (DC) must be exactly zero, got {U[0]}"
    assert sorted(round(t, 6) for t in tdc) == [0.0, 240.0, 480.0], (
        f"bank firing TDCs are not evenly spaced by 240 deg: {tdc}")

    n = np.arange(U.size)
    bank = U * sum(np.exp(-1j * 2 * np.pi * n * t / 720.0) for t in tdc)
    ref = np.max(np.abs(U))
    off = np.array([k for k in range(1, U.size) if k % 3 != 0])
    worst = np.max(np.abs(bank[off])) / ref
    assert worst < 1e-12, (
        f"bank spectrum does not vanish off multiples of 3: worst |U|/max|U| "
        f"= {worst:.3e} at n={off[np.argmax(np.abs(bank[off]))]}")
    # and the multiples of 3 are actually present (not an all-zero array)
    assert np.max(np.abs(bank[3::3])) > 0.05 * ref, "bank has no 3rd-harmonic content"


# ---------------------------------------------------------------------------
# Invariant 5 -- mass conservation
# ---------------------------------------------------------------------------
def test_invariant5_mass_conservation_bank_flow_and_ode_integral(eng):
    """mdot_bank = mass_cycle * n_cyl_bank * rpm/120 and mass_cycle = int mdot dt.

    One 720 deg cycle per two revolutions, so a bank of 3 cylinders passes
    mass_cycle * 3 * (rpm/120) kg/s.  The ODE result mass_cycle must equal
    the time integral of the port mass flow, int mdot(phi) dphi / omega over
    the exhaust event (trapezoid, to integration accuracy), and the net flow
    must be the difference of the outward and backflow components.
    """
    for rpm in (1500.0, 4500.0, 7800.0):
        src = source.bank_source(eng, rpm, 1.0)
        pulse = src["pulse"]
        pred = pulse["mass_cycle"] * 3 * (rpm / 120.0)
        rel = abs(src["mdot_bank"] - pred) / max(abs(pred), 1e-30)
        assert rel < 1e-9, (
            f"mdot_bank {src['mdot_bank']:.12g} != mass_cycle*3*rpm/120 "
            f"{pred:.12g} at {rpm} rpm (rel {rel:.2e})")

        phi = pulse["phi"]
        mdot = pulse["mdot"]
        omega = rpm * 2 * math.pi / 60.0
        integral = float(np.trapezoid(mdot, np.radians(phi)) / omega)
        rel_int = abs(integral - pulse["mass_cycle"]) / pulse["mass_cycle"]
        assert rel_int < 1e-5, (
            f"int mdot dt = {integral:.9e} vs mass_cycle = "
            f"{pulse['mass_cycle']:.9e} at {rpm} rpm (rel {rel_int:.2e})")
        assert np.allclose(mdot, pulse["mdot_out"] - pulse["mdot_in"],
                           atol=1e-15, rtol=0), (
            "net port flow != outward - backflow")
        assert pulse["mass_cycle"] > 0.0


# ---------------------------------------------------------------------------
# Invariant 6 -- A-weighting
# ---------------------------------------------------------------------------
def test_invariant6_a_weight_anchor_points():
    """IEC 61672 A-weighting: 0 dB at 1 kHz, -19.1 dB at 100 Hz, -inf at DC.

    A(f) = 20 log10( 12194^2 f^4 / ((f^2+20.6^2) sqrt((f^2+107.7^2)(f^2+737.9^2))
    (f^2+12194^2)) ) + 2.  Reference points: A(1000) = 0 dB, A(100) = -19.1 dB.
    """
    a1000 = float(audio.a_weight(1000.0))
    a100 = float(audio.a_weight(100.0))
    assert abs(a1000) < 0.01, f"A(1 kHz) = {a1000:.4f} dB, expected 0"
    assert abs(a100 - (-19.1)) <= 0.2, f"A(100 Hz) = {a100:.3f} dB, expected -19.1"
    assert float(audio.a_weight(0.0)) < -100.0, (
        f"A(0) = {float(audio.a_weight(0.0))} dB, expected -inf-ish")
    # +2 dB normalisation: A must be symmetric about 1 kHz in the standard sense
    assert float(audio.a_weight(1.0)) < -30.0


def test_invariant6_a_weight_shape_peaks_near_2p5k_then_falls():
    """A-weighting is NOT monotonic above 1 kHz: it peaks near 2.5 kHz (+1.3 dB).

    The standard A curve rises from 0 dB at 1 kHz to its maximum of about
    +1.27 dB at 2.5 kHz, then falls monotonically to -infinity.  (The invariant
    "monotonic above 1 kHz" is false for the IEC curve; the code follows the
    standard.)  Monotonic decrease is asserted from 4 kHz upward.
    """
    f_peak = np.geomspace(1000.0, 8000.0, 200)
    a = np.array([float(audio.a_weight(x)) for x in f_peak])
    assert a.max() > 0.5, f"no A-weighting peak above 1 kHz (max {a.max():.2f} dB)"
    assert abs(f_peak[np.argmax(a)] - 2500.0) < 600.0, (
        f"A-weighting peak at {f_peak[np.argmax(a)]:.0f} Hz, expected ~2.5 kHz")
    f_hi = np.geomspace(4000.0, 20000.0, 200)
    a_hi = np.array([float(audio.a_weight(x)) for x in f_hi])
    assert np.all(np.diff(a_hi) < 0.0), (
        "A-weighting is not monotonically decreasing above 4 kHz: "
        f"max step {np.max(np.diff(a_hi)):.3e} dB at "
        f"{f_hi[np.argmax(np.diff(a_hi))]:.0f} Hz")


# ---------------------------------------------------------------------------
# Invariant 7 -- SPL definitions and scaling
# ---------------------------------------------------------------------------
def test_invariant7_spl_scaling_and_textbook_value():
    """spl = 20 log10(rms/p_ref), p_ref = 20 uPa; 2x amplitude = +6.02 dB.

    A sine of peak amplitude p has rms p/sqrt(2), so a 1 Pa-peak sine is
    94 - 3.01 = 90.97 dB SPL; peak sqrt(2)*20 uPa is 0 dB SPL.
    """
    fs = 48000
    t = np.arange(fs) / fs
    s = np.sin(2 * np.pi * 1000.0 * t)
    assert abs(audio.spl(2.0 * s) - audio.spl(s) - 20 * math.log10(2.0)) < 1e-9, (
        f"doubling amplitude changed SPL by "
        f"{audio.spl(2.0*s) - audio.spl(s):.6f} dB, expected {20*math.log10(2):.6f}")
    assert abs(audio.spl(s) - 90.969) < 0.01, (
        f"1 Pa-peak 1 kHz sine: SPL {audio.spl(s):.4f} dB, textbook 90.969 dB")
    assert abs(audio.spl(np.sqrt(2.0) * P_REF * s)) < 1e-6, (
        f"rms = p_ref must give 0 dB, got {audio.spl(np.sqrt(2.0)*P_REF*s)}")
    assert audio.spl(np.zeros(64)) < -100.0


# ---------------------------------------------------------------------------
# Invariant 8 -- determinism and cache invariance
# ---------------------------------------------------------------------------
def test_invariant8_frame_transfer_determinism_and_cache_invariance(preset, eng):
    """_frame_transfer is a pure function of (rpm, load): bit-identical, cache-neutral.

    The memo dict only stores results keyed on (rpm, load); a cold call, a
    second call, a call served from the cache, a call after a shorter n_max
    was cached, and a call with a longer n_max all have to be bit-identical.
    """
    rpm, load = 6000.0, 1.0
    A1 = sweep._frame_transfer(preset, eng, rpm, load, 24, {})
    A2 = sweep._frame_transfer(preset, eng, rpm, load, 24, {})
    assert np.array_equal(A1, A2), "two cold calls differ"
    assert np.all(np.isfinite(A1)), "non-finite transfer values"

    cache = {}
    sweep._frame_transfer(preset, eng, rpm, load, 6, cache)      # short first
    A3 = sweep._frame_transfer(preset, eng, rpm, load, 24, cache)
    assert np.array_equal(A1, A3), "cached/short-cache result differs"
    A4 = sweep._frame_transfer(preset, eng, rpm, load, 12, cache)
    assert np.array_equal(A1[:13], A4), "cached longer n_max prefix differs"
    A5 = sweep._frame_transfer(preset, eng, rpm, load, 24, cache)
    assert np.array_equal(A1, A5), "warm-cache recompute differs"
    assert A1.shape == (25,) and A1[0] == 0.0


# ---------------------------------------------------------------------------
# Invariant 9 -- JS / Python parity
# ---------------------------------------------------------------------------
def test_invariant9_js_python_parity():
    """The JS CORE block and the Python solver agree (tests/test_js_parity.py).

    The parity script is a standalone program that exits non-zero on a
    mismatch; it is invoked as a subprocess (see conftest.py: it is excluded
    from pytest collection for that reason).
    """
    if shutil.which("node") is None:
        pytest.skip("node is not installed")
    script = ROOT / "tests" / "test_js_parity.py"
    proc = subprocess.run([sys.executable, str(script)], cwd=str(ROOT),
                          capture_output=True, text=True, timeout=900)
    assert proc.returncode == 0, (
        "JS/Python parity mismatch:\n" + proc.stdout[-2000:] + "\n"
        + proc.stderr[-2000:])


# ---------------------------------------------------------------------------
# Invariant 10 -- preset sanity and output guards
# ---------------------------------------------------------------------------
def _walk(d, path=""):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from _walk(v, f"{path}.{k}" if path else k)
    elif isinstance(d, list):
        for i, v in enumerate(d):
            yield from _walk(v, f"{path}[{i}]")
    else:
        yield path, d


def test_invariant10_preset_geometry_and_temperature_profile(preset, eng):
    """Every duct length / diameter > 0 and the gas temperature falls monotonically.

    T(x) = T_amb + (T_port - T_amb) exp(-x/L_cool) is strictly decreasing for
    T_port > T_amb; each network edge inherits T_in = T(x_a) >= T_out = T(x_b).
    """
    keys = {"L", "primary_L", "collector_L", "d", "primary_d", "collector_d",
            "body_d", "inlet_d", "outlet_d", "tip_d", "width", "height",
            "d_eq", "core_d"}
    bad = []
    for path, v in _walk(preset["exhaust"]):
        if path.split(".")[-1].split("[")[0] in keys:
            if not isinstance(v, (int, float)) or not np.isfinite(v) or v <= 0:
                bad.append((path, v))
    assert not bad, f"non-positive / non-finite exhaust dimensions: {bad}"

    op = geometry.OpPoint(rpm=6000.0, load=1.0, mdot_bank=0.1, T_port=1000.0,
                          T_amb=ph.T_AMB, L_cool=4.0)
    x = np.linspace(0.0, 6.0, 400)
    T = np.array([op.T(float(xi)) for xi in x])
    assert np.all(np.diff(T) < 0.0), (
        f"temperature profile not monotonically decreasing; max step "
        f"{np.max(np.diff(T)):.3e} K at x={x[np.argmax(np.diff(T))]:.2f} m")
    assert T[0] > T[-1] > op.T_amb

    net, _, _, _ = geometry.build_network(preset, op, mode="sym")
    for e in net.edges:
        assert e.T_in >= e.T_out - 1e-9, (
            f"edge {e.label!r}: T_in {e.T_in} < T_out {e.T_out}")
        assert e.T_out >= op.T_amb - 1e-9
        assert e.diam > 0.0 and (e.length >= 0.0)


def test_invariant10_sweep_outputs_finite_and_wav_peak_bounded(preset, eng):
    """Short sweep renders without NaN and the exported WAV never exceeds 1.0.

    No sweep output (harmonic amplitudes, mean flow, port temperature, the
    synthesized signal or the broadband noise) may contain NaN/inf, and the
    16-bit WAV written by audio.write_wav must have |sample| <= 1.0.
    """
    import soundfile as sf

    params = json.loads(json.dumps(preset))
    fd = sweep.render(params, [{"dur": 0.3, "rpm": (1500.0, 6000.0), "load": 1.0}],
                      fs=48000, frame_dt=0.05, verbose=False)
    assert np.all(np.isfinite(fd.A)), "NaN/inf in harmonic amplitudes"
    assert np.all(np.isfinite(fd.mdot_bank)) and np.all(fd.mdot_bank > 0)
    assert np.all(np.isfinite(fd.T_port)) and np.all(fd.T_port > 0)
    assert fd.A.shape[1] > 1 and np.any(fd.A[:, 1:] != 0.0), "sweep is all zeros"

    x = sweep.synthesize(fd, fs=48000, f_max=7000.0, verbose=False)
    assert np.all(np.isfinite(x)) and np.max(np.abs(x)) > 0.0
    nz, st = noise.flow_noise(fd, params, fs=48000)
    assert np.all(np.isfinite(nz)), "NaN/inf in broadband noise"

    out = pathlib.Path(tempfile.mkdtemp()) / "sweep.wav"
    audio.write_wav(str(out), x + nz, fs=48000)
    y, sr = sf.read(str(out))
    assert sr == 48000
    assert np.all(np.isfinite(y))
    assert float(np.max(np.abs(y))) <= 1.0, (
        f"WAV peak {np.max(np.abs(y)):.4f} > 1.0")
