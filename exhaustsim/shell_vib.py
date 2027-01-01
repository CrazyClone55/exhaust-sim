"""Vibroacoustic pipe-shell model (Branch 6).

Thin-walled exhaust pipework radiates structure-borne sound when the internal
flow excites the wall.  This module is the host-side post-step that adds that
path to the acoustic network of :mod:`exhaustsim.geometry` /
:mod:`exhaustsim.network`; it is pure numpy, never inside the torch kernel, and
it is switched on by the presence of ``sim.shell`` in the preset (absent =>
nothing in this module is ever called => the legacy path is bit-identical).

Physics contracts, all from
``docs/research/branch6_vibroacoustic_pipe_shell.md`` (Revision 3, 2027-01-01):

    (P-1)   mu   = rho_s h                              mass per area [kg/m2]
    (P-2)   D    = E h^3 / (12 (1 - nu^2))              bending stiffness [N m]
    (P-3)   c_L  = sqrt(E / (rho_s (1 - nu^2)))         plate longitudinal speed
    (P-4)   f_ring = c_L / (2 pi a)                     ring frequency
    (P-5)   f_c  = c_a^2 / (2 pi) sqrt(mu/D)            acoustic coincidence
    (P-6)   f_c,tbl = U_c^2 / (2 pi) sqrt(mu/D)         aero coincidence
    (P-7)   omega_mn^2 = (D/mu)(k_m^2 + k_n^2)^2
                         + c_L^2 k_m^4 / (a^2 (k_m^2 + k_n^2)^2)
            k_m = m pi / L, k_n = n / a, m = 1, 2, ...  n = 0, 1, ...
    (P-9)   Mor = eta n(f) f                            modal overlap factor
    (P-10)  df_3dB = eta f
    (P-11)  T60 = 6.91 / (eta omega) = 1.1 / (eta f)
    (P-12)  H_mn = i omega / (omega_mn^2 - omega^2 + i eta omega_mn omega)
    (P-14)  sigma(f) law, Szechenyi/Maidanik fit
    (P-16)  F_mn = p_hat 2 pi a w_n I_m(k_g)
    (P-17)  S_pp(f) = C p_w,rms^2 s(f/f_p),  f_p = 0.2 U/d
    (P-18)  SEA input power, sub-/super-convective branches
    (P-20)  Pi_rad = rho_a c_a sigma(f) A_s <v^2>          [W]
    (P-21)  p_rms^2(r) = rho_a c_a Pi_rad / (4 pi r^2)     [Pa^2]
            (= (rho_a c_a)^2 sigma A_s <v^2>/(4 pi r^2): one rho_a c_a per
            equation, the first makes power, the second makes Pa^2)
    (P-22)  p_shell(f) = sum_s rho_a c_a sqrt(sigma A_s <|v_s|^2>) / sqrt(4 pi r_s^2)
                         * exp(-i 2 pi f r_s / c_a)
    (P-23)  <|v_s(f)|^2> = sum_mn g_n |H_mn|^2 |F_mn|^2 / (mu A_s)^2,
            g_n = 2 (n = 0), 4 (n >= 1), g_n = A_s / int psi_mn^2 dA

Every number is labelled: [measured] nothing here is measured; [literature]
handbook/source value; [fitted] fitted in the spec; [estimated] a modelling
choice; [spec] a decision of the spec document.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, fields as dc_fields

import numpy as np

from . import physics as ph

# ---------------------------------------------------------------------------
# Ambient / model constants
# ---------------------------------------------------------------------------
C_A = 343.0                     # [literature] ambient speed of sound [m/s]
RHO_A = 1.204                   # [literature] ambient air density [kg/m3]
P_REF2 = 4.0e-10                # [literature] (20 uPa)^2
SIGMA_1 = 0.12                  # [fitted] P-14 sigma at the ring frequency
SIGMA_P = 5.0 / 3.0             # [fitted] P-14a sub-ring slope
SIGMA_CLIP = (1.0e-6, 1.0)      # [spec] P-14 clip
K_TBL = 3.0                     # [literature] p_w,rms / tau_w (Bies&Hansen, Blake 2-4)
CHASE_SLOPE = -0.9              # [literature] Chase overlap-region PSD slope (P-17)
U_C_FRAC = 0.7                  # [literature] convective speed / mean speed
A_X = 0.3                       # [fitted] streamwise correlation length factor (P-18)
STROUHAL_P = 0.2                # [literature] f_p = 0.2 U/d (P-17)
Z_SHELL = 0.30                  # [estimated] m, pipework centreline height above ground
F_CUT_DEFAULT = 12000.0         # [spec] mode truncation frequency
W_N_TABLE = {0: 1.00, 1: 0.25, 2: 0.12, 3: 0.06}   # [fitted] P-16 circumferential weights

# ---------------------------------------------------------------------------
# Built-in materials, spec section 1.3 (Revision 2)
# ---------------------------------------------------------------------------
# h [vendor]/[estimated], E rho nu [literature], eta [literature] (Irvine Table 3:
# welded pipework 0.01-0.02).  One eta per build class: pipes 0.01, cans 0.02;
# no alloy-dependent damping exists (A4/A9).
MATERIALS = {
    "ss304": {
        "grade": "304 stainless, aftermarket tube (default)",
        "h": 1.0e-3, "E": 193.0e9, "rho": 7900.0, "nu": 0.29, "eta": 0.01,
        "cls": "pipe",
        "prov": "h [vendor 16 ga 304]; E,rho,nu [literature]; eta [literature]"},
    "ss304_125": {
        "grade": "304 stainless, 1.25 mm",
        "h": 1.25e-3, "E": 193.0e9, "rho": 7900.0, "nu": 0.29, "eta": 0.01,
        "cls": "pipe",
        "prov": "h [vendor 1.25 mm 304 tube]; rest as ss304"},
    "ss304_15": {
        "grade": "304 stainless, stock pipe gauge",
        "h": 1.5e-3, "E": 193.0e9, "rho": 7900.0, "nu": 0.29, "eta": 0.01,
        "cls": "pipe",
        "prov": "h 1.5 mm [estimated] for a stock system; rest as ss304"},
    "ti": {
        "grade": "CP titanium tube (CP1/CP2)",
        "h": 1.0e-3, "E": 105.0e9, "rho": 4510.0, "nu": 0.35, "eta": 0.01,
        "cls": "pipe",
        "prov": "h 1.0 mm [vendor CP tube]; E,rho,nu [literature CP Ti]; eta [literature]"},
    "ti_thin": {
        "grade": "CP titanium tube, thin end",
        "h": 0.8e-3, "E": 105.0e9, "rho": 4510.0, "nu": 0.35, "eta": 0.01,
        "cls": "pipe",
        "prov": "h 0.8 mm [estimated] below the thinnest catalogue tube; rest as ti"},
    "mild_16ga": {
        "grade": "aluminised mild steel, 16 ga",
        "h": 1.52e-3, "E": 210.0e9, "rho": 7800.0, "nu": 0.31, "eta": 0.01,
        "cls": "pipe",
        "prov": "h 16 ga = 1.52 mm [vendor]; E,rho,nu [literature]; eta [literature]"},
    # Muffler-can shell class (the "stock proxy" row of section 1.3).  Not a
    # selectable pipe id; it is what a cavity section gets unless the preset's
    # pipe_materials block overrides it.  eta 0.02 (build class "can").
    "can": {
        "grade": "409/304 can (stock proxy)",
        "h": 1.0e-3, "E": 200.0e9, "rho": 7700.0, "nu": 0.28, "eta": 0.02,
        "cls": "can",
        "prov": "E 200 GPa, rho 7700, nu 0.28, h 1.0 mm can [estimated] stock proxy; "
                "eta [literature]"},
}
PIPE_IDS = ("ss304", "ss304_125", "ss304_15", "ti", "ti_thin", "mild_16ga")

# pipe_materials group -> the section labels it covers (spec section 1.4)
GROUP_OF = {
    "primary": "main", "collector": "main", "cat": "main", "s1": "main",
    "mf": "main", "h_stub": "main", "h_pipe": "main", "res": "main",
    "mr": "mid_rear", "muf": "muffler", "core": "muffler", "tail": "tailpipe",
}


# ---------------------------------------------------------------------------
# Small geometry / material helpers
# ---------------------------------------------------------------------------
def mean_radius(d: float, h: float) -> float:
    """a = d/2 + h/2  (mean shell radius, spec 2.1) [spec]."""
    return 0.5 * float(d) + 0.5 * float(h)


def wall_props(h, E, rho, nu):
    """(mu, D, c_L) of (P-1), (P-2), (P-3)."""
    h = float(h)
    mu = float(rho) * h
    D = float(E) * h ** 3 / (12.0 * (1.0 - float(nu) ** 2))
    c_L = math.sqrt(float(E) / (float(rho) * (1.0 - float(nu) ** 2)))
    return mu, D, c_L


def ring_frequency(h, E, rho, nu, d) -> float:
    """(P-4) ring frequency f_ring = c_L / (2 pi a) [Hz]."""
    _, _, c_L = wall_props(h, E, rho, nu)
    return c_L / (2.0 * math.pi * mean_radius(d, h))


def coincidence_frequency(h, E, rho, nu, c_a: float = C_A) -> float:
    """(P-5) acoustic coincidence f_c = c_a^2/(2 pi) sqrt(mu/D) [Hz]."""
    mu, D, _ = wall_props(h, E, rho, nu)
    return c_a ** 2 / (2.0 * math.pi) * math.sqrt(mu / D)


def aero_coincidence(h, E, rho, nu, U: float) -> float:
    """(P-6) aerodynamic coincidence f_c,tbl = U_c^2/(2 pi) sqrt(mu/D) [Hz]."""
    mu, D, _ = wall_props(h, E, rho, nu)
    Uc = U_C_FRAC * float(U)
    return Uc ** 2 / (2.0 * math.pi) * math.sqrt(mu / D)


CAN_DIAM_M = 0.10                 # [spec] section d_eq above this is a can shell

# Poisson ratio of the alloys a preset may name in pipe_materials[*].grade
# [literature]; matched on a lower-cased substring, most specific first.
NU_BY_GRADE = (
    ("can", 0.28), ("409", 0.28),
    ("titanium", 0.35), ("cp-ti", 0.35), ("ti", 0.35),
    ("aluminised", 0.31), ("mild", 0.31),
    ("316", 0.29), ("321", 0.29), ("304", 0.29),
)


def nu_from_grade(grade) -> float | None:
    """Poisson ratio implied by a preset's ``grade`` label, or None [literature]."""
    g = str(grade or "").lower()
    for key, nu in NU_BY_GRADE:
        if key in g:
            return nu
    return None


def material_from_sim(sim, sec, ex=None, diam=None) -> dict:
    """Resolve the wall material of section group ``sec`` (spec 1.2 / 1.4) [spec].

    Resolution chain: ``exhaust.pipe_materials[sec]`` (a block with
    ``wall_thickness_mm`` / ``youngs_modulus_gpa`` / ``density`` /
    ``structural_damping`` / ``poisson_ratio``; missing keys fall back to the
    built-in row) -> ``sim.shell.default_material`` -> ``"ss304"``.

    The *build class* is a property of the section, never of the alloy: a
    section with an equivalent diameter above ``CAN_DIAM_M`` (0.1 m, i.e. the
    muffler/resonator cavity) is a **can** shell with the can default loss
    factor eta = 0.02, everything narrower is a **pipe** (eta = 0.01).  With no
    ``pipe_materials`` block the can row of :data:`MATERIALS` is the default for
    can sections and the alloy row for pipes.
    """
    sh = (sim or {}).get("shell") or {}
    base_id = sh.get("default_material", "ss304")
    alloy = dict(MATERIALS.get(base_id, MATERIALS["ss304"]))
    big = (float(diam) > CAN_DIAM_M) if diam is not None else (sec == "muffler")
    # build class: the whole muffler-stage assembly is a "can" shell (eta 0.02),
    # even where an interstage duct is narrow; a cavity section (d > 0.1 m) is a
    # can wherever it sits and defaults to the can row of MATERIALS.
    is_can = big or (sec == "muffler")
    base = dict(MATERIALS["can"]) if big else alloy
    base["cls"] = "can" if is_can else "pipe"
    base["eta"] = float(MATERIALS["can"]["eta"] if is_can else alloy["eta"])
    blk = ((ex or {}).get("pipe_materials") or {}).get(sec)
    if isinstance(blk, dict):
        for k_src, k_dst, scale in (("wall_thickness_mm", "h", 1.0e-3),
                                    ("youngs_modulus_gpa", "E", 1.0e9),
                                    ("density", "rho", 1.0),
                                    ("structural_damping", "eta", 1.0),
                                    ("poisson_ratio", "nu", 1.0)):
            if blk.get(k_src) is not None:
                base[k_dst] = float(blk[k_src]) * scale
        if blk.get("grade"):
            base["grade"] = str(blk["grade"])
            # Poisson ratio is not a preset key (spec 1.4): when the block has no
            # poisson_ratio, take nu from the alloy named in ``grade``
            # [literature]: 304 0.29, CP-Ti 0.35, mild steel 0.31, 409 can 0.28.
            if blk.get("poisson_ratio") is None:
                nu_g = nu_from_grade(base["grade"])
                if nu_g is not None:
                    base["nu"] = nu_g
        base["id"] = f"{sec}:{base.get('grade', '')}"
    else:
        base["id"] = base_id
    if is_can:
        # the can loss factor belongs to the build class, not to the alloy:
        # a pipe_materials block cannot turn a can shell into a low-damping pipe
        base["eta"] = float(sh.get("can_damping", MATERIALS["can"]["eta"]))
        base["id"] = f"can:{base.get('id', '')}"
    return base


def section_group(label: str) -> str:
    """pipe_materials / build-class group of a section label [spec]."""
    lab = (label or "").split("_")[0]
    for k, g in GROUP_OF.items():
        if lab == k or (label or "").startswith(k):
            return g
    return "main"


# ---------------------------------------------------------------------------
# Section descriptor
# ---------------------------------------------------------------------------
@dataclass
class ShellSection:
    """One radiating pipe/can section (spec 3.1)."""
    sec: str = "main"                 # group key: main / mid_rear / muffler / tailpipe
    label: str = "pipe"
    edge: int = 0
    node_a: int = 0
    node_b: int = 0
    a: float = 0.0292                 # mean shell radius [m]
    L: float = 0.35                   # section length [m]
    d: float = 0.057                  # bore diameter [m]
    h: float = 1.0e-3
    E: float = 193.0e9
    rho: float = 7900.0
    nu: float = 0.29
    eta: float = 0.01
    cls: str = "pipe"
    T: float = 800.0                  # section mean gas temperature [K]
    mdot: float = 0.0                 # section mean mass flow [kg/s]
    r_mic: float = 3.5                # distance to the microphone [m]
    side: int = 1
    x_mid: tuple = (0.0, 0.0, Z_SHELL)
    gid: str = "ss304"

    # -- derived -----------------------------------------------------------
    @property
    def A(self) -> float:
        """Radiating shell area A_s = 2 pi a L [m2]."""
        return 2.0 * math.pi * self.a * self.L

    @property
    def mu(self) -> float:
        return self.rho * self.h

    @property
    def D(self) -> float:
        return self.E * self.h ** 3 / (12.0 * (1.0 - self.nu ** 2))

    @property
    def c_L(self) -> float:
        return math.sqrt(self.E / (self.rho * (1.0 - self.nu ** 2)))

    @property
    def f_ring(self) -> float:
        return self.c_L / (2.0 * math.pi * self.a)

    @property
    def f_c(self) -> float:
        return coincidence_frequency(self.h, self.E, self.rho, self.nu)

    @property
    def bc(self) -> float:
        """(C_A^2 sqrt(12))/(2 pi h c_L): the equivalent thin-plate f_c (P-5)."""
        return C_A ** 2 * math.sqrt(12.0) / (2.0 * math.pi * self.h * self.c_L)

    @property
    def rho_g(self) -> float:
        """Gas density at the section mean temperature."""
        return float(ph.density(ph.P_ATM, self.T))

    @property
    def c_g(self) -> float:
        """Gas speed of sound at the section mean temperature."""
        return float(ph.c_sound(self.T, ph.GAMMA))

    @property
    def U(self) -> float:
        """Mean flow speed from mdot, rho and the bore area."""
        if self.mdot <= 0.0 or self.d <= 0.0:
            return 0.0
        A_bore = math.pi * self.d ** 2 / 4.0
        return float(self.mdot) / (self.rho_g * A_bore)

    def as_dict(self) -> dict:
        out = {f.name: getattr(self, f.name) for f in dc_fields(self)}
        out["A"] = self.A
        out["mu"] = self.mu
        out["D"] = self.D
        out["f_ring"] = self.f_ring
        out["f_c"] = self.f_c
        out["U"] = self.U
        out["c_g"] = self.c_g
        out["x_mid"] = tuple(float(v) for v in self.x_mid)
        return out

    @classmethod
    def from_dict(cls, dd) -> "ShellSection":
        names = {f.name for f in dc_fields(cls)}
        kw = {k: v for k, v in dd.items() if k in names}
        return cls(**kw)


# ---------------------------------------------------------------------------
# Modal bank: (P-7), (P-8)
# ---------------------------------------------------------------------------
def _mode_arrays(sec: ShellSection, n_max: int, m_max: int, f_cut: float):
    """Mode arrays (m, n, f) below f_cut for a ShellSection (P-7)."""
    a, L = sec.a, sec.L
    mu, D, c_L = sec.mu, sec.D, sec.c_L
    n = np.arange(0, int(n_max) + 1)[None, :]
    m = np.arange(1, int(m_max) + 1)[:, None]
    km = m * math.pi / L
    kn = n / a
    k2 = km ** 2 + kn ** 2
    w2 = (D / mu) * k2 ** 2 + (c_L ** 2 / a ** 2) * km ** 4 / k2 ** 2
    f = np.sqrt(w2) / (2.0 * math.pi)
    sel = f <= float(f_cut)
    mm = np.broadcast_to(m, f.shape)[sel]
    nn = np.broadcast_to(n, f.shape)[sel]
    return mm.astype(float), nn.astype(int), f[sel]


def w_n(nn):
    """P-16 circumferential weights (0 for n >= 4) [fitted]."""
    nn = np.asarray(nn, int)
    w = np.zeros(nn.shape, float)
    for k, v in W_N_TABLE.items():
        w[nn == k] = v
    return w


def mode_table(sec: ShellSection, n_max: int = 8, m_max: int = 400,
               f_cut: float = F_CUT_DEFAULT) -> dict:
    """Modal bank of a section: (P-7) frequencies + the P-16 weights."""
    mm, nn, f = _mode_arrays(sec, n_max, m_max, f_cut)
    order = np.argsort(f, kind="stable")
    mm, nn, f = mm[order], nn[order], f[order]
    return {"m": mm, "n": nn, "f": f, "w": w_n(nn), "k2": (mm * math.pi / sec.L) ** 2
            + (nn / sec.a) ** 2, "sec": sec}


def modal_count(sec: ShellSection, f1: float, f2: float, n_max: int = 8,
                m_max: int = 400, f_cut: float = F_CUT_DEFAULT) -> int:
    """Number of modes with f1 <= f < f2 (exact count, spec 5.1)."""
    mt = mode_table(sec, n_max=n_max, m_max=m_max, f_cut=f_cut)
    f = mt["f"]
    return int(np.sum((f >= f1) & (f < f2)))


def modal_density(sec: ShellSection, f: float, n_max: int = 8, m_max: int = 400,
                  f_cut: float = F_CUT_DEFAULT, rel: float = 0.4) -> float:
    """n(f) = dN/df [modes per Hz] by a central difference of the count.

    ``rel`` = 40 % of f either side: below f_ring the count is sparse (one or
    two modes per 100 Hz), so n(f) is a local band average, which is what the
    Mor (P-9) check and the flat-plate asymptote comparison need (with this
    window Mor(ss304, 0.35 m pipe, 6 kHz) = 0.26, the Revision 2 value).
    """
    f = float(f)
    df = max(rel * f, 1.0)
    n1 = modal_count(sec, max(f - df, 0.0), f, n_max, m_max, f_cut)
    n2 = modal_count(sec, f, f + df, n_max, m_max, f_cut)
    return (n1 + n2) / (2.0 * df)


def modal_overlap(sec: ShellSection, f: float, **kw) -> float:
    """(P-9) Mor = eta n(f) f."""
    return float(sec.eta) * modal_density(sec, f, **kw) * float(f)


# ---------------------------------------------------------------------------
# Radiation efficiency (P-14), damping (P-10, P-11)
# ---------------------------------------------------------------------------
def sigma(f, f_ring, mode: str = "szechenyi"):
    """Radiation efficiency sigma(f) of a cylinder (P-14), clipped [1e-6, 1].

    ``szechenyi`` (default): sigma1 (f/f_ring)^p below the ring frequency,
    sigma1 + (1 - sigma1)(1 - exp(-(f/f_ring - 1)/0.3)) above it.
    ``maidanik``: sigma ~ f^2 (dipole, f/lambda_c) to coincidence, then the same
    plateau.  Both are [fitted]/[estimated] closures, see spec 2.5.
    """
    f = np.asarray(f, float)
    r = f / float(f_ring)
    p = 2.0 if str(mode).lower().startswith("maid") else SIGMA_P
    sub = SIGMA_1 * r ** p
    sup = SIGMA_1 + (1.0 - SIGMA_1) * (1.0 - np.exp(-(r - 1.0) / 0.3))
    s = np.where(r < 1.0, sub, sup)
    s = np.clip(s, SIGMA_CLIP[0], SIGMA_CLIP[1])
    return s if s.shape else float(s)


def damping_bandwidth(f, eta: float):
    """(P-10) half-power modal bandwidth df = eta f [Hz]."""
    return float(eta) * np.asarray(f, float)


def t60(f, eta: float):
    """(P-11) decay time T60 = 6.91/(eta omega) = 1.1/(eta f) [s]."""
    return 6.909 / (float(eta) * 2.0 * math.pi * np.asarray(f, float))


def thiele_small_ring(sec: ShellSection, f0: float) -> dict:
    """Reporting only: (P-10), (P-11), (P-9) at a frequency f0."""
    t = float(t60(f0, sec.eta))
    return {"f0": float(f0), "t60_s": t, "t60_ms": 1e3 * t,
            "df3db_hz": float(damping_bandwidth(f0, sec.eta)),
            "mor": modal_overlap(sec, f0)}


# ---------------------------------------------------------------------------
# Drive A: internal acoustic pressure, plane wave (P-16, P-22, P-23)
# ---------------------------------------------------------------------------
def _modal_force(sec: ShellSection, mt: dict, freqs, p_hat=1.0, c_g=None):
    """F_mn(f) of (P-16), shape (nmode, nf) complex (p_hat may be (nf,))."""
    f = np.atleast_1d(np.asarray(freqs, float))
    c_g = sec.c_g if c_g is None else float(c_g)
    k = 2.0 * np.pi * f / c_g
    L = sec.L
    am = mt["m"] * math.pi / L                       # (nmode,)
    m = mt["m"]
    # I_m(k) = a_m ((-1)^m e^{i k L} - 1) / (k^2 - a_m^2)      (P-16b)
    den = k[None, :] ** 2 - am[:, None] ** 2
    den = np.where(np.abs(den) < 1e-20, 1e-20, den)
    I_m = am[:, None] * (((-1.0) ** m)[:, None] * np.exp(1j * k[None, :] * L) - 1.0) / den
    ph = np.asarray(p_hat, float)
    if ph.ndim == 0:
        ph = np.full(f.size, float(ph))
    return 2.0 * math.pi * sec.a * mt["w"][:, None] * I_m * ph[None, :]


def radiated_power(sec: ShellSection, v2, s):
    """(P-20) radiated acoustic power Pi_rad = rho_a c_a sigma A_s <v^2> [W]."""
    return RHO_A * C_A * s * sec.A * v2


def far_field_p2(sec: ShellSection, v2, s):
    """(P-21) far-field mean-square pressure p_rms^2 = rho_a c_a Pi_rad/(4 pi r^2) [Pa^2].

    Two factors of rho_a c_a appear and neither is a double count: (P-20) uses
    one to turn <v^2> [m^2/s^2] into radiated power [W], and (P-21) uses the
    second to turn the intensity Pi/(4 pi r^2) [W/m^2] into pressure squared
    through I = p_rms^2/(rho_a c_a).  Net: p^2 = (rho_a c_a)^2 sigma A <v^2>/(4 pi r^2),
    [Pa^2] = [kg^2/(m^2 s^4)].
    """
    return RHO_A * C_A * radiated_power(sec, v2, s) / (4.0 * math.pi * sec.r_mic ** 2)


def modal_velocity_sq(sec: ShellSection, freqs, p_hat, n_max: int = 8, m_max: int = 400,
                      f_cut: float = F_CUT_DEFAULT, mt: dict | None = None,
                      c_g: float | None = None):
    """Spatially averaged <|v(f)|^2> of the wall, (P-12)+(P-16)+(P-22)+(P-23) [m^2/s^2].

    <v^2> = sum_mn g_n |H_mn|^2 |F_mn|^2 / (mu A_s)^2 ,  g_n = 2 (n = 0), 4 (n >= 1)

    g_n = A_s/N_mn is the mode-shape normalisation N_mn = int psi^2 dA:
    A_s/2 for the axisymmetric mode (axial half-sine only) and A_s/4 otherwise
    (axial half-sine x cos n theta), so <v^2> = sum |H|^2 |F|^2/(mu^2 A_s N_mn).
    The sum then obeys the mass law: a uniform wall pressure p_hat returns
    <v^2> -> p_hat^2/(omega mu)^2 above the ring frequency (n = 0, uniform k).
    """
    f = np.atleast_1d(np.asarray(freqs, float))
    if mt is None:
        mt = mode_table(sec, n_max=n_max, m_max=m_max, f_cut=f_cut)
    if mt["f"].size == 0:
        return np.zeros(f.size)
    w = 2.0 * np.pi * f
    wmn = 2.0 * np.pi * mt["f"]
    H = 1j * w[None, :] / (wmn[:, None] ** 2 - w[None, :] ** 2
                           + 1j * sec.eta * wmn[:, None] * w[None, :])     # (P-12)
    F = _modal_force(sec, mt, f, p_hat, c_g=c_g)                           # (P-16)
    sel = mt["w"] > 0.0                    # n >= 4 carries no modal force (P-16)
    H, F, nn = H[sel], F[sel], mt["n"][sel]
    g = np.where(nn == 0, 2.0, 4.0)[:, None]                # A_s / N_mn
    muA = sec.mu * sec.A
    return (g * np.abs(H) ** 2 * np.abs(F) ** 2).sum(axis=0) / muA ** 2


def modal_transfer(sec: ShellSection, freqs, p_hat, n_max: int = 8, m_max: int = 400,
                   f_cut: float = F_CUT_DEFAULT, sigma_mode: str = "szechenyi",
                   mt: dict | None = None, c_g: float | None = None):
    """Tonal far-field pressure of one section, (P-22)+(P-23) [Pa, complex].

    ``p_hat`` is the section-mean internal pressure (scalar or (nf,) array).
    Returns the complex pressure at the microphone including the air-path
    propagation delay exp(-i 2 pi f r_s / c_a); the modulus is
    rho_a c_a sqrt(sigma A_s <|v|^2>) / sqrt(4 pi r_s^2).
    """
    f = np.asarray(freqs, float)
    if mt is None:
        mt = mode_table(sec, n_max=n_max, m_max=m_max, f_cut=f_cut)
    if mt["f"].size == 0:
        return np.zeros(f.size, complex)
    v2 = modal_velocity_sq(sec, f, p_hat, mt=mt, c_g=c_g)                  # (P-23)
    s = sigma(f, sec.f_ring, sigma_mode)
    p2 = far_field_p2(sec, v2, s)                                          # (P-20)+(P-21)
    tau = sec.r_mic / C_A
    phase = np.exp(-1j * 2.0 * np.pi * f * tau)
    return np.sqrt(np.maximum(p2, 0.0)) * phase


# ---------------------------------------------------------------------------
# Drive B: turbulent wall pressure (P-17, P-18, P-20, P-21)
# ---------------------------------------------------------------------------
def tbl_wall_pressure(sec: ShellSection):
    """(p_w,rms, f_p, tau_w, U, Re) of the section's flow (P-17) [Pa, Hz]."""
    U = sec.U
    if U <= 0.0 or sec.d <= 0.0:
        return 0.0, 0.0, 0.0, 0.0, 0.0
    rho = sec.rho_g
    nu_k = float(ph.dynamic_viscosity(sec.T)) / rho
    Re = rho * U * sec.d / max(nu_k, 1e-12)
    f_D = 0.3164 * Re ** -0.25 if Re > 0 else 0.0        # [literature] Blasius
    tau_w = f_D * rho * U * U / 8.0
    p_w = K_TBL * tau_w                                  # [literature] k_TBL = 3
    f_p = STROUHAL_P * U / sec.d
    return p_w, f_p, tau_w, U, Re


def tbl_spectrum_shape(f, f_p, f_max: float = 20000.0):
    """s(q) of (P-17) normalised so that int_0^f_max s df = 1.

    q = f/f_p: q^2 below f_p (large-scale region), q^-0.9 above (Chase overlap).
    """
    f = np.asarray(f, float)
    f_p = max(float(f_p), 1.0)
    q = f / f_p
    s = np.where(q < 1.0, q ** 2, q ** CHASE_SLOPE)
    qmax = f_max / f_p
    integ = f_p / 3.0 + f_p * (qmax ** 0.1 - 1.0) / 0.1
    return s / integ


def tbl_input_power(sec: ShellSection, freqs) -> np.ndarray:
    """SEA input power Pi_in(f) [W/Hz] per unit frequency, (P-17)+(P-18)."""
    f = np.asarray(freqs, float)
    p_w, f_p, tau_w, U, Re = tbl_wall_pressure(sec)
    if U <= 0.0:
        return np.zeros(f.size)
    S_pp = p_w ** 2 * tbl_spectrum_shape(f, f_p)             # (P-17)
    w = 2.0 * np.pi * f
    c_p = (w * np.sqrt(sec.D / sec.mu)) ** 0.5              # (P-19)
    Uc = U_C_FRAC * U
    mu = sec.mu
    A_s = sec.A
    sub = Uc < c_p
    pin_sub = A_s * S_pp / (2.0 * np.pi * f * mu) * (Uc / c_p) ** 3 \
        * (1.0 / 6.0 + (Uc / (2.0 * np.pi * f * A_X)) ** 2)   # (P-18a)
    pin_sup = A_s * S_pp / (np.pi ** 2 * f * mu) * (Uc / c_p)  # (P-18b)
    return np.where(sub, pin_sub, pin_sup)


def tbl_far_field(sec: ShellSection, freqs, sigma_mode: str = "szechenyi") -> np.ndarray:
    """Broadband shell pressure PSD p^2(f) [Pa^2/Hz] at the mic, (P-20)+(P-21).

    <v^2> = Pi_in / (omega eta mu A_s) sets the band level (P-18), the modal
    bank imposes the tonality only through (P-12) in the tonal path.
    """
    f = np.asarray(freqs, float)
    zero = f <= 0.0
    ff = np.where(zero, 1.0, f)                 # DC bin: no power, no 1/w
    Pi = tbl_input_power(sec, ff)
    w = 2.0 * np.pi * ff
    v2 = Pi / (w * sec.eta * sec.mu * sec.A)
    s = sigma(ff, sec.f_ring, sigma_mode)
    p2 = far_field_p2(sec, v2, s)               # one rho_a c_a per (P-20), one per (P-21)
    return np.where(zero, 0.0, p2)


def tbl_far_field_bands(sec_or_list, freqs, bands=None, sigma_mode="szechenyi") -> dict:
    """Band SPL [dB re 20 uPa] of the broadband shell field, one section or a list."""
    f = np.asarray(freqs, float)
    df = float(np.median(np.diff(f))) if f.size > 1 else 1.0
    secs = sec_or_list if isinstance(sec_or_list, (list, tuple)) else [sec_or_list]
    p2 = np.zeros(f.size)
    for s in secs:
        p2 += tbl_far_field(s, f, sigma_mode)
    bands = bands or BANDS
    out = {}
    for k, (lo, hi) in bands.items():
        m = (f >= lo) & (f < hi)
        out[k] = float(10.0 * math.log10(max(float(p2[m].sum() * df), 1e-30) / P_REF2))
    return out


BANDS = {
    "band_0_5_1k": (500.0, 1000.0),
    "band_1_2k": (1000.0, 2000.0),
    "band_2_4k": (2000.0, 4000.0),
    "band_4_8k": (4000.0, 8000.0),
}


# ---------------------------------------------------------------------------
# Building the shell sections from the network (geometry contract 1.5)
# ---------------------------------------------------------------------------
def axial_positions(net, tip_nodes, x_total: float) -> dict:
    """Node index -> axial position from the inlet [m] (spec 1.5).

    Length-weighted shortest path from the tailpipe tip nodes (x = x_total);
    a node that is not reachable through duct edges is left out and later
    clamped to the tail plane.  Parallel branches (muffler cavity, perforated
    core) resolve to the shortest path, i.e. the through-flow chain.
    """
    import heapq

    adj: dict = {}
    for (ia, ib), e in zip(net.edge_index(), net.edges):
        if int(ia) == int(ib):
            continue
        L = max(float(e.length), 0.0)      # zero-length junction edges still connect
        adj.setdefault(ia, []).append((ib, L))
        adj.setdefault(ib, []).append((ia, L))
    dist = {int(t): 0.0 for t in tip_nodes}
    h = [(0.0, int(t)) for t in tip_nodes]
    heapq.heapify(h)
    while h:
        d, i = heapq.heappop(h)
        if d > dist.get(i, float("inf")) + 1e-15:
            continue
        for j, L in adj.get(i, ()):
            nd = d + L
            if nd < dist.get(j, float("inf")) - 1e-15:
                dist[j] = nd
                heapq.heappush(h, (nd, j))
    return {i: float(x_total) - d for i, d in dist.items()}


def shell_sections(params, net, sim, mic, x_nodes=None, x_total: float = 0.0) -> list:
    """Build the ``meta["shells"]`` list of a built network (spec 1.5).

    Called by :func:`exhaustsim.geometry.build_network` only when ``sim.shell``
    is present, so with the branch off nothing here runs.  One entry per
    main-path duct section (parallel cavity branches, the perforated cores and
    the H-pipe stub carry no shell of their own and are skipped) [spec].

    ``mic`` is ``{"d_mic", "y_mic", "z_mic"}`` (geometry's observer geometry) and
    ``x_nodes`` the node positions from :func:`axial_positions` (x from the
    inlet); the microphone sits at ``x_total + d_mic``.
    """
    ex = (params or {}).get("exhaust") or {}
    xs = x_nodes or {}
    d_mic = float(mic.get("d_mic", 1.0))
    y_mic = float(mic.get("y_mic", 0.0))
    z_mic = float(mic.get("z_mic", 0.35))
    x_mic = float(x_total) + d_mic
    out = []
    for i, (e, (ia, ib)) in enumerate(zip(net.edges, net.edge_index())):
        lab = e.label or ""
        if e.kind != "duct" or e.length <= 1e-6:
            continue
        if lab.startswith("h_") or lab.startswith("core") or "perfcav" in lab:
            continue
        if int(ia) == int(ib):
            continue
        grp = section_group(lab)
        d = float(e.diam)
        mat = material_from_sim(sim, grp, ex, diam=d)
        T = 0.5 * (float(e.T_in) + float(e.T_out))
        h = float(mat["h"])
        xa = xs.get(int(ia), x_mic - d_mic)
        xb = xs.get(int(ib), x_mic - d_mic)
        x_mid = 0.5 * (xa + xb)
        r_mic = math.sqrt((x_mic - x_mid) ** 2 + (Z_SHELL - z_mic) ** 2 + y_mic ** 2)
        sec = ShellSection(
            sec=grp, label=lab, edge=i, node_a=int(ia), node_b=int(ib),
            a=mean_radius(d, h), L=float(e.length), d=d, h=h, E=float(mat["E"]),
            rho=float(mat["rho"]), nu=float(mat["nu"]), eta=float(mat["eta"]),
            cls=str(mat.get("cls", "pipe")), T=T, mdot=float(e.mdot),
            r_mic=float(r_mic), side=1,
            x_mid=(float(x_mid), 0.0, Z_SHELL), gid=str(mat.get("id", "")))
        out.append(sec.as_dict())
    return out


def column(tail: dict, P: np.ndarray, freqs, sim: dict):
    """Shell transfer column for :func:`network.compute_response` (spec 3.4).

    ``tail`` is a shell entry of the network's ``tails`` list, ``P`` the solved
    node pressures (nf, n_node, n_src).  Returns (nf, n_src) complex.

    Only the *tonal* drive (P-16..P-23) goes through ``H`` (the broadband TBL
    drive is delivered per band by :func:`tbl_far_field_bands`, in
    :mod:`exhaustsim.audio`).  With ``sim.shell.tonal`` false (the Revision 2
    default) the column is zero, i.e. the air path is untouched.
    """
    f = np.asarray(freqs, float)
    ns = P.shape[2]
    sh = (sim or {}).get("shell") or {}
    if not sh.get("tonal", False):
        return np.zeros((f.size, ns), complex)
    sd = tail.get("shell") or {}
    sec = ShellSection.from_dict(sd)
    mt = mode_table(sec, n_max=int(sh.get("n_max", 8)), m_max=int(sh.get("m_max", 400)))
    p_a = P[:, sec.node_a, :]
    p_b = P[:, sec.node_b, :]
    p_hat = 0.5 * (p_a + p_b)
    mode = sh.get("sigma_mode", "szechenyi")
    out = np.zeros((f.size, ns), complex)
    for k in range(ns):
        out[:, k] = modal_transfer(sec, f, p_hat[:, k], sigma_mode=mode, mt=mt)
    return out


# ---------------------------------------------------------------------------
# Reporting API (spec 3.1, 5.2)
# ---------------------------------------------------------------------------
def _order_grid(f_max: float = 8000.0, df: float = 25.0) -> np.ndarray:
    return np.arange(df, f_max + 0.5 * df, df)


def shell_band_levels(params, op, freqs=None, bands=None, sigma_mode=None) -> dict:
    """Shell-only band SPL [dB re 20 uPa] of a preset at one operating point.

    Independent of ``gains_db`` and of the air path (spec 4.4): the numbers are
    the broadband (TBL) shell field of all sections, power-summed at the mic.
    """
    from . import geometry as geom

    sim = (params or {}).get("sim", {}) or {}
    sh = sim.get("shell") or {}
    net, src_nodes, tails, meta = geom.build_network(params, op, mode="sym")
    secs = [ShellSection.from_dict(d) for d in meta.get("shells", [])]
    f = _order_grid() if freqs is None else np.asarray(freqs, float)
    if f.size < 2:
        f = _order_grid()
    df = float(np.median(np.diff(f)))
    mode = sigma_mode or sh.get("sigma_mode", "szechenyi")
    p2 = np.zeros(f.size)
    per = []
    m48 = (f >= 4000.0) & (f < 8000.0)
    loud, lmost = None, -1e30
    for i, s in enumerate(secs):
        q2 = tbl_far_field(s, f, mode)
        p2 += q2
        lv = float(10.0 * math.log10(max(float(q2[m48].sum() * df), 1e-30) / P_REF2))
        per.append({"label": s.label, "sec": s.sec, "band_4_8k": lv})
        if lv > lmost:
            loud, lmost = s, lv
    per.sort(key=lambda r: -r["band_4_8k"])
    out = {}
    for k, (lo, hi) in (bands or BANDS).items():
        m = (f >= lo) & (f < hi)
        out[k] = float(10.0 * math.log10(max(float(p2[m].sum() * df), 1e-30) / P_REF2))
    s0 = loud if loud is not None else ShellSection()
    f0 = 4000.0
    out.update({
        "sections": per,
        "sigma_4k": float(sigma(f0, s0.f_ring, mode)),
        "t60_4k_ms": float(1e3 * t60(f0, s0.eta)),
        "mor_4_8k": float(modal_overlap(s0, 6000.0)),
        "f_ring_hz": float(s0.f_ring),
        "f_c_hz": float(s0.f_c),
        "mu": float(s0.mu),
        "U_max": float(max((s.U for s in secs), default=0.0)),
        "gains_db": float(sh.get("gains_db", 0.0)),
    })
    return out


def op_from_params(params, rpm: float, load: float):
    """OpPoint at one steady operating point (same construction as sweep)."""
    from . import geometry as geom
    from .sweep import bank_source, engine_from_dict
    sim = (params or {}).get("sim", {}) or {}
    eng = engine_from_dict(params["engine"])
    src = bank_source(eng, float(rpm), float(load))
    return geom.OpPoint(rpm=float(rpm), load=float(load), mdot_bank=src["mdot_bank"],
                        T_port=src["T_port"], T_amb=float(sim.get("T_amb_K", ph.T_AMB)),
                        L_cool=geom.cooling_length(sim, src["mdot_bank"]),
                        wall_frac=float(sim.get("T_wall_frac", 0.0)))


def preset_shell_report(params, rpm: float, load: float, freqs=None) -> dict:
    """``analyze --shell`` payload: shell band levels + per-section breakdown."""
    return shell_band_levels(params, op_from_params(params, rpm, load), freqs)


# ---------------------------------------------------------------------------
# Audio delivery of the broadband shell field (spec 3.6)
# ---------------------------------------------------------------------------
SHELL_NOISE_SEED_OFFSET = 1_000_003   # [spec] own RNG stream for the shell noise
SHELL_NOISE_WIN = 4096                # [estimated] same WOLA frame as noise.flow_noise


def flow_noise_shell(fd, params, fs: int = 48000, seed: int = 7,
                     n_samp: int | None = None) -> np.ndarray:
    """Rendered shell-borne broadband noise [Pa] for a schedule (spec 3.6).

    The four shell bands of the TBL drive are synthesised as shaped noise with
    the model's own spectral shape (``tbl_far_field`` summed over sections at
    the reference operating point, normalised per band) and the per-band level
    interpolated over the schedule from a few ``preset_shell_report`` knots.
    Its own RNG stream (``seed + SHELL_NOISE_SEED_OFFSET``) keeps every
    ``sim.shell``-off render bit-identical, and because it is additive the air
    noise of :func:`exhaustsim.noise.flow_noise` is untouched.
    """
    from . import geometry as geom

    n_samp = int(n_samp if n_samp is not None else
                 round(float(fd.t[-1]) * fs) + 1)
    sim = (params or {}).get("sim", {}) or {}
    if not (sim.get("shell") is not None) or n_samp <= 0:
        return np.zeros(max(n_samp, 0))

    # --- operating-point knots: up to 8 frames of the schedule --------------
    rp = np.asarray(fd.rpm, float)
    ld = np.asarray(fd.load, float)
    nk = min(8, rp.size)
    idx = np.unique(np.linspace(0, rp.size - 1, nk).round().astype(int))
    tk = np.asarray(fd.t, float)[idx]
    bands = sorted(BANDS.values())
    lv_k = np.zeros((len(idx), len(bands)))
    ref_secs, ref_mdot = None, -1.0
    for j, i in enumerate(idx):
        op = op_from_params(params, float(rp[i]), float(ld[i]))
        _, _, _, meta = geom.build_network(params, op, mode="sym")
        secs = [ShellSection.from_dict(d) for d in meta.get("shells", [])]
        fg = _order_grid()
        p2 = np.zeros(fg.size)
        for s in secs:
            p2 += tbl_far_field(s, fg)
        for b, (lo, hi) in enumerate(bands):
            m = (fg >= lo) & (fg < hi)
            lv_k[j, b] = float(p2[m].sum() * 25.0)          # Pa^2
        if ref_secs is None or float(op.mdot_bank) > float(ref_mdot):
            ref_secs, ref_mdot = secs, float(op.mdot_bank)

    # --- spectral shape per band, from the loudest knot's sections ----------
    win, hop = SHELL_NOISE_WIN, SHELL_NOISE_WIN // 2
    w = np.hanning(win)
    freqs = np.fft.rfftfreq(win, 1.0 / fs)
    two_sided = 1.0 + (freqs > 0.0)                        # rfft weight
    ref = np.zeros(freqs.size)
    for s in (ref_secs or []):
        ref += tbl_far_field(s, freqs)
    shapes = []
    for lo, hi in bands:
        q = np.where((freqs >= lo) & (freqs < hi), ref, 0.0)
        q = q * two_sided
        integ = float(np.sum(q) * (freqs[1] - freqs[0])) if freqs.size > 1 else 0.0
        shapes.append(q / integ if integ > 0 else q)
    shapes = np.asarray(shapes)                            # (nb, nf) 1/Hz

    # --- per-frame band power ----------------------------------------------
    nfr = 1 + (n_samp + win) // hop
    t_fr = (np.arange(nfr) * hop + win / 2) / fs
    lv_fr = np.empty((nfr, len(bands)))
    for b in range(len(bands)):
        lv_fr[:, b] = np.interp(t_fr, tk, lv_k[:, b])

    rng = np.random.default_rng(int(seed) + SHELL_NOISE_SEED_OFFSET)
    x = rng.standard_normal(n_samp + 2 * win + hop)
    out = np.zeros(len(x))
    wsum = np.zeros(len(x))
    for k in range(nfr):
        s0 = k * hop
        X = np.fft.rfft(x[s0:s0 + win] * w)
        P = lv_fr[k] @ shapes                             # Pa^2/Hz
        X *= np.sqrt(np.maximum(P * two_sided, 0.0)) / np.sqrt(2.0)
        y = np.fft.irfft(X, win) * w
        out[s0:s0 + win] += y
        wsum[s0:s0 + win] += w ** 2
    out = out[win:win + n_samp] / np.maximum(wsum[win:win + n_samp], 1e-6)

    # --- calibrate the block RMS to the modelled band power ----------------
    tgt = np.sqrt(np.sum(lv_fr, axis=1))                   # Pa rms per frame
    blk = max(int(0.15 * fs), 512)
    while blk > 512 and n_samp // blk < 3:
        blk //= 2
    nb = max(1, n_samp // blk)
    rms_act = np.sqrt(np.mean(out[: nb * blk].reshape(nb, blk) ** 2, axis=1))
    t_blk = (np.arange(nb) + 0.5) * blk / fs
    rms_tgt = np.interp(t_blk, t_fr, tgt)
    ratio = np.ones(nb)
    ok = (rms_act > 0) & (rms_tgt > 0)
    ratio[ok] = rms_tgt[ok] / rms_act[ok]
    gain = np.interp(np.arange(n_samp) / fs, t_blk, ratio, left=ratio[0],
                     right=ratio[-1])
    return out * gain
