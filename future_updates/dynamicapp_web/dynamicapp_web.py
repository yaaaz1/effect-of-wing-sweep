"""
dynamicapp_web.py
Interactive Swept-Wing Aeroelasticity Web Application (Streamlit Port of dynamicapp.m v5)

Features:
- Exact v5 solver parity with dynamicapp.m & dynamicapp_py.py:
  - Fixed planform-mass inertia matrix A = m * s * A_shape
  - 12-point Gauss-Legendre quadrature over u in [0, 1]
  - 2-DoF, 3-DoF, and 4-DoF assumed mode shapes
  - Smooth eigenvalue tracking via scipy.optimize.linear_sum_assignment
  - NaN divergence jump masking for clean V-g curves
  - Linear interpolation for V_div and V_flu, undamped noise guard
    (f > 0.1 Hz, tol_damp = 1e-6 %), and post-divergence flutter rejection
- Opens directly at Step 2 (2-DoF, Unsteady Mthetadot = -1.2, 2D 2*pi, z = 1%)
- Automatic Light/Dark theme detection with seamless dark-mode SVG plots
- 5-Tab Web Interface:
  1. Critical Speeds vs Sweep
  2. Frequency vs Speed (V-f)
  3. Damping Ratio vs Speed (V-g)
  4. Assumptions & Trade-offs (boxed cards with light-blue ACTIVE highlights)
  5. Formulas & Matrices (crisp native LaTeX cards + 2-page A4 vector PDF + .tex)
- Cached solver (@st.cache_data) for instant tab/slider/color/legend updates
- Browser download buttons for single plots, 2-page A4 PDF, .tex, .txt,
  Export All (ZIP), and Batch Export All 4 Steps (ZIP)

Run locally:
  pip install -r requirements.txt
  streamlit run dynamicapp_web.py

Deploy free from GitHub:
  Connect your GitHub repository on https://share.streamlit.io and select
  this file as the main module.
"""

from __future__ import annotations

import html
import io
import re
import threading
import zipfile
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import linear_sum_assignment

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle

from PIL import Image
import streamlit as st

ICON_PATH = Path(__file__).parent / "logo.png"

# Thread lock for Matplotlib's non-thread-safe mathtext/SVG parser
_MPL_LOCK = threading.Lock()


def is_dark_theme() -> bool:
    """Automatically detect whether the user's active Streamlit UI theme is dark."""
    try:
        theme = getattr(st.context, "theme", None)
        if theme is not None:
            t_type = getattr(theme, "type", None) or (
                theme.get("type") if isinstance(theme, dict) else None
            )
            if t_type:
                return str(t_type).lower() == "dark"
    except Exception:
        pass
    try:
        base = st.get_option("theme.base")
        if base:
            return str(base).lower() == "dark"
    except Exception:
        pass
    return False


# ==============================================================================
# 1. PAGE CONFIG & ADAPTIVE LIGHT/DARK STYLING
# ==============================================================================
st.set_page_config(
    page_title="Aeroelasticity dynamicapp",
    page_icon=Image.open(ICON_PATH) if ICON_PATH.exists() else "✈️",
    layout="wide",
    initial_sidebar_state="expanded",
)


def inject_theme_css(dark: bool) -> None:
    """Apply matching light or dark CSS for custom banners, assumption cards, and pills."""
    if dark:
        css = """
        <style>
            .block-container { padding-top: 1.4rem; padding-bottom: 2rem; }
            .svg-plot-container {
                width: 100%;
                user-select: none;
                -webkit-user-select: none;
                -webkit-user-drag: none;
            }
            .svg-plot-container svg {
                width: 100%;
                height: auto;
                display: block;
            }
            .active-banner {
                background: linear-gradient(135deg, #172554 0%, #1c2230 100%);
                border: 1px solid #3b82f6;
                border-left: 5px solid #60a5fa;
                border-radius: 8px;
                padding: 12px 16px;
                margin-bottom: 14px;
                color: #f1f5f9;
                font-size: 0.94rem;
                line-height: 1.5;
            }
            .assumption-card {
                background: #1c1c1f;
                border: 1px solid #323238;
                border-radius: 8px;
                margin-bottom: 10px;
                overflow: hidden;
            }
            .assumption-card.active {
                background: #13223a;
                border: 2px solid #3b82f6;
                box-shadow: 0 2px 8px rgba(59, 130, 246, 0.22);
            }
            .assumption-hdr {
                background: #252529;
                color: #e4e4e7;
                padding: 8px 14px;
                font-weight: 700;
                display: flex;
                justify-content: space-between;
                align-items: center;
                gap: 10px;
            }
            .assumption-card.active .assumption-hdr {
                background: #1e3a8a;
                color: #eff6ff;
            }
            .badge-active {
                background: #3b82f6;
                color: #ffffff;
                font-size: 0.75rem;
                font-weight: 700;
                padding: 2px 9px;
                border-radius: 999px;
                letter-spacing: 0.04em;
                white-space: nowrap;
            }
            .badge-alt {
                background: #323238;
                color: #d4d4d8;
                font-size: 0.74rem;
                font-weight: 600;
                padding: 2px 9px;
                border-radius: 999px;
                white-space: nowrap;
            }
            .assumption-body {
                padding: 10px 14px;
                color: #e4e4e7;
                font-size: 0.93rem;
                line-height: 1.48;
            }
            .assumption-row { margin-bottom: 5px; }
            .lbl-eff { color: #38bdf8; font-weight: 700; }
            .lbl-pro { color: #4ade80; font-weight: 700; }
            .lbl-con { color: #f87171; font-weight: 700; }
            .formula-card-title {
                color: #93c5fd;
                font-weight: 700;
                font-size: 1.05rem;
                margin-bottom: 0.25rem;
            }
            .formula-note {
                color: #a1a1aa;
                font-size: 0.88rem;
                margin-top: 0.3rem;
            }
            .reg-pill {
                background: #252529;
                border: 1px solid #38383f;
                border-radius: 6px;
                padding: 6px 8px;
                font-size: 0.80rem;
                color: #e4e4e7;
                margin-bottom: 8px;
            }
        </style>
        """
    else:
        css = """
        <style>
            .block-container { padding-top: 1.4rem; padding-bottom: 2rem; }
            .svg-plot-container {
                width: 100%;
                user-select: none;
                -webkit-user-select: none;
                -webkit-user-drag: none;
            }
            .svg-plot-container svg {
                width: 100%;
                height: auto;
                display: block;
            }
            .active-banner {
                background: linear-gradient(135deg, #eef5ff 0%, #f8fbff 100%);
                border: 1px solid #bfdbfe;
                border-left: 5px solid #1d4ed8;
                border-radius: 8px;
                padding: 12px 16px;
                margin-bottom: 14px;
                color: #0f2a5e;
                font-size: 0.94rem;
                line-height: 1.5;
            }
            .assumption-card {
                background: #ffffff;
                border: 1px solid #cbd5e1;
                border-radius: 8px;
                margin-bottom: 10px;
                overflow: hidden;
                box-shadow: 0 1px 2px rgba(15, 23, 42, 0.04);
            }
            .assumption-card.active {
                background: #f0f7ff;
                border: 2px solid #2563eb;
                box-shadow: 0 2px 6px rgba(37, 99, 235, 0.10);
            }
            .assumption-hdr {
                background: #eef2f6;
                color: #1e293b;
                padding: 8px 14px;
                font-weight: 700;
                display: flex;
                justify-content: space-between;
                align-items: center;
                gap: 10px;
            }
            .assumption-card.active .assumption-hdr {
                background: #d8e9ff;
                color: #0b2d6b;
            }
            .badge-active {
                background: #1d4ed8;
                color: #ffffff;
                font-size: 0.75rem;
                font-weight: 700;
                padding: 2px 9px;
                border-radius: 999px;
                letter-spacing: 0.04em;
                white-space: nowrap;
            }
            .badge-alt {
                background: #e2e8f0;
                color: #475569;
                font-size: 0.74rem;
                font-weight: 600;
                padding: 2px 9px;
                border-radius: 999px;
                white-space: nowrap;
            }
            .assumption-body {
                padding: 10px 14px;
                color: #0f172a;
                font-size: 0.93rem;
                line-height: 1.48;
            }
            .assumption-row { margin-bottom: 5px; }
            .lbl-eff { color: #0369a1; font-weight: 700; }
            .lbl-pro { color: #15803d; font-weight: 700; }
            .lbl-con { color: #b91c1c; font-weight: 700; }
            .formula-card-title {
                color: #0f387a;
                font-weight: 700;
                font-size: 1.05rem;
                margin-bottom: 0.25rem;
            }
            .formula-note {
                color: #334155;
                font-size: 0.88rem;
                margin-top: 0.3rem;
            }
            .reg-pill {
                background: #f1f5f9;
                border: 1px solid #cbd5e1;
                border-radius: 6px;
                padding: 6px 8px;
                font-size: 0.80rem;
                color: #334155;
                margin-bottom: 8px;
            }
        </style>
        """
    st.markdown(css, unsafe_allow_html=True)


# ==============================================================================
# 2. STATIC CATALOG & CONSTANTS
# ==============================================================================
REG_PRESETS = {
    "2211346 (d1=6, d2=4, d3=3)": "2211346",
    "2210267 (d1=7, d2=6, d3=2)": "2210267",
    "2179511 (d1=1, d2=1, d3=5)": "2179511",
    "2181163 (d1=3, d2=6, d3=1)": "2181163",
    "Custom Registration Number...": "Custom",
}

AERO_DAMP_OPTS = {
    1: "None (B = 0)",
    2: "Quasi-steady (Mthetadot = 0)",
    3: "Unsteady (Mthetadot = -1.2)",
}
LIFT_OPTS = {
    1: "2D Theoretical (2*pi)",
    2: "3D Finite Wing (a_w)",
}
STRUCT_OPTS = {
    1: "None (z = 0%)",
    2: "Proportional (z = 1%)",
}
SPAN_OPTS = {
    1: "Projected span (s = 7.5 m)",
    2: "Structural span (s0 = 7.5 m)",
}
SWEEP_B_OPTS = {
    1: "Yes (Consistent swept B)",
    2: "No (Straight-wing B with s0)",
}
SHAPE_OPTS = {
    1: "2-DoF (u^2 bend, u twist)",
    2: "3-DoF (+u^3 bend, u twist)",
    3: "4-DoF (+u^3 bend, +u^2 twist)",
}

REFINEMENT_PRESETS = {
    1: dict(aero_damp=2, lift=1, struct=2, span=1, sweep_b=1, shape=1),
    2: dict(aero_damp=3, lift=1, struct=2, span=1, sweep_b=1, shape=1),
    3: dict(aero_damp=3, lift=1, struct=2, span=1, sweep_b=1, shape=2),
    4: dict(aero_damp=3, lift=2, struct=2, span=1, sweep_b=1, shape=2),
}

TRADEOFF_CATALOG = [
    (
        "1. Aero Damping",
        "None (B = 0)",
        "Overestimates V_flu (no aero damping; flutter only from circulatory stiffness, ~78 m/s at Lambda = 0 vs ~69 m/s with unsteady B); no effect on V_div.",
        "Purely academic undamped check.",
        "Unphysical in real airflow.",
    ),
    (
        "1. Aero Damping",
        "Quasi-steady (Mthetadot = 0)",
        "Underestimates V_flu (missing wake-lag pitch damping); no effect on V_div.",
        "Simplest velocity-proportional damping.",
        "Omits dominant unsteady pitch damping.",
    ),
    (
        "1. Aero Damping",
        "Unsteady (Mthetadot = -1.2) [Recommended]",
        "Realistic strip-theory V_flu; no effect on V_div.",
        "Captures unsteady pitch-rate damping while keeping B speed-independent.",
        "Ignores reduced-frequency k = omega*c/(2V) dependence.",
    ),
    (
        "2. Lift-Curve Slope",
        "2D Theoretical (2*pi)",
        "Underestimates (conservative) both V_div and V_flu by overpredicting lift.",
        "Matches Wright & Cooper Ch. 10 and prog4.m.",
        "Neglects 3D finite-wing tip relief.",
    ),
    (
        "2. Lift-Curve Slope",
        "3D Finite Wing (a_w) [Finer Aero]",
        "Raises both V_div and V_flu (less conservative than 2*pi).",
        "Accounts for finite aspect ratio (AR = 7.5) tip relief.",
        "Still applies a uniform spanwise a_w instead of true 3D spanwise loading.",
    ),
    (
        "3. Struct. Damping",
        "None (z = 0%)",
        "Underestimates (conservative) V_flu; no effect on V_div.",
        "Conservative lower bound; keeps weak 2-DoF +/-20 deg flutter visible.",
        "Real wings have ~1% structural/joint damping.",
    ),
    (
        "3. Struct. Damping",
        "Proportional (z = 1%) [Recommended]",
        "Raises V_flu (less conservative) and suppresses weak humps; no effect on V_div.",
        "Realistic structural damping; used across all refinement steps & prog4.m.",
        "Rayleigh fit (alpha*A + beta*E) is calibrated only to the first two wind-off modes.",
    ),
    (
        "4. Span Constant",
        "Projected s = 7.5 m (s0 = s/cos Lambda) [Recommended]",
        "Lower V_div and V_flu at high |Lambda| due to longer, softer beam s0.",
        "Keeps planform area S = 2sc and AR constant across sweep; matches prog2-prog4.",
        "Structural beam length changes with sweep.",
    ),
    (
        "4. Span Constant",
        "Structural s0 = 7.5 m (s = s0*cos Lambda)",
        "Overestimates V_div at high |Lambda| (prevents structural softening); slightly lowers V_flu.",
        "Keeps structural beam identical.",
        "Shrinks wing area S and AR as cos(Lambda).",
    ),
    (
        "5. Sweep Terms in B",
        "Consistent swept B (cos^3 Lambda) [Recommended]",
        "Lower (more conservative) V_flu at high |Lambda|; no effect on V_div.",
        "Applies exact Section 7.4 swept-strip kinematics and V_n = V*cos(Lambda) consistently with C_aero.",
        "Predicts ~4-6% lower V_flu than NACA 1014 s-prefactor (prog4.m).",
    ),
    (
        "5. Sweep Terms in B",
        "Straight-wing B with s0",
        "Overestimates V_flu at high |Lambda|; no effect on V_div.",
        "Direct copy of unswept Eq. 10.14.",
        "Inconsistent with swept C_aero kinematics.",
    ),
    (
        "6. Mode Shapes",
        "2-DoF (u^2 bend, u twist)",
        "Overestimates V_flu (misses straight-wing flutter completely because u^2 over-stiffens bending by 27%, inverting f_bend > f_tors).",
        "Simplest textbook baseline.",
        "Masks primary bending-torsion flutter.",
    ),
    (
        "6. Mode Shapes",
        "3-DoF (u^2 + u^3 bend, u twist) [Recommended]",
        "Restores f_bend < f_tors and captures V_flu across all sweep angles; converges within <= 0.81% of u^4 bending.",
        "Physically accurate and well-converged.",
        "Linear twist u is slightly stiffer than u + u^2.",
    ),
    (
        "6. Mode Shapes",
        "4-DoF (+u^3 bend, +u^2 twist)",
        "Lowers both V_div and V_flu further by softening torsion.",
        "Higher-order twist sensitivity check.",
        "3-DoF already captures the main physics; quadratic twist can over-soften without higher-order validation.",
    ),
    (
        "7. Mass Matrix A",
        "Fixed on s [Definitive v5]",
        "Zero effect on V_div; < 1% shift in V_flu vs. s0-mass.",
        "Keeps semi-wing mass constant (m s c = 1500 kg; full wing 3000 kg) over fixed planform area S = 2sc.",
        "Assumes mass per unit beam length scales with cos(Lambda) rather than staying constant.",
    ),
]


# ==============================================================================
# 3. AEROELASTIC SOLVER (EXACT PORT OF dynamicapp.m v5)
# ==============================================================================
class AeroelasticSolver:
    """Core v5 swept-wing binary/multi-DoF aeroelasticity engine."""

    def __init__(self, reg_text: str = "2211346"):
        self.s_ref = 7.5
        self.c = 2.0
        self.m = 100.0
        self.rho = 1.225
        self.velstart = 1.0
        self.velend = 250.0
        self.velinc = 0.1
        self.lam_deg = np.arange(-30, 31, 5, dtype=float)

        # 12-point Gauss-Legendre quadrature on u in [0, 1]
        xi, wi = leggauss(12)
        self.u_gl = (xi + 1.0) / 2.0
        self.w_gl = wi / 2.0

        self.set_registration(reg_text)

    def set_registration(self, reg_text: str):
        digits = "".join(ch for ch in str(reg_text).strip() if ch.isdigit())
        if len(digits) < 3:
            digits = "2211346"
        self.reg_str = digits
        self.d1 = int(digits[-1])
        self.d2 = int(digits[-2])
        self.d3 = int(digits[-3])

        self.xcm = 0.5 * self.c
        self.xf = (0.400 + 0.015 * self.d1) * self.c
        self.e = self.xf / self.c - 0.25
        self.xA = self.e * self.c
        self.GJ = (0.75 + 0.06 * self.d2) * 2.0e6
        self.EI = (0.75 + 0.06 * self.d3) * 6.0e7

    def compute_system_matrices(self, lam_deg: float, cfg: dict) -> dict:
        aero_damp_opt = cfg["aero_damp"]
        lift_opt = cfg["lift"]
        struct_opt = cfg["struct"]
        span_opt = cfg["span"]
        sweep_b_opt = cfg["sweep_b"]
        shape_opt = cfg["shape"]

        if aero_damp_opt == 1:
            aero_damp_on, m_thetadot = 0, 0.0
        elif aero_damp_opt == 2:
            aero_damp_on, m_thetadot = 1, 0.0
        else:
            aero_damp_on, m_thetadot = 1, -1.2

        z1 = z2 = 0.0 if struct_opt == 1 else 0.01

        if shape_opt == 1:
            nb, nt = 1, 1
        elif shape_opt == 2:
            nb, nt = 2, 1
        else:
            nb, nt = 2, 2
        ndof = nb + nt

        pb = np.arange(2, nb + 2, dtype=float)[:, None]
        pt = np.arange(1, nt + 1, dtype=float)[:, None]

        lam = np.deg2rad(lam_deg)
        cL, sL = np.cos(lam), np.sin(lam)

        if span_opt == 1:
            s = self.s_ref
            s0 = s / cL
        else:
            s0 = self.s_ref
            s = s0 * cL

        a1 = 2.0 * np.pi
        ar = 2.0 * s / self.c
        a = a1 if lift_opt == 1 else a1 / (1.0 + a1 / (np.pi * ar))

        c, m, xf, xA = self.c, self.m, self.xf, self.xA
        u = self.u_gl[None, :]
        w = self.w_gl[None, :]

        r = xA * sL / s0
        b = u ** pb
        db = pb * (u ** (pb - 1.0)) / s0
        dbb = pb * (pb - 1.0) * (u ** (pb - 2.0)) / (s0 ** 2)
        t = u ** pt
        dt = pt * (u ** (pt - 1.0)) / s0

        # Structural inertia matrix A (fixed planform mass on s)
        A = np.zeros((ndof, ndof), dtype=float)
        A[:nb, :nb] = c * (b * w) @ b.T
        A[:nb, nb:] = (c**2 / 2.0 - c * xf) * (b * w) @ t.T
        A[nb:, :nb] = A[:nb, nb:].T
        A[nb:, nb:] = (c**3 / 3.0 - xf * c**2 + xf**2 * c) * (t * w) @ t.T
        A = m * s * A

        # Structural stiffness matrix E (beam span s0)
        E = np.zeros((ndof, ndof), dtype=float)
        E[:nb, :nb] = self.EI * s0 * (dbb * w) @ dbb.T
        E[nb:, nb:] = self.GJ * s0 * (dt * w) @ dt.T

        # Proportional Rayleigh structural damping D = alpha*A + beta*E
        if z1 == 0.0 and z2 == 0.0:
            alpha = beta = 0.0
        else:
            omega2 = np.sort(np.real(np.linalg.eigvals(np.linalg.solve(A, E))))
            w1 = np.sqrt(max(omega2[0], 0.0))
            w2 = np.sqrt(max(omega2[1], 0.0))
            alpha = 2.0 * w1 * w2 * (-z2 * w1 + z1 * w2) / (w2**2 - w1**2)
            beta = 2.0 * (z2 * w2 - z1 * w1) / (w2**2 - w1**2)
        D = alpha * A + beta * E

        # Aerodynamic stiffness matrix C_aero
        Hb = (u - r) ** pb
        Ht = -xA * cL * ((u - r) ** pt)
        H = np.vstack([Hb, Ht])
        T = np.vstack([db * sL, t * cL])
        C_aero = 0.5 * c * a * cL * s0 * (H * w) @ T.T

        # Aerodynamic damping matrix B
        if sweep_b_opt == 1:
            G, cf = H, cL
        else:
            G, cf = np.vstack([b, -xA * t]), 1.0
        B = np.zeros((ndof, ndof), dtype=float)
        B[:, :nb] = 0.5 * c * a * cf * s0 * (G * w) @ b.T
        B[nb:, nb:] = (-c**3 * s0 * (cf**3) * m_thetadot / 8.0) * (t * w) @ t.T

        return dict(
            A=A, E=E, D=D, C_aero=C_aero, B=B,
            aero_damp_on=aero_damp_on, ndof=ndof, nb=nb, nt=nt, a=a, AR=ar,
        )

    def run(self, cfg: dict) -> dict:
        vel = np.arange(self.velstart, self.velend + 1e-9, self.velinc)
        nV = len(vel)
        nL = len(self.lam_deg)

        s0_info = self.compute_system_matrices(self.lam_deg[0], cfg)
        ndof = s0_info["ndof"]
        n_states = 2 * ndof

        Vdiv = np.full(nL, np.nan)
        Vflu = np.full(nL, np.nan)
        tol_damp = 1e-6
        freq_all = np.full((n_states, nV, nL), np.nan)
        damp_all = np.full((n_states, nV, nL), np.nan)
        rho = self.rho

        for iL, lam_d in enumerate(self.lam_deg):
            S = self.compute_system_matrices(lam_d, cfg)
            A, E, D = S["A"], S["E"], S["D"]
            C_aero, B = S["C_aero"], S["B"]
            aero_damp_on = S["aero_damp_on"]

            detE = np.linalg.det(E)
            det_prev = np.nan
            damp_prev = np.full(n_states, np.nan)
            lam_prev = np.full(n_states, np.nan + 0j)

            eye_n = np.eye(ndof)
            zero_n = np.zeros((ndof, ndof))

            for iV, V in enumerate(vel):
                K = rho * V**2 * C_aero + E
                C = aero_damp_on * rho * V * B + D

                # Static divergence via det(K)/det(E) sign change
                det_curr = np.linalg.det(K) / detE
                if iV > 0 and np.isnan(Vdiv[iL]) and det_prev > 0 and det_curr <= 0:
                    Vdiv[iL] = vel[iV - 1] - det_prev * (V - vel[iV - 1]) / (det_curr - det_prev)
                det_prev = det_curr

                # State-space eigenvalue problem with smooth linear-assignment tracking
                mat = np.block([
                    [zero_n, eye_n],
                    [-np.linalg.solve(A, K), -np.linalg.solve(A, C)],
                ])
                lam = np.linalg.eigvals(mat)

                if iV == 0:
                    order = np.lexsort((np.real(lam), np.imag(lam)))
                    lam = lam[order]
                else:
                    cost = np.abs(lam[:, None] - lam_prev[None, :])
                    row_ind, col_ind = linear_sum_assignment(cost)
                    inv_ord = np.argsort(col_ind)
                    lam = lam[row_ind[inv_ord]]
                lam_prev = lam

                re = np.real(lam)
                im = np.imag(lam)
                omega_n = np.sqrt(re**2 + im**2)
                with np.errstate(divide="ignore", invalid="ignore"):
                    damp_curr = np.where(omega_n > 0, -100.0 * re / omega_n, np.nan)
                freq_curr = np.abs(im) / (2.0 * np.pi)

                # Flutter detection: oscillatory mode (f > 0.1 Hz) crossing 0% from above
                if iV > 0 and np.isnan(Vflu[iL]):
                    osc = freq_curr > 0.1
                    hits = np.where(osc & (damp_curr < -tol_damp) & (damp_prev >= -tol_damp))[0]
                    if hits.size > 0:
                        m_idx = hits[0]
                        d1, d2 = damp_prev[m_idx], damp_curr[m_idx]
                        Vflu[iL] = vel[iV - 1] - d1 * (V - vel[iV - 1]) / (d2 - d1)
                damp_prev = damp_curr

                freq_all[:, iV, iL] = freq_curr
                damp_all[:, iV, iL] = damp_curr

            # Reject post-divergence flutter crossings
            if not np.isnan(Vdiv[iL]) and not np.isnan(Vflu[iL]) and Vflu[iL] >= Vdiv[iL]:
                Vflu[iL] = np.nan

        return dict(
            vel=vel,
            lam_deg=self.lam_deg.copy(),
            Vdiv=Vdiv,
            Vflu=Vflu,
            freq_all=freq_all,
            damp_all=damp_all,
            ndof=ndof,
            n_states=n_states,
            params=dict(
                reg_str=self.reg_str, d1=self.d1, d2=self.d2, d3=self.d3,
                s_ref=self.s_ref, c=self.c, m=self.m,
                xf=self.xf, xA=self.xA, EI=self.EI, GJ=self.GJ,
            ),
        )


@st.cache_data(show_spinner="Running v5 aeroelastic eigenvalue sweep...")
def run_cached_simulation(
    reg_str: str,
    aero_damp: int,
    lift: int,
    struct: int,
    span: int,
    sweep_b: int,
    shape: int,
) -> dict:
    """Cached wrapper so slider, color, legend, and tab switches are instantaneous."""
    solver = AeroelasticSolver(reg_str)
    cfg = dict(
        aero_damp=aero_damp,
        lift=lift,
        struct=struct,
        span=span,
        sweep_b=sweep_b,
        shape=shape,
    )
    return solver.run(cfg)


# ==============================================================================
# 4. PLOTTING & EXPORT HELPERS
# ==============================================================================
DARK_MODE_COLORS = ["#4da6ff", "#ff9f43", "#2ecc71", "#c084fc", "#facc15"]


def _style_axes(ax, dark: bool, show_leg: bool, leg_loc: str = "best", leg_fs: float | None = None):
    """Apply consistent light or neutral-dark styling to a Matplotlib Axes."""
    if dark:
        # Subtle neutral lift over transparent figure so there is no blue-slate clash
        ax.set_facecolor((1.0, 1.0, 1.0, 0.025))
        ax.title.set_color("#f4f4f5")
        ax.xaxis.label.set_color("#e4e4e7")
        ax.yaxis.label.set_color("#e4e4e7")
        ax.tick_params(colors="#d4d4d8")
        for spine in ax.spines.values():
            spine.set_color((1.0, 1.0, 1.0, 0.20))
        ax.grid(True, color="#ffffff", alpha=0.12)
    else:
        ax.set_facecolor("white")
        ax.grid(True, alpha=0.38)

    if show_leg:
        kwargs = {"loc": leg_loc}
        if leg_fs is not None:
            kwargs["fontsize"] = leg_fs
        leg = ax.legend(**kwargs)
        if dark and leg is not None:
            leg.get_frame().set_facecolor((0.11, 0.11, 0.12, 0.88))
            leg.get_frame().set_edgecolor((1.0, 1.0, 1.0, 0.18))
            for txt in leg.get_texts():
                txt.set_color("#f4f4f5")


def make_crit_figure(res: dict, show_leg: bool, dark: bool = False) -> Figure:
    fig_bg = (0.0, 0.0, 0.0, 0.0) if dark else "white"
    fig = Figure(figsize=(8.6, 4.8), dpi=130, facecolor=fig_bg)
    ax = fig.add_subplot(111)
    lam = res["lam_deg"]
    c_div = "#4da6ff" if dark else "b"
    c_flu = "#ff5c5c" if dark else "r"
    ax.plot(lam, res["Vdiv"], "-o", color=c_div, linewidth=1.7, markersize=6, label="Divergence speed")
    ax.plot(lam, res["Vflu"], "-s", color=c_flu, linewidth=1.7, markersize=6, label="Flutter speed")
    ax.set_title("Divergence and Flutter Speed vs Sweep Angle")
    ax.set_xlabel("Sweep angle Λ [deg]")
    ax.set_ylabel("Critical speed [m/s]")
    ax.set_xlim(lam[0], lam[-1])
    _style_axes(ax, dark=dark, show_leg=show_leg, leg_loc="best")
    fig.tight_layout()
    return fig


def make_vf_figure(res: dict, plot_lams: list[int], show_leg: bool, use_colors: bool, dark: bool = False) -> Figure:
    fig_bg = (0.0, 0.0, 0.0, 0.0) if dark else "white"
    fig = Figure(figsize=(12.2, 4.4), dpi=130, facecolor=fig_bg)
    vel = res["vel"]
    ndof = res["ndof"]
    cmap = matplotlib.colormaps["tab10"]
    mono_col = "#e4e4e7" if dark else "black"

    for p, lam_val in enumerate(plot_lams):
        ax = fig.add_subplot(1, 3, p + 1)
        iL = int(np.where(res["lam_deg"] == lam_val)[0][0])
        for imode in range(ndof):
            idx_pos = ndof + imode
            idx_neg = ndof - 1 - imode
            if use_colors:
                col = DARK_MODE_COLORS[imode % len(DARK_MODE_COLORS)] if dark else cmap(imode % 10)
            else:
                col = mono_col
            lbl = f"Mode {imode + 1}" if use_colors else ("Modal frequencies" if imode == 0 else None)
            ax.plot(vel, res["freq_all"][idx_pos, :, iL], color=col, linewidth=1.3, label=lbl)
            ax.plot(vel, res["freq_all"][idx_neg, :, iL], color=col, linewidth=1.3)
        ax.set_xlim(0, 250.0)
        ax.set_title(f"Frequency vs Speed (Λ = {lam_val}°)")
        ax.set_xlabel("Air Speed (m/s)")
        ax.set_ylabel("Frequency (Hz)" if p == 0 else "")
        _style_axes(ax, dark=dark, show_leg=show_leg, leg_loc="best", leg_fs=8)
    fig.tight_layout()
    return fig


def make_vg_figure(res: dict, plot_lams: list[int], show_leg: bool, use_colors: bool, dark: bool = False) -> Figure:
    fig_bg = (0.0, 0.0, 0.0, 0.0) if dark else "white"
    fig = Figure(figsize=(12.2, 4.4), dpi=130, facecolor=fig_bg)
    vel = res["vel"]
    ndof = res["ndof"]
    cmap = matplotlib.colormaps["tab10"]
    mono_col = "#e4e4e7" if dark else "black"

    for p, lam_val in enumerate(plot_lams):
        ax = fig.add_subplot(1, 3, p + 1)
        iL = int(np.where(res["lam_deg"] == lam_val)[0][0])

        damp_data = res["damp_all"][:, :, iL].copy()
        jump_mask = np.zeros_like(damp_data, dtype=bool)
        jump_mask[:, 1:] = np.abs(np.diff(damp_data, axis=1)) > 50.0
        damp_data[jump_mask] = np.nan

        for imode in range(ndof):
            idx_pos = ndof + imode
            idx_neg = ndof - 1 - imode
            if use_colors:
                col = DARK_MODE_COLORS[imode % len(DARK_MODE_COLORS)] if dark else cmap(imode % 10)
            else:
                col = mono_col
            lbl = f"Mode {imode + 1}" if use_colors else ("Modal damping" if imode == 0 else None)
            ax.plot(vel, damp_data[idx_pos, :], color=col, linewidth=1.3, label=lbl)
            ax.plot(vel, damp_data[idx_neg, :], color=col, linewidth=1.3)

        zero_col = ("#a1a1aa" if dark else "k") if use_colors else ("#ff5c5c" if dark else "r")
        ax.axhline(0, color=zero_col, linestyle="--" if use_colors else "-", linewidth=1.1)
        if not np.isnan(res["Vflu"][iL]):
            c_fl = "#4da6ff" if dark else "b"
            ax.plot(res["Vflu"][iL], 0, "o", color=c_fl, markersize=6, label=f"Flutter: V_f = {res['Vflu'][iL]:.2f} m/s")
        if not np.isnan(res["Vdiv"][iL]):
            c_dv = "#e879f9" if dark else "m"
            ax.axvline(res["Vdiv"][iL], color=c_dv, linestyle="--", linewidth=1.1)
            ax.plot(res["Vdiv"][iL], -100, "s", color=c_dv, markersize=6, label=f"Divergence: V_d = {res['Vdiv'][iL]:.2f} m/s")

        ax.set_xlim(0, 250.0)
        ax.set_ylim(-105, 105)
        ax.set_title(f"Damping Ratio vs Speed (Λ = {lam_val}°)")
        ax.set_xlabel("Air Speed (m/s)")
        ax.set_ylabel("Damping Ratio (%)" if p == 0 else "")
        _style_axes(ax, dark=dark, show_leg=show_leg, leg_loc="upper left", leg_fs=7.5)
    fig.tight_layout()
    return fig


def fig_to_bytes(fig: Figure, fmt: str = "png", dpi: int = 300) -> bytes:
    buf = io.BytesIO()
    fc = fig.get_facecolor()
    if fmt == "png":
        fig.savefig(buf, format="png", dpi=dpi, facecolor=fc, bbox_inches="tight")
    else:
        fig.savefig(buf, format="svg", facecolor=fc, bbox_inches="tight")
    buf.seek(0)
    return buf.getvalue()


def render_svg_plot(fig: Figure, uid: str, max_width: str | None = None) -> None:
    """Render a Matplotlib figure as a crisp, non-draggable inline vector SVG."""
    buf = io.StringIO()
    fc = fig.get_facecolor()
    with _MPL_LOCK:
        fig.savefig(buf, format="svg", facecolor=fc, bbox_inches="tight")
    svg = buf.getvalue()
    # Keep only the <svg>...</svg> element (drop XML/DOCTYPE headers)
    idx = svg.find("<svg")
    if idx != -1:
        svg = svg[idx:]
    # Namespace internal SVG IDs so multiple inline charts on the page never collide
    prefix = f"{uid}_"
    svg = re.sub(r'\bid="([^"]+)"', rf'id="{prefix}\1"', svg)
    svg = re.sub(r'url\(#([^)]+)\)', rf'url(#{prefix}\1)', svg)
    svg = re.sub(r'(xlink:href|href)="#([^"]+)"', rf'\1="#{prefix}\2"', svg)
    style_attr = f" style='max-width: {max_width}; margin: 0 auto;'" if max_width else ""
    st.markdown(f"<div class='svg-plot-container'{style_attr}>{svg}</div>", unsafe_allow_html=True)


def match_active_step(cfg: dict) -> int:
    for k, preset in REFINEMENT_PRESETS.items():
        if cfg == preset:
            return k
    return 0


def build_summary_txt(res: dict, cfg: dict) -> str:
    p = res["params"]
    lines = [
        "# SWEPT-WING AEROELASTICITY (Web v5) WORKSPACE EXPORT",
        "",
        f"Registration Number : {p['reg_str']} (d1={p['d1']}, d2={p['d2']}, d3={p['d3']})",
        f"Wing Geometry       : s_ref = {p['s_ref']:.2f} m, c = {p['c']:.2f} m, m = {p['m']:.1f} kg/m^2 (Fixed-s mass A)",
        f"Elastic Axis & Stiff: xf = {p['xf']:.4f} m, xA = {p['xA']:.4f} m, EI = {p['EI']:.4e}, GJ = {p['GJ']:.4e}",
        f"Options             : {cfg}",
        "",
        "Lambda [deg] | V_div [m/s] | V_flutter [m/s]",
        "----------------------------------------------",
    ]
    for lam, vd, vf in zip(res["lam_deg"], res["Vdiv"], res["Vflu"]):
        lines.append(f"{int(lam):12d} | {vd:11.2f} | {vf:15.2f}")
    return "\n".join(lines) + "\n"


# ==============================================================================
# 5. FORMULAS, CLOSED-FORM MATRICES, LATEX & 2-PAGE A4 PDF GENERATOR
# ==============================================================================
def get_matrix_data(cfg: dict, active_step: int, reg_str: str) -> dict:
    ad, li, st_opt, sp, sb, sh = (
        cfg["aero_damp"], cfg["lift"], cfg["struct"],
        cfg["span"], cfg["sweep_b"], cfg["shape"],
    )
    dof = {1: "2-DoF", 2: "3-DoF", 3: "4-DoF"}[sh]
    step = f"Step {active_step} Preset" if active_step else "Custom Model"

    # Governing equations
    if ad == 1 and st_opt == 1:
        eom_tex = r"\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{B} = \mathbf{0},\; \mathbf{D} = \mathbf{0})"
    elif ad == 1:
        eom_tex = r"\mathbf{A}\ddot{\mathbf{q}} + \mathbf{D}\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{B} = \mathbf{0})"
    elif st_opt == 1:
        eom_tex = r"\mathbf{A}\ddot{\mathbf{q}} + \rho V \mathbf{B}\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{D} = \mathbf{0})"
    else:
        eom_tex = r"\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0}"

    ss_tex = r"\dot{\mathbf{x}} = \mathbf{M}_{\mathrm{ss}}\mathbf{x}, \qquad \mathbf{M}_{\mathrm{ss}} = \begin{bmatrix} \mathbf{0} & \mathbf{I} \\ -\mathbf{A}^{-1}\mathbf{K}_{\mathrm{eff}} & -\mathbf{A}^{-1}\mathbf{C}_{\mathrm{eff}} \end{bmatrix}"

    modes_tex = {
        1: r"w(u,t) = u^{2} q_{b1}(t), \qquad \theta(u,t) = u\, q_{t1}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{t1} \end{bmatrix}^{T}",
        2: r"w(u,t) = u^{2} q_{b1}(t) + u^{3} q_{b2}(t), \qquad \theta(u,t) = u\, q_{t1}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{b2} & q_{t1} \end{bmatrix}^{T}",
        3: r"w(u,t) = u^{2} q_{b1}(t) + u^{3} q_{b2}(t), \qquad \theta(u,t) = u\, q_{t1}(t) + u^{2} q_{t2}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{b2} & q_{t1} & q_{t2} \end{bmatrix}^{T}",
    }[sh]

    span_tex = r"s = s_{\mathrm{ref}}, \quad s_{0} = \frac{s}{\cos\Lambda}" if sp == 1 else r"s_{0} = s_{\mathrm{ref}}, \quad s = s_{0}\cos\Lambda"
    lift_tex = r"a = 2\pi" if li == 1 else r"a = \frac{2\pi}{1 + 2/\mathrm{AR}}, \quad \mathrm{AR} = \frac{2s}{c}"
    damp_tex = (
        r"\mathbf{D} = \mathbf{0} \qquad (\zeta_{1} = \zeta_{2} = 0\%)"
        if st_opt == 1
        else r"\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}, \qquad \alpha = \frac{2\omega_{1}\omega_{2}(\zeta_{1}\omega_{2}-\zeta_{2}\omega_{1})}{\omega_{2}^{2}-\omega_{1}^{2}}, \qquad \beta = \frac{2(\zeta_{2}\omega_{2}-\zeta_{1}\omega_{1})}{\omega_{2}^{2}-\omega_{1}^{2}} \qquad (\zeta_{1}=\zeta_{2}=1\%)"
    )

    # Cell grids (mathtext-safe for PDF and also joined for clean LaTeX display)
    ibt4 = r"\frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right)"
    ibt5 = r"\frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right)"
    ibt6 = r"\frac{s}{6}\!\left(\frac{c^{2}}{2} - c x_{f}\right)"
    itt3 = r"\frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"
    itt4 = r"\frac{s}{4}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"
    itt5 = r"\frac{s}{5}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"

    # Compact mathtext versions (no \left/\right/\! so Matplotlib mathtext never fails)
    m_ibt4 = r"$\frac{s}{4}(\frac{c^2}{2} - c x_f)$"
    m_ibt5 = r"$\frac{s}{5}(\frac{c^2}{2} - c x_f)$"
    m_ibt6 = r"$\frac{s}{6}(\frac{c^2}{2} - c x_f)$"
    m_itt3 = r"$\frac{s}{3}(\frac{c^3}{3} - c^2 x_f + x_f^2 c)$"
    m_itt4 = r"$\frac{s}{4}(\frac{c^3}{3} - c^2 x_f + x_f^2 c)$"
    m_itt5 = r"$\frac{s}{5}(\frac{c^3}{3} - c^2 x_f + x_f^2 c)$"

    if sh == 1:
        tex_A_rows = [[r"\frac{s c}{5}", ibt4], [ibt4, itt3]]
        pdf_A_rows = [[r"$\frac{sc}{5}$", m_ibt4], [m_ibt4, m_itt3]]
        tex_E_rows = [[r"\frac{4 E I}{s_{0}^{3}}", "0"], ["0", r"\frac{G J}{s_{0}}"]]
        pdf_E_rows = [[r"$\frac{4EI}{s_0^3}$", r"$0$"], [r"$0$", r"$\frac{GJ}{s_0}$"]]
    elif sh == 2:
        tex_A_rows = [
            [r"\frac{s c}{5}", r"\frac{s c}{6}", ibt4],
            [r"\frac{s c}{6}", r"\frac{s c}{7}", ibt5],
            [ibt4, ibt5, itt3],
        ]
        pdf_A_rows = [
            [r"$\frac{sc}{5}$", r"$\frac{sc}{6}$", m_ibt4],
            [r"$\frac{sc}{6}$", r"$\frac{sc}{7}$", m_ibt5],
            [m_ibt4, m_ibt5, m_itt3],
        ]
        tex_E_rows = [
            [r"\frac{4 E I}{s_{0}^{3}}", r"\frac{6 E I}{s_{0}^{3}}", "0"],
            [r"\frac{6 E I}{s_{0}^{3}}", r"\frac{12 E I}{s_{0}^{3}}", "0"],
            ["0", "0", r"\frac{G J}{s_{0}}"],
        ]
        pdf_E_rows = [
            [r"$\frac{4EI}{s_0^3}$", r"$\frac{6EI}{s_0^3}$", r"$0$"],
            [r"$\frac{6EI}{s_0^3}$", r"$\frac{12EI}{s_0^3}$", r"$0$"],
            [r"$0$", r"$0$", r"$\frac{GJ}{s_0}$"],
        ]
    else:
        tex_A_rows = [
            [r"\frac{s c}{5}", r"\frac{s c}{6}", ibt4, ibt5],
            [r"\frac{s c}{6}", r"\frac{s c}{7}", ibt5, ibt6],
            [ibt4, ibt5, itt3, itt4],
            [ibt5, ibt6, itt4, itt5],
        ]
        pdf_A_rows = [
            [r"$\frac{sc}{5}$", r"$\frac{sc}{6}$", m_ibt4, m_ibt5],
            [r"$\frac{sc}{6}$", r"$\frac{sc}{7}$", m_ibt5, m_ibt6],
            [m_ibt4, m_ibt5, m_itt3, m_itt4],
            [m_ibt5, m_ibt6, m_itt4, m_itt5],
        ]
        tex_E_rows = [
            [r"\frac{4 E I}{s_{0}^{3}}", r"\frac{6 E I}{s_{0}^{3}}", "0", "0"],
            [r"\frac{6 E I}{s_{0}^{3}}", r"\frac{12 E I}{s_{0}^{3}}", "0", "0"],
            ["0", "0", r"\frac{G J}{s_{0}}", r"\frac{G J}{s_{0}}"],
            ["0", "0", r"\frac{G J}{s_{0}}", r"\frac{4 G J}{3 s_{0}}"],
        ]
        pdf_E_rows = [
            [r"$\frac{4EI}{s_0^3}$", r"$\frac{6EI}{s_0^3}$", r"$0$", r"$0$"],
            [r"$\frac{6EI}{s_0^3}$", r"$\frac{12EI}{s_0^3}$", r"$0$", r"$0$"],
            [r"$0$", r"$0$", r"$\frac{GJ}{s_0}$", r"$\frac{GJ}{s_0}$"],
            [r"$0$", r"$0$", r"$\frac{GJ}{s_0}$", r"$\frac{4GJ}{3s_0}$"],
        ]

    # Matrix B
    if ad == 1:
        b_title = f"Aerodynamic Damping Matrix B ({dof}, Disabled)"
        tex_B_block = r"\mathbf{B} = \mathbf{0}"
        pdf_B_rows = None
    else:
        m_tag = "Quasi-steady: M_thetadot = 0" if ad == 2 else "Unsteady: M_thetadot = -1.2"
        if sb == 1:
            b_title = f"Aerodynamic Damping Matrix B ({dof}, Consistent Swept, {m_tag})"
            t11 = "0" if ad == 2 else r"-\frac{c^3 s_0 c_\Lambda^3 M_{\dot{\theta}}}{24}"
            t12 = "0" if ad == 2 else r"-\frac{c^3 s_0 c_\Lambda^3 M_{\dot{\theta}}}{32}"
            t22 = "0" if ad == 2 else r"-\frac{c^3 s_0 c_\Lambda^3 M_{\dot{\theta}}}{40}"
            b11 = r"\frac{1}{2}cas(\frac{1}{5}-\frac{r}{2}+\frac{r^2}{3})"
            b12 = r"\frac{1}{2}cas(\frac{1}{6}-\frac{2r}{5}+\frac{r^2}{4})"
            b21 = r"\frac{1}{2}cas(\frac{1}{6}-\frac{3r}{5}+\frac{3r^2}{4}-\frac{r^3}{3})"
            b22 = r"\frac{1}{2}cas(\frac{1}{7}-\frac{r}{2}+\frac{3r^2}{5}-\frac{r^3}{4})"
            b31 = r"-\frac{1}{2}cas x_A c_\Lambda(\frac{1}{4}-\frac{r}{3})"
            b32 = r"-\frac{1}{2}cas x_A c_\Lambda(\frac{1}{5}-\frac{r}{4})"
            b41 = r"-\frac{1}{2}cas x_A c_\Lambda(\frac{1}{5}-\frac{r}{2}+\frac{r^2}{3})"
            b42 = r"-\frac{1}{2}cas x_A c_\Lambda(\frac{1}{6}-\frac{2r}{5}+\frac{r^2}{4})"
            if sh == 1:
                b_raw = [[b11, "0"], [b31, t11]]
            elif sh == 2:
                b_raw = [[b11, b12, "0"], [b21, b22, "0"], [b31, b32, t11]]
            else:
                b_raw = [
                    [b11, b12, "0", "0"],
                    [b21, b22, "0", "0"],
                    [b31, b32, t11, t12],
                    [b41, b42, t12, t22],
                ]
        else:
            b_title = f"Aerodynamic Damping Matrix B ({dof}, Straight-Wing Eq. 10.14 with s0, {m_tag})"
            t11 = "0" if ad == 2 else r"-\frac{c^3 s_0 M_{\dot{\theta}}}{24}"
            t12 = "0" if ad == 2 else r"-\frac{c^3 s_0 M_{\dot{\theta}}}{32}"
            t22 = "0" if ad == 2 else r"-\frac{c^3 s_0 M_{\dot{\theta}}}{40}"
            if sh == 1:
                b_raw = [[r"\frac{cas_0}{10}", "0"], [r"-\frac{ca x_A s_0}{8}", t11]]
            elif sh == 2:
                b_raw = [
                    [r"\frac{cas_0}{10}", r"\frac{cas_0}{12}", "0"],
                    [r"\frac{cas_0}{12}", r"\frac{cas_0}{14}", "0"],
                    [r"-\frac{ca x_A s_0}{8}", r"-\frac{ca x_A s_0}{10}", t11],
                ]
            else:
                b_raw = [
                    [r"\frac{cas_0}{10}", r"\frac{cas_0}{12}", "0", "0"],
                    [r"\frac{cas_0}{12}", r"\frac{cas_0}{14}", "0", "0"],
                    [r"-\frac{ca x_A s_0}{8}", r"-\frac{ca x_A s_0}{10}", t11, t12],
                    [r"-\frac{ca x_A s_0}{10}", r"-\frac{ca x_A s_0}{12}", t12, t22],
                ]
        pdf_B_rows = [[f"${cell}$" for cell in row] for row in b_raw]
        tex_B_block = "\\mathbf{B} = \\begin{bmatrix}\n  " + " \\\\\n  ".join(" & ".join(row) for row in b_raw) + "\n\\end{bmatrix}"

    # Matrix C_aero
    p21 = r"(\frac{1}{4}-\frac{2r}{3}+\frac{r^2}{2})"
    p22 = r"(\frac{1}{5}-\frac{r}{2}+\frac{r^2}{3})"
    p31 = r"(\frac{1}{5}-\frac{3r}{4}+r^2-\frac{r^3}{2})"
    p32 = r"(\frac{1}{6}-\frac{3r}{5}+\frac{3r^2}{4}-\frac{r^3}{3})"
    pt1 = r"(\frac{1}{3}-\frac{r}{2})"
    pt2 = r"(\frac{1}{4}-\frac{r}{3})"

    if sh == 1:
        c_raw = [
            [rf"2 s_\Lambda {p21}", rf"s_0 c_\Lambda {p21}"],
            [rf"-2 x_A c_\Lambda s_\Lambda {pt1}", rf"-x_A s_0 c_\Lambda^2 {pt1}"],
        ]
    elif sh == 2:
        c_raw = [
            [rf"2 s_\Lambda {p21}", rf"3 s_\Lambda {p22}", rf"s_0 c_\Lambda {p21}"],
            [rf"2 s_\Lambda {p31}", rf"3 s_\Lambda {p32}", rf"s_0 c_\Lambda {p31}"],
            [rf"-2 x_A c_\Lambda s_\Lambda {pt1}", rf"-3 x_A c_\Lambda s_\Lambda {pt2}", rf"-x_A s_0 c_\Lambda^2 {pt1}"],
        ]
    else:
        c_raw = [
            [rf"2 s_\Lambda {p21}", rf"3 s_\Lambda {p22}", rf"s_0 c_\Lambda {p21}", rf"s_0 c_\Lambda {p22}"],
            [rf"2 s_\Lambda {p31}", rf"3 s_\Lambda {p32}", rf"s_0 c_\Lambda {p31}", rf"s_0 c_\Lambda {p32}"],
            [rf"-2 x_A c_\Lambda s_\Lambda {pt1}", rf"-3 x_A c_\Lambda s_\Lambda {pt2}", rf"-x_A s_0 c_\Lambda^2 {pt1}", rf"-x_A s_0 c_\Lambda^2 {pt2}"],
            [rf"-2 x_A c_\Lambda s_\Lambda {p21}", rf"-3 x_A c_\Lambda s_\Lambda {p22}", rf"-x_A s_0 c_\Lambda^2 {p21}", rf"-x_A s_0 c_\Lambda^2 {p22}"],
        ]
    pdf_C_rows = [[f"${cell}$" for cell in row] for row in c_raw]
    tex_A_block = "\\mathbf{A} = m \\begin{bmatrix}\n  " + " \\\\\n  ".join(" & ".join(row) for row in tex_A_rows) + "\n\\end{bmatrix}"
    tex_E_block = "\\mathbf{E} = \\begin{bmatrix}\n  " + " \\\\\n  ".join(" & ".join(row) for row in tex_E_rows) + "\n\\end{bmatrix}"
    tex_C_block = "\\mathbf{C}_{\\mathrm{aero}} = \\frac{1}{2} c a c_{\\Lambda} \\begin{bmatrix}\n  " + " \\\\\n  ".join(" & ".join(row) for row in c_raw) + "\n\\end{bmatrix}"

    full_tex = (
        f"% Swept-Wing Aeroelasticity Model ({step}, {dof}, Reg {reg_str})\n"
        f"% Requires: \\usepackage{{amsmath}}\n\n"
        f"% === 1. GOVERNING EQUATION OF MOTION & STATE-SPACE FORM ===\n"
        f"\\begin{{equation}}\n  {eom_tex}\n\\end{{equation}}\n"
        f"\\begin{{equation}}\n  {ss_tex}\n\\end{{equation}}\n\n"
        f"% === 2. ASSUMED MODE SHAPES & GEOMETRY ===\n"
        f"\\begin{{equation}}\n  {modes_tex}\n\\end{{equation}}\n"
        f"\\begin{{equation}}\n  {span_tex}, \\qquad {lift_tex}, \\qquad r = \\frac{{x_{{A}}\\sin\\Lambda}}{{s_{{0}}}}\n\\end{{equation}}\n\n"
        f"% === 3. STRUCTURAL INERTIA MATRIX A ===\n"
        f"\\begin{{equation}}\n{tex_A_block}\n\\end{{equation}}\n\n"
        f"% === 4. STRUCTURAL STIFFNESS E & DAMPING D ===\n"
        f"\\begin{{equation}}\n{tex_E_block}\n\\end{{equation}}\n"
        f"\\begin{{equation}}\n  {damp_tex}\n\\end{{equation}}\n\n"
        f"% === 5. AERODYNAMIC DAMPING MATRIX B ===\n"
        f"\\begin{{equation}}\n{tex_B_block}\n\\end{{equation}}\n\n"
        f"% === 6. AERODYNAMIC STIFFNESS MATRIX C_aero ===\n"
        f"\\begin{{equation}}\n{tex_C_block}\n\\end{{equation}}\n"
    )

    return dict(
        ad=ad, li=li, st=st_opt, sp=sp, sb=sb, sh=sh,
        dof=dof, step=step, reg_str=reg_str,
        eom_tex=eom_tex, ss_tex=ss_tex, modes_tex=modes_tex,
        span_tex=span_tex, lift_tex=lift_tex, damp_tex=damp_tex,
        b_title=b_title,
        tex_A_block=tex_A_block, tex_E_block=tex_E_block,
        tex_B_block=tex_B_block, tex_C_block=tex_C_block,
        pdf_A_rows=pdf_A_rows, pdf_E_rows=pdf_E_rows,
        pdf_B_rows=pdf_B_rows, pdf_C_rows=pdf_C_rows,
        full_tex=full_tex,
    )


def _draw_matrix_block(ax, x_left, y_mid, lhs_str, rows, x_right, mat_h, font_size, lhs_pad=0.10):
    n_rows, n_cols = len(rows), len(rows[0])
    ax.text(x_left, y_mid, lhs_str, fontsize=font_size, color="#0f172a", va="center", ha="left")
    bx0, bx1 = x_left + lhs_pad, x_right
    by0, by1 = y_mid - mat_h / 2.0, y_mid + mat_h / 2.0
    tick = 0.011
    ax.plot([bx0 + tick, bx0, bx0, bx0 + tick], [by1, by1, by0, by0], color="#0f172a", linewidth=1.25)
    ax.plot([bx1 - tick, bx1, bx1, bx1 - tick], [by1, by1, by0, by0], color="#0f172a", linewidth=1.25)
    col_w = (bx1 - bx0 - 2 * tick) / n_cols
    row_h = mat_h / n_rows
    for r_idx, row_vals in enumerate(rows):
        cy = by1 - (r_idx + 0.5) * row_h
        for c_idx, cell_tex in enumerate(row_vals):
            cx = bx0 + tick + (c_idx + 0.5) * col_w
            ax.text(cx, cy, cell_tex, fontsize=font_size, color="#0f172a", va="center", ha="center")


def build_formulas_a4_pdf_bytes(M: dict) -> bytes:
    """Generate a unified 2-page ISO A4 vector PDF in memory (zero split boxes)."""
    buf = io.BytesIO()
    z_tag = "0%" if M["st"] == 1 else "1%"
    sub_line = f"{M['step']}  |  {M['dof']}  |  Reg {M['reg_str']}  |  z = {z_tag}  |  Fixed-planform mass A(s)"

    with _MPL_LOCK, PdfPages(buf) as pdf:
        # --- PAGE 1 ---
        fig1 = Figure(figsize=(8.27, 11.69), dpi=150, facecolor="white")
        ax1 = fig1.add_axes([0.0, 0.0, 1.0, 1.0])
        ax1.set_xlim(0.0, 1.0)
        ax1.set_ylim(0.0, 1.0)
        ax1.axis("off")

        ax1.text(0.04, 0.974, "Swept-Wing Aeroelasticity Model — Formulas & Closed-Form Matrices",
                 fontsize=11.5, fontweight="bold", color="#0f387a", va="top")
        ax1.text(0.96, 0.974, "Page 1 / 2", fontsize=8.8, color="#334155", va="top", ha="right")
        ax1.text(0.04, 0.952, sub_line, fontsize=8.2, color="#334155", va="top")
        ax1.plot([0.04, 0.96], [0.938, 0.938], color="#0f387a", linewidth=0.9)

        # Box 1: Formulation
        x0, y0, w, h = 0.04, 0.54, 0.92, 0.385
        ax1.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
        ax1.text(x0 + 0.025 * w, y0 + 0.95 * h, f"1. Governing Aeroelastic Formulation ({M['step']}, {M['dof']})",
                 fontsize=9.2, fontweight="bold", color="#0f387a", va="top")
        ax1.plot([x0 + 0.025 * w, x0 + 0.975 * w], [y0 + 0.88 * h, y0 + 0.88 * h], color="#cbd5e1", linewidth=0.8)

        eom_s = r"$\mathbf{A}\ddot{\mathbf{q}} + (\rho V \mathbf{B} + \mathbf{D})\dot{\mathbf{q}} + (\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E})\mathbf{q} = \mathbf{0}$"
        if M["ad"] == 1 and M["st"] == 1:
            eom_s = r"$\mathbf{A}\ddot{\mathbf{q}} + (\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E})\mathbf{q} = \mathbf{0} \quad (\mathbf{B}=\mathbf{0},\ \mathbf{D}=\mathbf{0})$"
        elif M["ad"] == 1:
            eom_s = r"$\mathbf{A}\ddot{\mathbf{q}} + \mathbf{D}\dot{\mathbf{q}} + (\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E})\mathbf{q} = \mathbf{0} \quad (\mathbf{B}=\mathbf{0})$"
        elif M["st"] == 1:
            eom_s = r"$\mathbf{A}\ddot{\mathbf{q}} + \rho V \mathbf{B}\dot{\mathbf{q}} + (\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E})\mathbf{q} = \mathbf{0} \quad (\mathbf{D}=\mathbf{0})$"

        ax1.text(x0 + 0.03 * w, y0 + 0.82 * h, eom_s, fontsize=8.4, color="#0f172a", va="top")
        ax1.text(x0 + 0.03 * w, y0 + 0.69 * h,
                 r"$\dot{\mathbf{x}} = \mathbf{M}_{\mathrm{ss}}\mathbf{x}, \quad \mathbf{K}_{\mathrm{eff}} = \rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E}, \quad \mathbf{C}_{\mathrm{eff}} = \rho V \mathbf{B} + \mathbf{D}$",
                 fontsize=7.8, color="#334155", va="top")
        wt = {
            1: r"$w(u,t) = u^2 q_{b1}(t), \quad \theta(u,t) = u\, q_{t1}(t)$",
            2: r"$w(u,t) = u^2 q_{b1}(t) + u^3 q_{b2}(t), \quad \theta(u,t) = u\, q_{t1}(t)$",
            3: r"$w(u,t) = u^2 q_{b1}(t) + u^3 q_{b2}(t), \quad \theta(u,t) = u\, q_{t1}(t) + u^2 q_{t2}(t)$",
        }[M["sh"]]
        ax1.text(x0 + 0.03 * w, y0 + 0.54 * h, f"Mode shapes:  {wt}", fontsize=8.0, color="#0f172a", va="top")
        span_t = r"$s = s_{\mathrm{ref}},\ s_0 = s/\cos\Lambda$" if M["sp"] == 1 else r"$s_0 = s_{\mathrm{ref}},\ s = s_0\cos\Lambda$"
        lift_t = r"$a = 2\pi$" if M["li"] == 1 else r"$a = \frac{2\pi}{1 + 2/\mathrm{AR}},\ \mathrm{AR} = \frac{2s}{c}$"
        ax1.text(x0 + 0.03 * w, y0 + 0.39 * h, f"Geometry & Aero:  {span_t}   |   {lift_t}", fontsize=7.8, color="#0f172a", va="top")
        ax1.text(x0 + 0.03 * w, y0 + 0.25 * h,
                 r"Mass & Offset:  $\mathbf{A} \propto m s$ ($M_{\mathrm{semiwing}}=msc$),  $r = \frac{x_A\sin\Lambda}{s_0}$,  $x_A = x_f - \frac{c}{4}$",
                 fontsize=7.6, color="#334155", va="top")
        ax1.text(x0 + 0.03 * w, y0 + 0.12 * h,
                 r"Stability:  $\det(\rho V_{\mathrm{div}}^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E}) = 0$  |  $\zeta = -100\,\mathrm{Re}(\lambda)/|\lambda| = 0\%,\ f > 0.1\ \mathrm{Hz},\ V_{\mathrm{flu}} < V_{\mathrm{div}}$",
                 fontsize=7.2, color="#0f172a", va="top")

        # Box 2: Matrix A
        x0, y0, w, h = 0.04, 0.285, 0.92, 0.24
        ax1.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
        ax1.text(x0 + 0.025 * w, y0 + 0.93 * h, f"2. Structural Inertia Matrix A ({M['dof']}, fixed planform mass on s)",
                 fontsize=8.6, fontweight="bold", color="#0f387a", va="top")
        ax1.plot([x0 + 0.025 * w, x0 + 0.975 * w], [y0 + 0.81 * h, y0 + 0.81 * h], color="#cbd5e1", linewidth=0.8)
        _draw_matrix_block(ax1, x0 + 0.03 * w, y0 + 0.45 * h, r"$\mathbf{A} = m$", M["pdf_A_rows"],
                           x_right=x0 + 0.96 * w, mat_h=0.52 * h,
                           font_size={1: 8.6, 2: 7.6, 3: 6.4}[M["sh"]], lhs_pad=0.095 * w)

        # Box 3: Matrices E & D
        x0, y0, w, h = 0.04, 0.035, 0.92, 0.235
        ax1.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
        ax1.text(x0 + 0.025 * w, y0 + 0.93 * h, f"3. Structural Stiffness E & Damping D ({M['dof']}, beam span s0)",
                 fontsize=8.6, fontweight="bold", color="#0f387a", va="top")
        ax1.plot([x0 + 0.025 * w, x0 + 0.975 * w], [y0 + 0.82 * h, y0 + 0.82 * h], color="#cbd5e1", linewidth=0.8)
        _draw_matrix_block(ax1, x0 + 0.04 * w, y0 + 0.55 * h, r"$\mathbf{E} =$", M["pdf_E_rows"],
                           x_right=x0 + (0.72 if M["sh"] < 3 else 0.84) * w, mat_h=0.44 * h,
                           font_size={1: 8.8, 2: 8.0, 3: 7.2}[M["sh"]], lhs_pad=0.07 * w)
        ax1.plot([x0 + 0.025 * w, x0 + 0.975 * w], [y0 + 0.26 * h, y0 + 0.26 * h], color="#e2e8f0", linewidth=0.7)
        if M["st"] == 1:
            ax1.text(x0 + 0.035 * w, y0 + 0.13 * h, r"$\mathbf{D} = \mathbf{0} \quad (\zeta_1 = \zeta_2 = 0\%)$",
                     fontsize=7.8, color="#0f172a", va="center")
        else:
            ax1.text(x0 + 0.035 * w, y0 + 0.17 * h,
                     r"Rayleigh ($\zeta_1=\zeta_2=1\%$):  $\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}$,  $\alpha = \frac{2\omega_1\omega_2(\zeta_1\omega_2-\zeta_2\omega_1)}{\omega_2^2-\omega_1^2}$,  $\beta = \frac{2(\zeta_2\omega_2-\zeta_1\omega_1)}{\omega_2^2-\omega_1^2}$",
                     fontsize=6.8, color="#0f172a", va="center")
        pdf.savefig(fig1, facecolor="white")

        # --- PAGE 2 ---
        fig2 = Figure(figsize=(8.27, 11.69), dpi=150, facecolor="white")
        ax2 = fig2.add_axes([0.0, 0.0, 1.0, 1.0])
        ax2.set_xlim(0.0, 1.0)
        ax2.set_ylim(0.0, 1.0)
        ax2.axis("off")

        ax2.text(0.04, 0.974, "Swept-Wing Aeroelasticity Model — Aerodynamic System Matrices",
                 fontsize=11.5, fontweight="bold", color="#0f387a", va="top")
        ax2.text(0.96, 0.974, "Page 2 / 2", fontsize=8.8, color="#334155", va="top", ha="right")
        ax2.text(0.04, 0.952, sub_line, fontsize=8.2, color="#334155", va="top")
        ax2.plot([0.04, 0.96], [0.938, 0.938], color="#0f387a", linewidth=0.9)

        # Box 4: Matrix B
        x0, y0, w, h = 0.04, 0.495, 0.92, 0.43
        ax2.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
        ax2.text(x0 + 0.025 * w, y0 + 0.94 * h, f"4. {M['b_title']}",
                 fontsize=8.6, fontweight="bold", color="#0f387a", va="top")
        ax2.plot([x0 + 0.025 * w, x0 + 0.975 * w], [y0 + 0.84 * h, y0 + 0.84 * h], color="#cbd5e1", linewidth=0.8)
        if M["pdf_B_rows"] is None:
            ax2.text(x0 + 0.04 * w, y0 + 0.50 * h, r"$\mathbf{B} = \mathbf{0}$ (Aerodynamic damping disabled)",
                     fontsize=9.5, color="#0f172a", va="center")
        else:
            fs_b = {1: 8.2, 2: 6.9, 3: 5.7}[M["sh"]] if M["sb"] == 1 else {1: 8.8, 2: 8.0, 3: 7.0}[M["sh"]]
            _draw_matrix_block(ax2, x0 + 0.025 * w, y0 + 0.49 * h, r"$\mathbf{B} =$", M["pdf_B_rows"],
                               x_right=x0 + 0.975 * w, mat_h=0.56 * h, font_size=fs_b, lhs_pad=0.068 * w)

        # Box 5: Matrix C_aero
        x0, y0, w, h = 0.04, 0.035, 0.92, 0.445
        ax2.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
        ax2.text(x0 + 0.025 * w, y0 + 0.94 * h,
                 f"5. Aerodynamic Stiffness Matrix C_aero ({M['dof']}, Swept Strip Theory Sec. 7.4)",
                 fontsize=8.6, fontweight="bold", color="#0f387a", va="top")
        ax2.plot([x0 + 0.025 * w, x0 + 0.975 * w], [y0 + 0.84 * h, y0 + 0.84 * h], color="#cbd5e1", linewidth=0.8)
        _draw_matrix_block(ax2, x0 + 0.02 * w, y0 + 0.50 * h, r"$\mathbf{C}_{\mathrm{aero}} = \frac{1}{2} c a c_\Lambda$",
                           M["pdf_C_rows"], x_right=x0 + 0.98 * w, mat_h=0.56 * h,
                           font_size={1: 8.0, 2: 6.6, 3: 5.2}[M["sh"]], lhs_pad=0.145 * w)
        ax2.plot([x0 + 0.025 * w, x0 + 0.975 * w], [y0 + 0.14 * h, y0 + 0.14 * h], color="#e2e8f0", linewidth=0.7)
        ax2.text(x0 + 0.025 * w, y0 + 0.07 * h,
                 r"Notation: $r = \frac{x_A\sin\Lambda}{s_0}$, $x_A = x_f - \frac{c}{4}$, $c_\Lambda = \cos\Lambda$, $s_\Lambda = \sin\Lambda$, $\mathbf{K}_{\mathrm{aero}} = \rho V^2 \mathbf{C}_{\mathrm{aero}}$.",
                 fontsize=6.8, color="#334155", va="center")
        pdf.savefig(fig2, facecolor="white")

    buf.seek(0)
    return buf.getvalue()


def build_export_zip(
    reg_str: str,
    cfg: dict,
    plot_lams: list[int],
    show_leg: bool,
    use_colors: bool,
    include_svg: bool,
    batch_all_steps: bool = False,
) -> bytes:
    """Bundle TXT, PNG (+ optional SVG), 2-page A4 PDF, and .tex into a downloadable ZIP."""
    zbuf = io.BytesIO()
    runs = (
        [(f"_Step{k}", REFINEMENT_PRESETS[k], k) for k in range(1, 5)]
        if batch_all_steps
        else [("", cfg, match_active_step(cfg))]
    )

    with zipfile.ZipFile(zbuf, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
        for suffix, run_cfg, step_num in runs:
            res = run_cached_simulation(
                reg_str,
                run_cfg["aero_damp"],
                run_cfg["lift"],
                run_cfg["struct"],
                run_cfg["span"],
                run_cfg["sweep_b"],
                run_cfg["shape"],
            )
            zf.writestr(f"Export DynamicApp/workspace_export{suffix}.txt", build_summary_txt(res, run_cfg))

            for base_name, fig in [
                (f"Critical_Speeds_vs_Sweep_Angle{suffix}", make_crit_figure(res, show_leg)),
                (f"Vf_Sweep_Comparison{suffix}", make_vf_figure(res, plot_lams, show_leg, use_colors)),
                (f"Vg_Sweep_Comparison{suffix}", make_vg_figure(res, plot_lams, show_leg, use_colors)),
            ]:
                zf.writestr(f"Export DynamicApp/{base_name}.png", fig_to_bytes(fig, "png"))
                if include_svg:
                    zf.writestr(f"Export DynamicApp/{base_name}.svg", fig_to_bytes(fig, "svg"))
                plt.close(fig)

            m_data = get_matrix_data(run_cfg, step_num, res["params"]["reg_str"])
            zf.writestr(f"Export DynamicApp/Model_Formulas_and_Matrices{suffix}.pdf", build_formulas_a4_pdf_bytes(m_data))
            zf.writestr(f"Export DynamicApp/Model_Formulas_and_Matrices{suffix}.tex", m_data["full_tex"])

    zbuf.seek(0)
    return zbuf.getvalue()


# ==============================================================================
# 6. SESSION STATE INITIALIZATION (OPENS AT STEP 2 BY DEFAULT)
# ==============================================================================
def init_session_state():
    defaults = {
        "student_preset": "2211346 (d1=6, d2=4, d3=3)",
        "custom_reg": "2211346",
        "aero_damp": REFINEMENT_PRESETS[2]["aero_damp"],
        "lift": REFINEMENT_PRESETS[2]["lift"],
        "struct": REFINEMENT_PRESETS[2]["struct"],
        "span": REFINEMENT_PRESETS[2]["span"],
        "sweep_b": REFINEMENT_PRESETS[2]["sweep_b"],
        "shape": REFINEMENT_PRESETS[2]["shape"],
        "lam_mag": 30,
        "show_leg": True,
        "color_modes": True,
        "include_svg": False,
    }
    for k, v in defaults.items():
        if k not in st.session_state:
            st.session_state[k] = v


def apply_step_callback(step_idx: int):
    preset = REFINEMENT_PRESETS[step_idx]
    for k, v in preset.items():
        st.session_state[k] = v


def next_step_callback():
    cur_cfg = {k: st.session_state[k] for k in ("aero_damp", "lift", "struct", "span", "sweep_b", "shape")}
    cur_step = match_active_step(cur_cfg)
    nxt = cur_step + 1 if 1 <= cur_step < 4 else 1
    apply_step_callback(nxt)


# ==============================================================================
# 7. MAIN STREAMLIT APPLICATION LAYOUT
# ==============================================================================
def main():
    init_session_state()
    dark_mode = is_dark_theme()
    inject_theme_css(dark_mode)

    st.title("Aeroelasticity dynamicapp")
    st.caption(
        "Interactive web port of `dynamicapp.m` — Fixed planform-mass inertia **A(s)**, "
        "12-point Gauss-Legendre quadrature, smooth eigenvalue tracking, and closed-form matrices."
    )

    # --------------------------------------------------------------------------
    # SIDEBAR: MODEL ASSUMPTIONS, REFINEMENT PROGRESSION & EXPORTS
    # --------------------------------------------------------------------------
    with st.sidebar:
        st.header("Model Assumptions & Results")

        # Student / Registration Number
        stu_choice = st.selectbox(
            "Student / Registration Number:",
            options=list(REG_PRESETS.keys()),
            key="student_preset",
        )
        reg_code = REG_PRESETS[stu_choice]
        if reg_code == "Custom":
            reg_input = st.text_input("Custom Registration (>= 3 digits):", key="custom_reg")
        else:
            reg_input = reg_code

        tmp_solver = AeroelasticSolver(reg_input)
        st.markdown(
            f"<div class='reg-pill'><b>Reg {tmp_solver.reg_str}</b> (d1={tmp_solver.d1}, d2={tmp_solver.d2}, d3={tmp_solver.d3})<br>"
            f"x<sub>f</sub> = {tmp_solver.xf:.3f} m &nbsp;|&nbsp; EI = {tmp_solver.EI:.2e} &nbsp;|&nbsp; GJ = {tmp_solver.GJ:.2e}</div>",
            unsafe_allow_html=True,
        )

        # 6 Interactive Model Assumptions
        st.selectbox("1. Aerodynamic Damping:", options=[1, 2, 3], format_func=lambda x: AERO_DAMP_OPTS[x], key="aero_damp")
        st.selectbox("2. Lift-Curve Slope:", options=[1, 2], format_func=lambda x: LIFT_OPTS[x], key="lift")
        st.selectbox("3. Structural Damping:", options=[1, 2], format_func=lambda x: STRUCT_OPTS[x], key="struct")
        st.selectbox("4. Span Held Constant:", options=[1, 2], format_func=lambda x: SPAN_OPTS[x], key="span")
        st.selectbox("5. Sweep Terms in Aero Damping B:", options=[1, 2], format_func=lambda x: SWEEP_B_OPTS[x], key="sweep_b")
        st.selectbox("6. Assumed Mode Shapes:", options=[1, 2, 3], format_func=lambda x: SHAPE_OPTS[x], key="shape")

        # Sweep |Lambda| slider & display options
        lam_mag = st.slider("7. V-f / V-g Sweep |Λ| [deg]:", min_value=5, max_value=30, step=5, key="lam_mag")
        plot_lams = [-lam_mag, 0, lam_mag]

        c_disp1, c_disp2 = st.columns(2)
        show_leg = c_disp1.checkbox("Show Legends", key="show_leg")
        use_colors = c_disp2.toggle("Mode Colors", key="color_modes")

        # Current config & active refinement step
        cfg = {
            "aero_damp": st.session_state["aero_damp"],
            "lift": st.session_state["lift"],
            "struct": st.session_state["struct"],
            "span": st.session_state["span"],
            "sweep_b": st.session_state["sweep_b"],
            "shape": st.session_state["shape"],
        }
        active_step = match_active_step(cfg)

        st.divider()
        step_title = f"Model Refinement (Active: Step {active_step})" if active_step else "Model Refinement (Custom)"
        st.subheader(step_title)

        s1, s2 = st.columns(2)
        s1.button("Step 1: 2-DoF QS", use_container_width=True,
                  type="primary" if active_step == 1 else "secondary",
                  on_click=apply_step_callback, args=(1,))
        s2.button("Step 2: +Unsteady", use_container_width=True,
                  type="primary" if active_step == 2 else "secondary",
                  on_click=apply_step_callback, args=(2,))

        s3, s4 = st.columns(2)
        s3.button("Step 3: +3-DoF u³", use_container_width=True,
                  type="primary" if active_step == 3 else "secondary",
                  on_click=apply_step_callback, args=(3,))
        s4.button("Step 4: +3D a_w", use_container_width=True,
                  type="primary" if active_step == 4 else "secondary",
                  on_click=apply_step_callback, args=(4,))

        st.button("Next Step ▶", use_container_width=True, on_click=next_step_callback)

        # Separated Export Settings & Download Bundles
        st.divider()
        st.subheader("Export Settings & Downloads")
        include_svg = st.toggle("Vector SVG Plots (OFF = PNG only)", key="include_svg")

        # Run cached solver before building download buttons
        res = run_cached_simulation(
            tmp_solver.reg_str,
            cfg["aero_damp"], cfg["lift"], cfg["struct"],
            cfg["span"], cfg["sweep_b"], cfg["shape"],
        )

        # Single-click ZIP export for current configuration
        if st.button("Prepare Export All (ZIP)", type="primary", use_container_width=True):
            st.session_state["zip_current"] = build_export_zip(
                tmp_solver.reg_str, cfg, plot_lams, show_leg, use_colors, include_svg, batch_all_steps=False
            )
        if "zip_current" in st.session_state:
            st.download_button(
                "⬇ Download Current Export (ZIP)",
                data=st.session_state["zip_current"],
                file_name=f"Export_DynamicApp_Reg{tmp_solver.reg_str}.zip",
                mime="application/zip",
                use_container_width=True,
            )

        if st.button("Prepare All 4 Steps (ZIP)", use_container_width=True):
            st.session_state["zip_steps"] = build_export_zip(
                tmp_solver.reg_str, cfg, plot_lams, show_leg, use_colors, include_svg, batch_all_steps=True
            )
        if "zip_steps" in st.session_state:
            st.download_button(
                "⬇ Download All 4 Steps (ZIP)",
                data=st.session_state["zip_steps"],
                file_name=f"Export_DynamicApp_All4Steps_Reg{tmp_solver.reg_str}.zip",
                mime="application/zip",
                use_container_width=True,
            )

        # Live Summary Table in Sidebar
        st.divider()
        st.subheader("Live Summary Table")
        summary_rows = [
            {
                "Λ [deg]": int(lam),
                "V_div [m/s]": "NaN" if np.isnan(vd) else f"{vd:.2f}",
                "V_flu [m/s]": "NaN" if np.isnan(vf) else f"{vf:.2f}",
            }
            for lam, vd, vf in zip(res["lam_deg"], res["Vdiv"], res["Vflu"])
        ]
        st.dataframe(summary_rows, hide_index=True, use_container_width=True, height=340)

    # --------------------------------------------------------------------------
    # MAIN AREA: 5 WORKSPACE TABS
    # --------------------------------------------------------------------------
    tab1, tab2, tab3, tab4, tab5 = st.tabs([
        "1. Critical Speeds vs Sweep",
        "2. Frequency vs Speed (V-f)",
        "3. Damping Ratio vs Speed (V-g)",
        "4. Assumptions & Trade-offs",
        "5. Formulas & Matrices",
    ])

    # --- TAB 1: CRITICAL SPEEDS ---
    with tab1:
        fig_crit = make_crit_figure(res, show_leg, dark=dark_mode)
        render_svg_plot(fig_crit, "crit", max_width="82%")
        plt.close(fig_crit)
        fig_crit_exp = make_crit_figure(res, show_leg, dark=False)
        dl1, dl2, _ = st.columns([1.2, 1.2, 3])
        dl1.download_button(
            "⬇ Export Critical Speeds (PNG)",
            data=fig_to_bytes(fig_crit_exp, "png"),
            file_name="Critical_Speeds_vs_Sweep_Angle.png",
            mime="image/png",
            use_container_width=True,
        )
        if include_svg:
            dl2.download_button(
                "⬇ Export Critical Speeds (SVG)",
                data=fig_to_bytes(fig_crit_exp, "svg"),
                file_name="Critical_Speeds_vs_Sweep_Angle.svg",
                mime="image/svg+xml",
                use_container_width=True,
            )
        plt.close(fig_crit_exp)

    # --- TAB 2: V-f ---
    with tab2:
        fig_vf = make_vf_figure(res, plot_lams, show_leg, use_colors, dark=dark_mode)
        render_svg_plot(fig_vf, "vf")
        plt.close(fig_vf)
        fig_vf_exp = make_vf_figure(res, plot_lams, show_leg, use_colors, dark=False)
        dl1, dl2, _ = st.columns([1.2, 1.2, 3])
        dl1.download_button(
            f"⬇ Export V-f ({plot_lams}) (PNG)",
            data=fig_to_bytes(fig_vf_exp, "png"),
            file_name="Vf_Sweep_Comparison.png",
            mime="image/png",
            use_container_width=True,
        )
        if include_svg:
            dl2.download_button(
                f"⬇ Export V-f ({plot_lams}) (SVG)",
                data=fig_to_bytes(fig_vf_exp, "svg"),
                file_name="Vf_Sweep_Comparison.svg",
                mime="image/svg+xml",
                use_container_width=True,
            )
        plt.close(fig_vf_exp)

    # --- TAB 3: V-g ---
    with tab3:
        fig_vg = make_vg_figure(res, plot_lams, show_leg, use_colors, dark=dark_mode)
        render_svg_plot(fig_vg, "vg")
        plt.close(fig_vg)
        fig_vg_exp = make_vg_figure(res, plot_lams, show_leg, use_colors, dark=False)
        dl1, dl2, _ = st.columns([1.2, 1.2, 3])
        dl1.download_button(
            f"⬇ Export V-g ({plot_lams}) (PNG)",
            data=fig_to_bytes(fig_vg_exp, "png"),
            file_name="Vg_Sweep_Comparison.png",
            mime="image/png",
            use_container_width=True,
        )
        if include_svg:
            dl2.download_button(
                f"⬇ Export V-g ({plot_lams}) (SVG)",
                data=fig_to_bytes(fig_vg_exp, "svg"),
                file_name="Vg_Sweep_Comparison.svg",
                mime="image/svg+xml",
                use_container_width=True,
            )
        plt.close(fig_vg_exp)

    # --- TAB 4: ASSUMPTIONS & TRADE-OFFS ---
    with tab4:
        ad, li, st_opt, sp, sb, sh = (
            cfg["aero_damp"], cfg["lift"], cfg["struct"],
            cfg["span"], cfg["sweep_b"], cfg["shape"],
        )
        active_idx = {
            ad - 1,
            3 + li - 1,
            5 + st_opt - 1,
            7 + sp - 1,
            9 + sb - 1,
            11 + sh - 1,
            14,
        }

        notes = []
        if ad == 1:
            notes.append("UNPHYSICAL undamped aero (overestimates V_flu; coalescence flutter only)")
        elif ad == 2:
            notes.append("Conservative V_flu (omits unsteady pitch damping)")
        else:
            notes.append("Realistic unsteady strip-theory pitch damping")
        if sh == 1:
            notes.append("OVERESTIMATES V_flu near Λ=0 (2-DoF u² over-stiffens bending by 27%)")
        elif sh == 2:
            notes.append("Well-converged 3-DoF bending-torsion coupling")
        else:
            notes.append("4-DoF softened torsion (sensitivity check)")
        notes.append("Conservative 2D lift (2π)" if li == 1 else "3D tip-relief lift (a_w)")
        notes.append("Conservative ζ=0% damping" if st_opt == 1 else "Realistic ζ=1% proportional damping")
        if sp == 2:
            notes.append("Fixed s0 overestimates swept V_div")
        if sb == 2:
            notes.append("Straight-wing B overestimates swept V_flu")

        step_tag = f"Step {active_step} Preset" if active_step else "Custom Configuration"
        banner_l1 = (
            f"ACTIVE MODEL [{step_tag} | Reg {tmp_solver.reg_str}]: "
            f"{AERO_DAMP_OPTS[ad]} | {LIFT_OPTS[li]} | {STRUCT_OPTS[st_opt]} | "
            f"{SPAN_OPTS[sp]} | {SWEEP_B_OPTS[sb]} | {SHAPE_OPTS[sh]} | Fixed-s Mass A"
        )
        banner_l2 = "FIDELITY & CONSERVATISM: " + "; ".join(notes) + "."

        st.markdown(
            f"<div class='active-banner'><b>{html.escape(banner_l1)}</b><br>{html.escape(banner_l2)}</div>",
            unsafe_allow_html=True,
        )

        fcol1, fcol2 = st.columns([2, 1])
        flt_mode = fcol1.radio(
            "Filter options:",
            options=["All Options (15)", "Active Model Only (7)"],
            horizontal=True,
        )
        only_active = flt_mode.startswith("Active")

        export_lines = [
            "# SWEPT-WING AEROELASTICITY (Web v5) - ASSUMPTIONS & TRADE-OFFS",
            "", banner_l1, banner_l2, "=" * 76, "",
        ]
        cards_html = []
        for idx, (cat, opt, eff, pro, con) in enumerate(TRADEOFF_CATALOG):
            is_act = idx in active_idx
            if only_active and not is_act:
                continue
            card_cls = "assumption-card active" if is_act else "assumption-card"
            badge = "<span class='badge-active'>ACTIVE</span>" if is_act else "<span class='badge-alt'>Alternative</span>"
            cards_html.append(
                f"<div class='{card_cls}'>"
                f"<div class='assumption-hdr'><span>{html.escape(cat)} &mdash; {html.escape(opt)}</span>{badge}</div>"
                f"<div class='assumption-body'>"
                f"<div class='assumption-row'><span class='lbl-eff'>Effect on V_div / V_flu:</span> {html.escape(eff)}</div>"
                f"<div class='assumption-row'><span class='lbl-pro'>Why Choose It:</span> {html.escape(pro)}</div>"
                f"<div class='assumption-row'><span class='lbl-con'>Why Not Choose It:</span> {html.escape(con)}</div>"
                f"</div></div>"
            )
            tag = "[ACTIVE] " if is_act else "[Option] "
            export_lines.extend([
                f"{tag}{cat} | {opt}",
                f"   Effect on V_div / V_flu : {eff}",
                f"   Why Choose It           : {pro}",
                f"   Why Not Choose It       : {con}",
                "",
            ])

        fcol2.download_button(
            "⬇ Export Trade-offs (TXT)",
            data="\n".join(export_lines),
            file_name="Model_Assumptions_and_Tradeoffs.txt",
            mime="text/plain",
            use_container_width=True,
        )
        st.markdown("".join(cards_html), unsafe_allow_html=True)

    # --- TAB 5: FORMULAS & MATRICES ---
    with tab5:
        M = get_matrix_data(cfg, active_step, tmp_solver.reg_str)

        top_l, top_r1, top_r2 = st.columns([2.5, 1.3, 1.0])
        top_l.markdown(f"### Governing Equations & Closed-Form Matrices ({M['step']}, {M['dof']})")
        top_r1.download_button(
            "⬇ Export A4 Vector PDF",
            data=build_formulas_a4_pdf_bytes(M),
            file_name="Model_Formulas_and_Matrices.pdf",
            mime="application/pdf",
            type="primary",
            use_container_width=True,
        )
        top_r2.download_button(
            "⬇ Export .tex",
            data=M["full_tex"],
            file_name="Model_Formulas_and_Matrices.tex",
            mime="application/x-tex",
            use_container_width=True,
        )

        # Card 1: Formulation
        with st.container(border=True):
            st.markdown("<div class='formula-card-title'>1. Governing Aeroelastic Formulation</div>", unsafe_allow_html=True)
            st.latex(M["eom_tex"])
            st.latex(M["ss_tex"])
            st.latex(M["modes_tex"])
            st.latex(M["span_tex"] + r", \qquad " + M["lift_tex"] + r", \qquad r = \frac{x_{A}\sin\Lambda}{s_{0}}, \quad x_{A} = x_{f} - \frac{c}{4}")
            st.latex(r"\det\!\left(\rho V_{\mathrm{div}}^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right) = 0, \qquad \zeta = -\frac{100\,\mathrm{Re}(\lambda)}{|\lambda|} = 0\%, \quad f > 0.1\;\mathrm{Hz}, \quad V_{\mathrm{flu}} < V_{\mathrm{div}}")

        # Card 2: Matrix A
        with st.container(border=True):
            st.markdown(f"<div class='formula-card-title'>2. Structural Inertia Matrix A ({M['dof']}, fixed planform mass on s)</div>", unsafe_allow_html=True)
            st.latex(M["tex_A_block"])
            st.markdown("<div class='formula-note'>Symmetric positive-definite mass matrix integrated on projected span <i>s</i> so semi-wing mass M = msc = 1500 kg stays constant across sweep.</div>", unsafe_allow_html=True)

        # Card 3: Matrices E & D
        with st.container(border=True):
            st.markdown(f"<div class='formula-card-title'>3. Structural Stiffness Matrix E & Structural Damping D ({M['dof']}, beam span s₀)</div>", unsafe_allow_html=True)
            st.latex(M["tex_E_block"])
            st.latex(M["damp_tex"])

        # Card 4: Matrix B
        with st.container(border=True):
            st.markdown(f"<div class='formula-card-title'>4. {html.escape(M['b_title'])}</div>", unsafe_allow_html=True)
            st.latex(M["tex_B_block"])
            st.markdown("<div class='formula-note'>Complete closed-form evaluation with r = x<sub>A</sub> sin(&Lambda;)/s<sub>0</sub>, s = s<sub>0</sub> cos(&Lambda;), c<sub>&Lambda;</sub> = cos(&Lambda;), and C<sub>aero,damp</sub> = &rho; V B.</div>", unsafe_allow_html=True)

        # Card 5: Matrix C_aero
        with st.container(border=True):
            st.markdown(f"<div class='formula-card-title'>5. Aerodynamic Stiffness Matrix C_aero ({M['dof']}, Swept Strip Theory Sec. 7.4)</div>", unsafe_allow_html=True)
            st.latex(M["tex_C_block"])
            st.markdown("<div class='formula-note'>Dynamic-pressure relation (q = &frac12;&rho;V&sup2;): K<sub>aero</sub> = &rho;V&sup2; C<sub>aero</sub> = 2q C<sub>aero</sub> (reduces to Eq. 7.44 for 2-DoF).</div>", unsafe_allow_html=True)

        # Live Overleaf-Ready LaTeX Source Code (built-in copy button in top-right corner)
        with st.expander("LaTeX Source Code (updates live — click copy icon in top-right for Overleaf/Report)", expanded=True):
            st.code(M["full_tex"], language="latex")


if __name__ == "__main__":
    main()
