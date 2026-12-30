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
- Automatic Light/Dark theme detection with seamless dark-mode SVG plots & GIFs
- 6-Tab Web Interface:
  0. Basics: Flutter & Divergence (course-grounded intro + animated GIFs + diagrams)
  1. Critical Speeds vs Sweep (with expandable interpretation & prediction guide)
  2. Frequency vs Speed (V-f) (with expandable interpretation & prediction guide)
  3. Damping Ratio vs Speed (V-g) (with expandable interpretation & prediction guide)
  4. Assumptions & Trade-offs (with expandable guide + boxed ACTIVE cards)
  5. Formulas & Matrices (with expandable guide + live LaTeX + 2-page A4 PDF + .tex)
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

import base64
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
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle

from PIL import Image
import streamlit as st

ICON_PATH = Path(__file__).parent / "logo.png"
LOCAL_FLUTTER_GIF = Path(__file__).parent / "flutter.gif"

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
    """Apply matching light or dark CSS for custom banners, cards, and GIFs."""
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
            .gif-frame {
                width: 100%;
                border-radius: 8px;
                border: 1px solid #323238;
                display: block;
            }
            .gif-caption {
                color: #a1a1aa;
                font-size: 0.84rem;
                margin-top: 6px;
                margin-bottom: 10px;
                line-height: 1.4;
            }
            .basics-card {
                background: #1c1c1f;
                border: 1px solid #323238;
                border-radius: 9px;
                padding: 14px 16px;
                margin-bottom: 12px;
                color: #e4e4e7;
                font-size: 0.94rem;
                line-height: 1.55;
            }
            .basics-card.flutter {
                border-left: 5px solid #f87171;
            }
            .basics-card.divergence {
                border-left: 5px solid #60a5fa;
            }
            .basics-card.why {
                border-left: 5px solid #4ade80;
            }
            .basics-title {
                font-weight: 700;
                font-size: 1.06rem;
                margin-bottom: 6px;
                color: #f4f4f5;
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
            .gif-frame {
                width: 100%;
                border-radius: 8px;
                border: 1px solid #cbd5e1;
                display: block;
            }
            .gif-caption {
                color: #475569;
                font-size: 0.84rem;
                margin-top: 6px;
                margin-bottom: 10px;
                line-height: 1.4;
            }
            .basics-card {
                background: #ffffff;
                border: 1px solid #cbd5e1;
                border-radius: 9px;
                padding: 14px 16px;
                margin-bottom: 12px;
                color: #0f172a;
                font-size: 0.94rem;
                line-height: 1.55;
                box-shadow: 0 1px 2px rgba(15, 23, 42, 0.04);
            }
            .basics-card.flutter {
                border-left: 5px solid #dc2626;
                background: #fffafa;
            }
            .basics-card.divergence {
                border-left: 5px solid #2563eb;
                background: #f8fbff;
            }
            .basics-card.why {
                border-left: 5px solid #16a34a;
                background: #f7fdf9;
            }
            .basics-title {
                font-weight: 700;
                font-size: 1.06rem;
                margin-bottom: 6px;
                color: #0f2a5e;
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
# 4. BASICS TAB ANIMATED GIFS & COURSE-BASED CONCEPT VISUALS
# ==============================================================================
def _naca_airfoil_coords(chord: float = 1.0, ea_frac: float = 0.45, n_pts: int = 50):
    """Return symmetric NACA 0014 airfoil (x, y) centered on the elastic axis (EA)."""
    beta = np.linspace(0.0, np.pi, n_pts)
    xc = 0.5 * (1.0 - np.cos(beta))
    yt = 5.0 * 0.14 * (
        0.2969 * np.sqrt(np.maximum(xc, 0.0))
        - 0.1260 * xc
        - 0.3516 * xc**2
        + 0.2843 * xc**3
        - 0.1015 * xc**4
    )
    x_upper = (xc - ea_frac) * chord
    y_upper = yt * chord
    x_lower = (xc[::-1] - ea_frac) * chord
    y_lower = -yt[::-1] * chord
    return np.concatenate([x_upper, x_lower]), np.concatenate([y_upper, y_lower])


def _transform_airfoil(x0, y0, heave: float, pitch_rad: float):
    """Rotate airfoil nose-up by pitch_rad about EA (0, 0) and shift vertically by heave."""
    # Positive pitch_rad = leading edge (x < 0) moves UP, trailing edge (x > 0) moves DOWN
    cp, sp = np.cos(-pitch_rad), np.sin(-pitch_rad)
    xr = x0 * cp - y0 * sp
    yr = x0 * sp + y0 * cp + heave
    return xr, yr


@st.cache_data(show_spinner=False)
def build_flutter_gif_bytes(dark: bool) -> bytes:
    """Generate an animated GIF of coupled bending-torsion flutter (cross-section + time history)."""
    bg = "#16181e" if dark else "#ffffff"
    panel_bg = "#1e2129" if dark else "#f8fafc"
    fg = "#f1f5f9" if dark else "#0f172a"
    muted = "#94a3b8" if dark else "#64748b"
    foil_fill = "#3b82f6" if dark else "#2563eb"
    foil_edge = "#bfdbfe" if dark else "#1e3a8a"
    red_col = "#f87171" if dark else "#dc2626"
    amber_col = "#fbbf24" if dark else "#d97706"

    x_base, y_base = _naca_airfoil_coords(chord=1.25, ea_frac=0.48)
    ac_x0 = (0.25 - 0.48) * 1.25  # AC ahead of EA

    t_full = np.linspace(0.0, 4.0 * np.pi, 180)
    # Negatively damped self-excited oscillation (Re(lambda) > 0, Im(lambda) != 0)
    env_full = 0.085 * np.exp(0.145 * t_full)
    h_full = env_full * np.sin(2.5 * t_full)
    th_full = 0.62 * env_full * np.sin(2.5 * t_full - 0.45 * np.pi)

    frame_indices = np.linspace(0, len(t_full) - 1, 34, dtype=int)
    frames: list[Image.Image] = []

    with _MPL_LOCK:
        for idx in frame_indices:
            fig = Figure(figsize=(7.6, 3.2), dpi=105, facecolor=bg)
            canvas = FigureCanvasAgg(fig)
            ax1 = fig.add_subplot(1, 2, 1, facecolor=panel_bg)
            ax2 = fig.add_subplot(1, 2, 2, facecolor=panel_bg)

            t_now = t_full[idx]
            h_now = h_full[idx]
            th_now = th_full[idx]

            # Left panel: Airfoil cross-section oscillating in heave + pitch
            for y_arr in (-0.55, 0.0, 0.55):
                ax1.annotate(
                    "", xy=(-0.78, y_arr), xytext=(-1.18, y_arr),
                    arrowprops=dict(arrowstyle="->", color=muted, lw=1.1, alpha=0.65),
                )
            ax1.text(-1.17, 0.72, "Airflow V > V_flu", color=muted, fontsize=8.2, fontweight="bold")

            # Equilibrium reference dashed line
            ax1.axhline(0.0, color=muted, linestyle=":", linewidth=0.9, alpha=0.6)
            ax1.plot([0.0, 0.0], [-0.95, h_now], color=muted, linestyle="--", linewidth=0.9, alpha=0.7)

            xr, yr = _transform_airfoil(x_base, y_base, h_now, th_now)
            ax1.fill(xr, yr, facecolor=foil_fill, edgecolor=foil_edge, alpha=0.78, linewidth=1.4)

            # EA and AC markers
            ac_xr, ac_yr = _transform_airfoil(np.array([ac_x0]), np.array([0.0]), h_now, th_now)
            ax1.plot(0.0, h_now, "o", color=amber_col, markersize=5.5, label="EA (elastic axis)")
            ax1.plot(ac_xr[0], ac_yr[0], "s", color=red_col, markersize=5.0, label="AC (aero centre)")

            ax1.set_xlim(-1.25, 0.95)
            ax1.set_ylim(-0.98, 0.98)
            ax1.set_aspect("equal", adjustable="box")
            ax1.set_xticks([])
            ax1.set_yticks([])
            for sp in ax1.spines.values():
                sp.set_color(muted)
                sp.set_alpha(0.35)
            ax1.set_title("Coupled Bending + Torsion Flutter", color=fg, fontsize=9.6, fontweight="bold")
            leg1 = ax1.legend(loc="lower right", fontsize=7.0, framealpha=0.85)
            leg1.get_frame().set_facecolor(bg)
            leg1.get_frame().set_edgecolor(muted)
            for txt in leg1.get_texts():
                txt.set_color(fg)

            # Right panel: Growing time-history trace
            ax2.axhline(0.0, color=muted, linewidth=0.8, alpha=0.5)
            ax2.plot(t_full, h_full, color=muted, alpha=0.22, linewidth=1.0)
            ax2.plot(t_full[: idx + 1], h_full[: idx + 1], color=red_col, linewidth=1.8, label="Heave h(t)")
            ax2.plot(t_full[: idx + 1], th_full[: idx + 1], color=amber_col, linewidth=1.3, linestyle="--", label="Pitch θ(t)")
            ax2.plot(t_now, h_now, "o", color=red_col, markersize=5.5)
            ax2.set_xlim(0.0, t_full[-1])
            ax2.set_ylim(-0.68, 0.68)
            ax2.set_xlabel("Time t", color=fg, fontsize=8.5)
            ax2.set_ylabel("Amplitude", color=fg, fontsize=8.5)
            ax2.set_xticks([])
            ax2.set_yticks([])
            ax2.grid(True, color=muted, alpha=0.18)
            for sp in ax2.spines.values():
                sp.set_color(muted)
                sp.set_alpha(0.35)
            ax2.set_title("Growing Oscillations (Re(λ)>0, Im(λ)≠0)", color=fg, fontsize=9.4, fontweight="bold")
            leg2 = ax2.legend(loc="upper left", fontsize=7.3, framealpha=0.85)
            leg2.get_frame().set_facecolor(bg)
            leg2.get_frame().set_edgecolor(muted)
            for txt in leg2.get_texts():
                txt.set_color(fg)

            fig.tight_layout(pad=1.0)
            canvas.draw()
            rgba = np.asarray(canvas.buffer_rgba())
            frames.append(Image.fromarray(rgba).convert("RGB"))

    buf = io.BytesIO()
    frames[0].save(
        buf,
        format="GIF",
        save_all=True,
        append_images=frames[1:],
        duration=85,
        loop=0,
        optimize=True,
    )
    buf.seek(0)
    return buf.getvalue()


@st.cache_data(show_spinner=False)
def build_divergence_gif_bytes(dark: bool) -> bytes:
    """Generate an animated GIF of static divergence (monotonic non-oscillatory twist growth)."""
    bg = "#16181e" if dark else "#ffffff"
    panel_bg = "#1e2129" if dark else "#f8fafc"
    fg = "#f1f5f9" if dark else "#0f172a"
    muted = "#94a3b8" if dark else "#64748b"
    foil_fill = "#38bdf8" if dark else "#0284c7"
    foil_edge = "#bae6fd" if dark else "#0c4a6e"
    red_col = "#f87171" if dark else "#dc2626"
    green_col = "#4ade80" if dark else "#16a34a"
    amber_col = "#fbbf24" if dark else "#d97706"

    x_base, y_base = _naca_airfoil_coords(chord=1.25, ea_frac=0.48)
    ac_x0 = (0.25 - 0.48) * 1.25

    t_full = np.linspace(0.0, 1.0, 120)
    # Non-oscillatory monotonic exponential growth (Im(lambda)=0, Re(lambda)>0, zeta=-100%)
    th_div_full = 0.045 * (np.exp(2.75 * t_full) - 0.65)
    th_stable_full = 0.06 + 0.07 * (1.0 - np.exp(-5.0 * t_full))

    frame_indices = np.concatenate([
        np.linspace(0, len(t_full) - 1, 28, dtype=int),
        np.full(5, len(t_full) - 1, dtype=int),  # brief hold at peak twist
    ])
    frames: list[Image.Image] = []

    with _MPL_LOCK:
        for idx in frame_indices:
            fig = Figure(figsize=(7.6, 3.2), dpi=105, facecolor=bg)
            canvas = FigureCanvasAgg(fig)
            ax1 = fig.add_subplot(1, 2, 1, facecolor=panel_bg)
            ax2 = fig.add_subplot(1, 2, 2, facecolor=panel_bg)

            t_now = t_full[idx]
            th_now = th_div_full[idx]

            # Left panel: Airfoil twisting nose-up monotonically under lift L at AC
            for y_arr in (-0.45, 0.0, 0.45):
                ax1.annotate(
                    "", xy=(-0.78, y_arr), xytext=(-1.18, y_arr),
                    arrowprops=dict(arrowstyle="->", color=muted, lw=1.1, alpha=0.65),
                )
            ax1.text(-1.17, 0.72, "Airflow V ≥ V_div", color=muted, fontsize=8.2, fontweight="bold")
            ax1.axhline(0.0, color=muted, linestyle=":", linewidth=0.9, alpha=0.6)

            xr, yr = _transform_airfoil(x_base, y_base, 0.0, th_now)
            ax1.fill(xr, yr, facecolor=foil_fill, edgecolor=foil_edge, alpha=0.78, linewidth=1.4)

            ac_xr, ac_yr = _transform_airfoil(np.array([ac_x0]), np.array([0.0]), 0.0, th_now)
            ax1.plot(0.0, 0.0, "o", color=amber_col, markersize=6.0, label="EA (torsional spring)")
            ax1.plot(ac_xr[0], ac_yr[0], "s", color=red_col, markersize=5.0, label="AC (Lift L acts here)")

            # Growing aerodynamic lift arrow at AC
            lift_len = 0.22 + 0.55 * (th_now / th_div_full[-1])
            ax1.annotate(
                "", xy=(ac_xr[0], ac_yr[0] + lift_len), xytext=(ac_xr[0], ac_yr[0]),
                arrowprops=dict(arrowstyle="->", color=red_col, lw=2.2),
            )
            ax1.text(ac_xr[0] + 0.05, ac_yr[0] + lift_len * 0.65, "ΔL ↑", color=red_col, fontsize=8.8, fontweight="bold")

            ax1.set_xlim(-1.25, 0.95)
            ax1.set_ylim(-0.98, 0.98)
            ax1.set_aspect("equal", adjustable="box")
            ax1.set_xticks([])
            ax1.set_yticks([])
            for sp in ax1.spines.values():
                sp.set_color(muted)
                sp.set_alpha(0.35)
            ax1.set_title("Static Divergence (No Oscillations)", color=fg, fontsize=9.6, fontweight="bold")
            leg1 = ax1.legend(loc="lower right", fontsize=7.0, framealpha=0.85)
            leg1.get_frame().set_facecolor(bg)
            leg1.get_frame().set_edgecolor(muted)
            for txt in leg1.get_texts():
                txt.set_color(fg)

            # Right panel: Monotonic divergence vs stable static equilibrium
            ax2.plot(t_full, th_stable_full, color=green_col, linestyle="--", linewidth=1.3, label="V < V_div (new equilibrium)")
            ax2.plot(t_full, th_div_full, color=muted, alpha=0.22, linewidth=1.0)
            ax2.plot(t_full[: idx + 1], th_div_full[: idx + 1], color=foil_fill, linewidth=2.0, label="V ≥ V_div (twist → ∞)")
            ax2.plot(t_now, th_now, "o", color=red_col, markersize=5.5)
            ax2.set_xlim(0.0, 1.0)
            ax2.set_ylim(0.0, 0.78)
            ax2.set_xlabel("Time t", color=fg, fontsize=8.5)
            ax2.set_ylabel("Twist angle θ(t)", color=fg, fontsize=8.5)
            ax2.set_xticks([])
            ax2.set_yticks([])
            ax2.grid(True, color=muted, alpha=0.18)
            for sp in ax2.spines.values():
                sp.set_color(muted)
                sp.set_alpha(0.35)
            ax2.set_title("Monotonic Growth (Re(λ)>0, Im(λ)=0)", color=fg, fontsize=9.4, fontweight="bold")
            leg2 = ax2.legend(loc="upper left", fontsize=7.3, framealpha=0.85)
            leg2.get_frame().set_facecolor(bg)
            leg2.get_frame().set_edgecolor(muted)
            for txt in leg2.get_texts():
                txt.set_color(fg)

            fig.tight_layout(pad=1.0)
            canvas.draw()
            rgba = np.asarray(canvas.buffer_rgba())
            frames.append(Image.fromarray(rgba).convert("RGB"))

    buf = io.BytesIO()
    frames[0].save(
        buf,
        format="GIF",
        save_all=True,
        append_images=frames[1:],
        duration=95,
        loop=0,
        optimize=True,
    )
    buf.seek(0)
    return buf.getvalue()


def make_basics_overview_figure(dark: bool = False) -> Figure:
    """Create Collar's Triangle + the 3 eigenvalue response regimes from the lectures."""
    fig_bg = (0.0, 0.0, 0.0, 0.0) if dark else "white"
    fg = "#f1f5f9" if dark else "#0f172a"
    muted = "#94a3b8" if dark else "#475569"
    blue_col = "#60a5fa" if dark else "#2563eb"
    red_col = "#f87171" if dark else "#dc2626"
    green_col = "#4ade80" if dark else "#16a34a"
    tri_fill = (0.23, 0.51, 0.96, 0.14) if dark else (0.15, 0.39, 0.92, 0.08)

    fig = Figure(figsize=(11.6, 4.3), dpi=130, facecolor=fig_bg)
    gs = fig.add_gridspec(3, 2, width_ratios=[1.12, 1.0], wspace=0.22, hspace=0.45)

    # Left: Collar's Triangle
    ax_tri = fig.add_subplot(gs[:, 0])
    ax_tri.set_facecolor((0, 0, 0, 0) if dark else "white")
    pts = np.array([[0.50, 0.86], [0.10, 0.16], [0.90, 0.16]])
    ax_tri.add_patch(Polygon(pts, closed=True, facecolor=tri_fill, edgecolor=blue_col, linewidth=2.0))

    # Vertex badges
    for (vx, vy, lbl) in [
        (0.50, 0.91, "Elastic Forces\n(Stiffness E)"),
        (0.10, 0.08, "Aerodynamic Forces\n(C_aero, B)"),
        (0.90, 0.08, "Inertial Forces\n(Mass A)"),
    ]:
        ax_tri.text(
            vx, vy, lbl, ha="center", va="center", fontsize=9.2, fontweight="bold", color=fg,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#1e293b" if dark else "#eff6ff", edgecolor=blue_col, lw=1.1),
        )

    # Edge annotations
    ax_tri.text(0.22, 0.55, "Static Aeroelasticity\n• Divergence\n• Control Reversal",
                ha="center", va="center", fontsize=8.3, color=blue_col, fontweight="bold")
    ax_tri.text(0.78, 0.55, "Structural Dynamics\n• Vibration Modes\n• Natural Frequencies",
                ha="center", va="center", fontsize=8.3, color=muted, fontweight="bold")
    ax_tri.text(0.50, 0.36, "Dynamic Aeroelasticity\nFLUTTER\n(Elastic + Inertial + Aero)",
                ha="center", va="center", fontsize=9.0, color=red_col, fontweight="bold")

    ax_tri.set_xlim(-0.08, 1.08)
    ax_tri.set_ylim(-0.04, 1.06)
    ax_tri.axis("off")
    ax_tri.set_title("Collar's Triangle of Aeroelastic Forces", color=fg, fontsize=10.6, fontweight="bold")

    # Right: 3 Time-Response & Eigenvalue Regimes
    t = np.linspace(0.0, 10.0, 300)
    regimes = [
        (
            "1. Stable (Damped):  Re(λ) < 0,  ζ > 0%",
            np.exp(-0.28 * t) * np.sin(3.0 * t),
            green_col,
            (-1.15, 1.15),
        ),
        (
            "2. Flutter (Unstable Oscillatory):  Re(λ) > 0,  Im(λ) ≠ 0,  −100% < ζ < 0%",
            0.12 * np.exp(0.21 * t) * np.sin(3.0 * t),
            red_col,
            (-1.15, 1.15),
        ),
        (
            "3. Divergence (Non-Oscillatory):  Re(λ) > 0,  Im(λ) = 0,  ζ = −100%",
            0.05 * (np.exp(0.32 * t) - 1.0),
            blue_col,
            (-0.15, 1.35),
        ),
    ]

    for row_i, (title_txt, y_sig, col, ylim) in enumerate(regimes):
        ax = fig.add_subplot(gs[row_i, 1])
        ax.set_facecolor((1.0, 1.0, 1.0, 0.025) if dark else "#f8fafc")
        ax.axhline(0.0, color=muted, linewidth=0.8, alpha=0.5)
        ax.plot(t, y_sig, color=col, linewidth=1.8)
        ax.set_xlim(0.0, 10.0)
        ax.set_ylim(*ylim)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(muted)
            sp.set_alpha(0.35)
        ax.set_title(title_txt, color=fg, fontsize=8.8, fontweight="bold", loc="left", pad=4)

    fig.subplots_adjust(left=0.03, right=0.98, top=0.90, bottom=0.05)
    return fig


def make_sweep_kinematics_figure(dark: bool = False) -> Figure:
    """Visualize forward vs backward sweep bending-torsion coupling (wash-in vs wash-out)."""
    fig_bg = (0.0, 0.0, 0.0, 0.0) if dark else "white"
    fg = "#f1f5f9" if dark else "#0f172a"
    muted = "#94a3b8" if dark else "#475569"
    red_col = "#f87171" if dark else "#dc2626"
    green_col = "#4ade80" if dark else "#16a34a"
    blue_col = "#60a5fa" if dark else "#2563eb"

    fig = Figure(figsize=(10.8, 3.2), dpi=130, facecolor=fig_bg)
    cases = [
        ("Forward Sweep (Λ < 0°)", -25.0, red_col, "Upward bending → Wash-IN (Δα > 0)\nDestabilizing: LOWERS V_div"),
        ("Backward Sweep (Λ > 0°)", 25.0, green_col, "Upward bending → Wash-OUT (Δα < 0)\nStabilizing: RAISES V_div"),
    ]

    for idx, (title_txt, lam_deg, accent, note_txt) in enumerate(cases, start=1):
        ax = fig.add_subplot(1, 2, idx)
        ax.set_facecolor((1.0, 1.0, 1.0, 0.025) if dark else "#f8fafc")

        # Fuselage / clamped root on the left
        ax.add_patch(Rectangle((0.0, -0.55), 0.14, 1.10, facecolor=muted, alpha=0.45, edgecolor=fg, lw=1.0))
        ax.text(0.07, 0.0, "Root", color=fg, fontsize=7.8, ha="center", va="center", rotation=90, fontweight="bold")

        # Swept wing planform (projected semi-span s = 1.0)
        s = 1.0
        c = 0.28
        dx_tip = s * np.tan(np.deg2rad(lam_deg))  # + = aft (down in top-view y), - = forward (up)
        # In top view: airflow comes from TOP (+y) downward (-y) so forward is +y and aft is -y
        y_root_le, y_root_te = 0.14, -0.14
        y_tip_le = y_root_le - dx_tip
        y_tip_te = y_root_te - dx_tip

        wing_poly = np.array([
            [0.14, y_root_le],
            [0.14 + s, y_tip_le],
            [0.14 + s, y_tip_te],
            [0.14, y_root_te],
        ])
        ax.add_patch(Polygon(wing_poly, closed=True, facecolor=accent, alpha=0.22, edgecolor=accent, lw=1.8))

        # Elastic axis (s0 = s / cos Lambda)
        ax.plot([0.14, 0.14 + s], [0.0, -dx_tip], color=fg, linestyle="--", linewidth=1.3, label="Elastic axis (s₀)")

        # Incoming airflow arrows from top
        for x_arr in (0.40, 0.72, 1.02):
            ax.annotate("", xy=(x_arr, 0.56), xytext=(x_arr, 0.86),
                        arrowprops=dict(arrowstyle="->", color=blue_col, lw=1.4))
        ax.text(0.72, 0.90, "Airflow V", color=blue_col, fontsize=8.4, ha="center", fontweight="bold")

        # Projected span dimension line
        ax.annotate("", xy=(1.14, -0.78), xytext=(0.14, -0.78),
                    arrowprops=dict(arrowstyle="<->", color=muted, lw=1.1))
        ax.text(0.64, -0.89, "Projected span s = 7.5 m (const.)", color=muted, fontsize=7.8, ha="center")

        # Physical takeaway box
        ax.text(
            1.24, 0.05, note_txt, color=fg, fontsize=8.5, fontweight="bold", va="center", ha="left",
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#1e293b" if dark else "#ffffff", edgecolor=accent, lw=1.2),
        )

        ax.set_xlim(-0.05, 2.55)
        ax.set_ylim(-0.98, 1.02)
        ax.axis("off")
        ax.set_title(title_txt, color=fg, fontsize=10.2, fontweight="bold")

    fig.tight_layout(pad=0.6)
    return fig


def render_gif_html(gif_bytes: bytes, caption: str, alt: str) -> None:
    """Embed animated GIF bytes cleanly across all Streamlit versions."""
    b64 = base64.b64encode(gif_bytes).decode("ascii")
    st.markdown(
        f"<img class='gif-frame' src='data:image/gif;base64,{b64}' alt='{html.escape(alt)}'/>"
        f"<div class='gif-caption'>{html.escape(caption)}</div>",
        unsafe_allow_html=True,
    )


# ==============================================================================
# 5. PLOTTING & EXPORT HELPERS
# ==============================================================================
DARK_MODE_COLORS = ["#4da6ff", "#ff9f43", "#2ecc71", "#c084fc", "#facc15"]


def _style_axes(ax, dark: bool, show_leg: bool, leg_loc: str = "best", leg_fs: float | None = None):
    """Apply consistent light or neutral-dark styling to a Matplotlib Axes."""
    if dark:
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
    with _MPL_LOCK:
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
    idx = svg.find("<svg")
    if idx != -1:
        svg = svg[idx:]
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


def _fmt_speed(val: float) -> str:
    return "not detected (< 250 m/s)" if np.isnan(val) else f"{val:.2f} m/s"


# ==============================================================================
# 6. FORMULAS, CLOSED-FORM MATRICES, LATEX & 2-PAGE A4 PDF GENERATOR
# ==============================================================================
def get_matrix_data(cfg: dict, active_step: int, reg_str: str) -> dict:
    ad, li, st_opt, sp, sb, sh = (
        cfg["aero_damp"], cfg["lift"], cfg["struct"],
        cfg["span"], cfg["sweep_b"], cfg["shape"],
    )
    dof = {1: "2-DoF", 2: "3-DoF", 3: "4-DoF"}[sh]
    step = f"Step {active_step} Preset" if active_step else "Custom Model"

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

    ibt4 = r"\frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right)"
    ibt5 = r"\frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right)"
    ibt6 = r"\frac{s}{6}\!\left(\frac{c^{2}}{2} - c x_{f}\right)"
    itt3 = r"\frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"
    itt4 = r"\frac{s}{4}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"
    itt5 = r"\frac{s}{5}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"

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
# 7. SESSION STATE INITIALIZATION (OPENS AT STEP 2 BY DEFAULT)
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
# 8. BASICS TAB & COURSE-GROUNDED EXPANDABLE GUIDES
# ==============================================================================
def render_basics_tab(dark_mode: bool) -> None:
    """Render Tab 0: Course-based introduction to Flutter, Divergence & Wing Sweep."""
    st.markdown("### Aeroelasticity Basics — Flutter, Divergence & Wing Sweep")
    st.caption(
        "Grounded in the *Structural Dynamics and Aeroelasticity* course lectures (University of Padova), "
        "Wright & Cooper (*Introduction to Aircraft Aeroelasticity and Loads*), and the Group T project report."
    )

    # Row 1: Animated GIFs side-by-side (Flutter + Divergence)
    gcol1, gcol2 = st.columns(2)
    with gcol1:
        st.markdown(
            "<div class='basics-card flutter'>"
            "<div class='basics-title'>1. What is Flutter? (Dynamic Aeroelasticity)</div>"
            "<b>Flutter</b> is an <b>unstable, self-excited vibration</b> in which a flexible structure extracts "
            "energy from the airstream and can suffer catastrophic structural failure. "
            "Classical <b>binary flutter</b> occurs when aerodynamic forces cause two vibration modes "
            "(such as wing <b>bending</b> and <b>torsion</b>) to couple unfavourably.<br><br>"
            "Above the critical <b>flutter speed (V<sub>flu</sub>)</b>, even a tiny initial disturbance produces "
            "negatively damped oscillations (Re(λ) &gt; 0, Im(λ) ≠ 0, −100% &lt; ζ &lt; 0%) whose amplitude grows "
            "in time until rupture—without needing any external periodic forcing."
            "</div>",
            unsafe_allow_html=True,
        )
        if LOCAL_FLUTTER_GIF.exists():
            render_gif_html(
                LOCAL_FLUTTER_GIF.read_bytes(),
                caption="Uploaded flutter animation (flutter.gif) alongside the coupled bending–torsion physics.",
                alt="Flutter animation",
            )
        else:
            render_gif_html(
                build_flutter_gif_bytes(dark_mode),
                caption=(
                    "Animated wing cross-section above V_flu: bending (heave) and torsion (pitch) couple with a phase "
                    "lag so aerodynamic lift feeds energy into the wing, producing growing oscillations."
                ),
                alt="Animated binary bending-torsion flutter",
            )

    with gcol2:
        st.markdown(
            "<div class='basics-card divergence'>"
            "<div class='basics-title'>2. What is Divergence? (Static Aeroelasticity)</div>"
            "<b>Divergence</b> is a <b>static, non-oscillatory instability</b> driven by the competition between "
            "structural torsional stiffness and destabilizing aerodynamic lift. When a flexible wing twists slightly "
            "nose-up, its angle of incidence increases, generating extra lift ΔL ahead of the elastic axis, which "
            "twists the wing even further.<br><br>"
            "Below the <b>divergence speed (V<sub>div</sub>)</b>, the wing settles at a new static equilibrium. "
            "At V = V<sub>div</sub>, the negative aerodynamic stiffness cancels the structural stiffness "
            "(det(ρV²<b>C</b><sub>aero</sub> + <b>E</b>) = 0): effective stiffness drops to zero, Im(λ) = 0, "
            "Re(λ) &gt; 0 (ζ = −100%), and the wing twists monotonically toward structural failure without oscillating."
            "</div>",
            unsafe_allow_html=True,
        )
        render_gif_html(
            build_divergence_gif_bytes(dark_mode),
            caption=(
                "Animated wing cross-section at V ≥ V_div: extra lift ΔL at the aerodynamic centre (AC) ahead of the "
                "elastic axis (EA) overwhelms torsional stiffness, causing monotonic non-oscillatory twist growth."
            ),
            alt="Animated static divergence",
        )

    # Row 2: Collar's Triangle & Stability Regimes SVG
    st.markdown("#### Collar's Triangle & Stability Regimes (Eigenvalue View)")
    fig_basics = make_basics_overview_figure(dark=dark_mode)
    render_svg_plot(fig_basics, "basics_overview", max_width="96%")
    plt.close(fig_basics)

    # Row 3: Why Study Them + Key Course Insights
    wcol1, wcol2 = st.columns(2)
    with wcol1:
        st.markdown(
            "<div class='basics-card why'>"
            "<div class='basics-title'>3. Why Must Engineers Study Flutter &amp; Divergence?</div>"
            "<ul>"
            "<li><b>Sets the safe flight speed limit:</b> An aircraft always accelerates from V = 0, so "
            "whichever instability occurs <b>first</b> — min(V<sub>flu</sub>, V<sub>div</sub>) — breaks the wing.</li>"
            "<li><b>Certification requirement (CS-25 / FAR-25):</b> In modern aircraft, <b>flutter</b> usually occurs "
            "before divergence and governs the operational limit, while <b>divergence</b> provides a direct measure "
            "of overall structural stiffness and must still be verified (especially for forward-swept wings).</li>"
            "<li><b>Real-world lessons from class:</b> Neglecting dynamic aeroelastic forces led to the "
            "<b>Tacoma Narrows Bridge</b> collapse; modern manufacturers (e.g., Airbus) combine numerical models "
            "with flight flutter testing to guarantee safe margins.</li>"
            "<li><b>Design levers to prevent instability:</b> Separate interacting natural frequencies (without "
            "pushing a mode close to another aircraft mode like fuselage bending), shift the centre of mass forward "
            "toward the leading edge, move the elastic axis closer to the aerodynamic centre, increase stiffness, "
            "or use composite aeroelastic tailoring (as on the NASA X-29).</li>"
            "</ul>"
            "</div>",
            unsafe_allow_html=True,
        )

    with wcol2:
        st.markdown(
            "<div class='basics-card'>"
            "<div class='basics-title'>4. Key Concepts from the Lectures to Keep in Mind</div>"
            "<ul>"
            "<li><b>Independent of initial incidence θ<sub>0</sub>:</b> Like free vibration normal modes, stability "
            "depends only on the homogeneous system matrices (<b>A</b>, <b>B</b>, <b>D</b>, <b>C</b><sub>aero</sub>, "
            "<b>E</b>)—changing θ<sub>0</sub> alters static deformation but <i>not</i> V<sub>div</sub> or V<sub>flu</sub>.</li>"
            "<li><b>Non-symmetric aerodynamic stiffness:</b> Unlike structural stiffness <b>E</b>, <b>C</b><sub>aero</sub> "
            "is non-symmetric (non-conservative), so flutter can occur even when aerodynamic damping <b>B</b> = <b>0</b>.</li>"
            "<li><b>Modes mix with airspeed:</b> At V = 0, modes are wind-off structural modes. As V increases, "
            "aerodynamic matrices couple them—they are no longer purely bending or purely torsion.</li>"
            "<li><b>Scope of this linear model:</b> Valid for small amplitudes and subsonic flow; nonlinear effects "
            "such as the <i>transonic flutter bucket</i> or cubic-stiffness limit-cycle oscillations are outside "
            "linear strip theory.</li>"
            "</ul>"
            "</div>",
            unsafe_allow_html=True,
        )

    # Row 4: How Wing Sweep Changes the Physics
    st.markdown("#### Why Wing Sweep Matters (Forward vs. Backward Sweep)")
    fig_sweep = make_sweep_kinematics_figure(dark=dark_mode)
    render_svg_plot(fig_sweep, "basics_sweep", max_width="94%")
    plt.close(fig_sweep)

    with st.expander("How to explore the rest of this app (Tabs 1 to 5)", expanded=False):
        st.markdown(
            "- **Tab 1 — Critical Speeds vs Sweep:** Compare $V_{\\mathrm{div}}$ and $V_{\\mathrm{flu}}$ across $\\Lambda \\in [-30^\\circ, +30^\\circ]$ and see which failure occurs first.\n"
            "- **Tab 2 — Frequency vs Speed ($V$–$f$):** Track how modal frequencies approach each other (flutter coupling) or drop to $0\\ \\mathrm{Hz}$ (divergence precursor).\n"
            "- **Tab 3 — Damping Ratio vs Speed ($V$–$g$):** Spot the exact $\\zeta = 0\\%$ flutter crossing and the $+100\\% \\to -100\\%$ static divergence jump.\n"
            "- **Tab 4 — Assumptions & Trade-offs:** Inspect how each simplification in the sidebar shifts conservatism and physical fidelity.\n"
            "- **Tab 5 — Formulas & Matrices:** View the exact closed-form system matrices for your active model and export them as a 2-page A4 vector PDF or Overleaf-ready `.tex`."
        )


def render_tab1_guide(res: dict, cfg: dict, active_step: int) -> None:
    """Expandable course/report guide above Tab 1 (Critical Speeds vs Sweep)."""
    idx0 = int(np.where(res["lam_deg"] == 0)[0][0])
    vdiv0 = res["Vdiv"][idx0]
    vflu0 = res["Vflu"][idx0]
    vdiv_valid = res["Vdiv"][~np.isnan(res["Vdiv"])]
    vflu_valid = res["Vflu"][~np.isnan(res["Vflu"])]

    min_vdiv_txt = f"{np.min(vdiv_valid):.2f} m/s (at Λ = {int(res['lam_deg'][np.nanargmin(res['Vdiv'])])}°)" if vdiv_valid.size else "none < 250 m/s"
    min_vflu_txt = f"{np.min(vflu_valid):.2f} m/s (at Λ = {int(res['lam_deg'][np.nanargmin(res['Vflu'])])}°)" if vflu_valid.size else "none < 250 m/s"

    dof_label = SHAPE_OPTS[cfg["shape"]]
    step_txt = f"Step {active_step}" if active_step else "Custom"

    with st.expander("📖 Guide: What you are looking at, what to focus on & predictions", expanded=False):
        st.markdown(
            f"**What we are looking at:** The two aeroelastic stability boundaries—static **divergence speed** "
            f"$V_{{\\mathrm{{div}}}}$ (blue) and dynamic **flutter speed** $V_{{\\mathrm{{flu}}}}$ (red)—across "
            f"forward ($\\Lambda < 0^\\circ$), unswept ($\\Lambda = 0^\\circ$), and backward ($\\Lambda > 0^\\circ$) sweep angles.\n\n"
            f"**Why it is important:** Because an aircraft accelerates from $V = 0$, whichever critical curve lies "
            f"**lower** at a given sweep angle is the instability encountered first and defines the wing's structural speed limit. "
            f"Any flutter crossing occurring above $V_{{\\mathrm{{div}}}}$ is rejected ($\\mathrm{{NaN}}$) because static divergence "
            f"would already have broken the wing.\n\n"
            f"**What to focus on:**\n"
            f"- **Divergence asymmetry with sweep:** Leading terms in $\\mathbf{{C}}_{{\\mathrm{{aero}}}}$ are proportional to $\\sin\\Lambda$ "
            f"(odd function of $\\Lambda$). Forward sweep couples upward bending with increased streamwise angle of attack (lowering $V_{{\\mathrm{{div}}}}$), "
            f"while backward sweep produces stabilizing wash-out (raising $V_{{\\mathrm{{div}}}}$).\n"
            f"- **Presence or absence of flutter across sweep:** Unlike static divergence (which depends only on $\\det(\\rho V^2\\mathbf{{C}}_{{\\mathrm{{aero}}}}+\\mathbf{{E}})=0$), "
            f"flutter depends on the full dynamic eigenvalue evolution involving $\\mathbf{{A}}, \\mathbf{{B}}, \\mathbf{{D}}, \\mathbf{{C}}_{{\\mathrm{{aero}}}}, \\mathbf{{E}}$.\n"
            f"- **Sensitivity to assumed bending shapes:** Compare **Step 2 (2-DoF)** vs. **Step 3 (3-DoF)** in the sidebar to see how adding cubic bending ($u^3$) transforms the flutter curve while leaving $V_{{\\mathrm{{div}}}}$ comparatively close.\n\n"
            f"**Predictions (Report & Active Model — {step_txt}, {dof_label}):**\n"
            f"- *Course & Report baseline (`Reg 2211346`):* At $\\Lambda = 0^\\circ$, the analytical divergence check gives $V_{{\\mathrm{{div}}}} \\approx 169\\ \\mathrm{{m/s}}$. "
            f"In **2-DoF (Step 2)**, $V_{{\\mathrm{{div}}}}$ dips to $\\approx 164.7\\ \\mathrm{{m/s}}$ near $-25^\\circ$ to $-20^\\circ$ and rises steadily to $\\approx 202\\ \\mathrm{{m/s}}$ at $+30^\\circ$, "
            f"while flutter is only detected at large sweep ($\\pm 25^\\circ, \\pm 30^\\circ$) because the single $u^2$ bending shape over-stiffens bending by ~27%. "
            f"Adding cubic bending (**3-DoF, Step 3**) reveals flutter across the **entire** sweep range (e.g., $\\approx 66.38\\ \\mathrm{{m/s}}$ at $\\Lambda = 0^\\circ$).\n"
            f"- *Active calculation right now:* At $\\Lambda = 0^\\circ$: $V_{{\\mathrm{{div}}}} =$ **{_fmt_speed(vdiv0)}**, "
            f"$V_{{\\mathrm{{flu}}}} =$ **{_fmt_speed(vflu0)}**. "
            f"Lowest across sweep: min $V_{{\\mathrm{{div}}}} =$ **{min_vdiv_txt}**; min $V_{{\\mathrm{{flu}}}} =$ **{min_vflu_txt}**."
        )


def render_tab2_guide(res: dict, cfg: dict, plot_lams: list[int]) -> None:
    """Expandable course/report guide above Tab 2 (Frequency vs Speed V-f)."""
    lam_str = ", ".join(f"{l}°" for l in plot_lams)
    with st.expander("📖 Guide: What you are looking at, what to focus on & predictions", expanded=False):
        st.markdown(
            f"**What we are looking at:** The modal oscillation frequencies $f = |\\mathrm{{Im}}(\\lambda)|/(2\\pi)$ [Hz] "
            f"as a function of airspeed $V$ for three sweep angles simultaneously: **[{lam_str}]** "
            f"(use the sidebar $|\\Lambda|$ slider to inspect other pairs instantaneously).\n\n"
            f"**Why it is important:** At $V = 0$, the curves start at the wind-off structural natural frequencies determined by $\\mathbf{{A}}$ and $\\mathbf{{E}}$. "
            f"As airspeed rises, aerodynamic stiffness and damping couple the coordinates so the modes become **mixed bending–torsion aeroelastic modes** "
            f"(as emphasized in lecture, they are no longer purely bending or purely torsion). The $V$–$f$ diagram reveals how modes interact before flutter "
            f"and when oscillatory stiffness vanishes before divergence.\n\n"
            f"**What to focus on:**\n"
            f"- **Modal frequencies approaching each other (coalescence trend):** When two frequency branches bend toward one another with increasing $V$, "
            f"their modal coupling strengthens and binary flutter becomes likely. Remember from lecture: exact touching (coalescence) is *not* strictly required to get flutter.\n"
            f"- **Frequency dropping to $0\\ \\mathrm{{Hz}}$:** When a branch reaches $f = 0\\ \\mathrm{{Hz}}$ ($\\mathrm{{Im}}(\\lambda) = 0$), the mode stops oscillating and splits into two non-oscillatory real roots—"
            f"the direct precursor to **static divergence** (Wright & Cooper Sec. 10.8 / 22.1.5).\n"
            f"- **Forward vs. backward comparison:** Observe how negative sweep ($-{abs(plot_lams[0])}^\\circ$) brings the $0\\ \\mathrm{{Hz}}$ drop earlier than positive sweep ($+{abs(plot_lams[2])}^\\circ$).\n\n"
            f"**Predictions (Lecture & Report):**\n"
            f"- In **2-DoF (Steps 1–2)**, the quadratic $u^2$ bending shape over-stiffens bending (~27%), distorting the wind-off frequency ordering at $\\Lambda = 0^\\circ$ and preventing flutter coalescence near zero sweep.\n"
            f"- Switching to **3-DoF (Steps 3–4)** restores the physical ordering ($f_{{\\mathrm{{bend}}}} < f_{{\\mathrm{{tors}}}}$ at $V=0$), so the first bending and torsion branches clearly converge toward the flutter speed before the higher-speed drop to $0\\ \\mathrm{{Hz}}$ near $V_{{\\mathrm{{div}}}}$.\n"
            f"- Changing **Aerodynamic Damping** ($M_{{\\dot{{\\theta}}}} = 0$ vs. $-1.2$) barely alters the $V$–$f$ frequencies compared with its strong impact on damping in Tab 3."
        )


def render_tab3_guide(res: dict, cfg: dict, plot_lams: list[int]) -> None:
    """Expandable course/report guide above Tab 3 (Damping Ratio vs Speed V-g)."""
    lam_str = ", ".join(f"{l}°" for l in plot_lams)
    status_bits = []
    for l in plot_lams:
        iL = int(np.where(res["lam_deg"] == l)[0][0])
        status_bits.append(f"**Λ = {l}°:** $V_{{\\mathrm{{flu}}}} =$ {_fmt_speed(res['Vflu'][iL])}, $V_{{\\mathrm{{div}}}} =$ {_fmt_speed(res['Vdiv'][iL])}")
    active_readout = " &nbsp;|&nbsp; ".join(status_bits)

    with st.expander("📖 Guide: What you are looking at, what to focus on & predictions", expanded=False):
        st.markdown(
            f"**What we are looking at:** The modal damping ratio $\\zeta = -100\\,\\mathrm{{Re}}(\\lambda)/|\\lambda|$ [%] versus airspeed $V$ "
            f"for **[{lam_str}]**. Positive $\\zeta$ ($\\mathrm{{Re}}(\\lambda) < 0$) means disturbances decay (**stable**); "
            f"negative $\\zeta$ ($\\mathrm{{Re}}(\\lambda) > 0$) means disturbances grow (**unstable**).\n\n"
            f"**Why it is important:** As highlighted in the lectures, the **real part of the eigenvalue** (the sign of $\\zeta$) is the decisive test for aeroelastic stability. "
            f"Even when one mode gains heavy positive damping while another drops below $0\\%$, **they do not cancel each other out**: the single negatively damped mode grows exponentially and breaks the wing.\n\n"
            f"**What to focus on:**\n"
            f"- **Zero-damping crossing (blue dot, $\\zeta = 0\\%$):** The first oscillatory mode ($f > 0.1\\ \\mathrm{{Hz}}$) crossing from positive to negative damping marks the exact **flutter speed $V_{{\\mathrm{{flu}}}}$**.\n"
            f"- **Jump from $+100\\%$ to $-100\\%$ (magenta dashed line & square):** Once a mode hits $f = 0\\ \\mathrm{{Hz}}$, both non-oscillatory real roots sit at $\\zeta = +100\\%$. "
            f"With a slight further speed increase, one real root turns positive—jumping from $+100\\%$ to $-100\\%$ in a single speed step (masked with `NaN` so no vertical artifact is drawn). That crossing is **static divergence $V_{{\\mathrm{{div}}}}$**.\n"
            f"- **Damping assumptions:** Try setting **Aero Damping = None ($\\mathbf{{B}}=0$)** and **Struct. Damping = 0%** to see the lecture's classic symmetric bifurcation—proving non-symmetric aerodynamic stiffness $\\mathbf{{C}}_{{\\mathrm{{aero}}}}$ alone causes flutter!\n\n"
            f"**Predictions (Lecture, Report & Active Panels):**\n"
            f"- Retaining the simplified unsteady pitch-rate derivative ($M_{{\\dot{{\\theta}}}} = -1.2$, Step 2) versus quasi-steady ($M_{{\\dot{{\\theta}}}} = 0$, Step 1) markedly shifts the flutter crossing without moving the magenta divergence line.\n"
            f"- Adding $1\\%$ Rayleigh structural damping slightly raises $V_{{\\mathrm{{flu}}}}$ and suppresses weak damping dips (such as the marginal 2-DoF humps near $\\pm 20^\\circ$).\n"
            f"- *Active markers shown below:* {active_readout}"
        )


def render_tab4_guide(cfg: dict, active_step: int) -> None:
    """Expandable course/report guide above Tab 4 (Assumptions & Trade-offs)."""
    step_txt = f"Step {active_step} Preset" if active_step else "Custom Configuration"
    with st.expander("📖 Guide: What you are looking at, what to focus on & predictions", expanded=False):
        st.markdown(
            f"**What we are looking at:** A complete audit of every modelling assumption implemented in the v5 solver "
            f"(currently **{step_txt}**). The 7 **ACTIVE** choices are highlighted in blue alongside all alternative options, "
            f"documenting how each choice shifts $V_{{\\mathrm{{div}}}}$ and $V_{{\\mathrm{{flu}}}}$, why you would choose it, and what physics it omits.\n\n"
            f"**Why it is important:** In both the course lectures and the project grading rubric, understanding **what you lose when you make a simplifying assumption** "
            f"is just as important as getting numbers out of a script. Different defensible assumptions produce different predictions—knowing whether an option is "
            f"**conservative** (underestimates critical speed) or **unconservative** (overestimates it) is essential for engineering interpretation.\n\n"
            f"**What to focus on:**\n"
            f"- **Static vs. dynamic impact:** Notice which assumptions affect *both* $V_{{\\mathrm{{div}}}}$ and $V_{{\\mathrm{{flu}}}}$ "
            f"(lift-curve slope $a$, constant-span convention $s$ vs. $s_0$, torsion shapes) versus those that affect *only* $V_{{\\mathrm{{flu}}}}$ "
            f"(aerodynamic damping $\\mathbf{{B}}$, structural damping $\\mathbf{{D}}$, sweep terms in $\\mathbf{{B}}$).\n"
            f"- **Why 2-DoF can mislead:** The textbook $u^2$ bending shape over-stiffens bending by ~27%, masking straight-wing flutter completely.\n"
            f"- **Fixed-planform mass $\\mathbf{{A}}(s)$:** Keeps semi-wing mass constant ($msc = 1500\\ \\mathrm{{kg}}$) when projected span $s = 7.5\\ \\mathrm{{m}}$ is held fixed.\n\n"
            f"**Predictions:** Click through **Step 1 → Step 2 → Step 3 → Step 4** in the sidebar while watching the blue **ACTIVE** banner to trace "
            f"the full refinement story from the report: *Quasi-steady 2-DoF* → *+Unsteady $M_{{\\dot{{\\theta}}}}=-1.2$* → *+3-DoF cubic bending $u^3$* → *+3D finite-wing lift $a_w$*."
        )


def render_tab5_guide(M: dict) -> None:
    """Expandable course/report guide above Tab 5 (Formulas & Matrices)."""
    with st.expander("📖 Guide: What you are looking at, what to focus on & predictions", expanded=False):
        st.markdown(
            f"**What we are looking at:** The exact mathematical system assembled by the solver for the active model "
            f"(**{M['step']}, {M['dof']}**): the coupled equations of motion, first-order state-space matrix $\\mathbf{{M}}_{{\\mathrm{{ss}}}}$, "
            f"assumed Rayleigh–Ritz shapes, and the **complete closed-form** matrices $\\mathbf{{A}}$, $\\mathbf{{E}}$, $\\mathbf{{D}}$, $\\mathbf{{B}}$, and $\\mathbf{{C}}_{{\\mathrm{{aero}}}}$ "
            f"(evaluated in the solver to machine precision via 12-point Gauss–Legendre quadrature).\n\n"
            f"**Why it is important:** Inspecting the algebraic structure of the matrices directly explains *why* the plots in Tabs 1–3 behave the way they do, "
            f"and lets you verify analytical limits against Wright & Cooper (Eqs. 7.42, 7.44, 7.45, 10.8, 10.9, 10.14) and the lecture derivations.\n\n"
            f"**What to focus on:**\n"
            f"- **Symmetry vs. non-symmetry:** Structural matrices $\\mathbf{{A}}$ and $\\mathbf{{E}}$ are symmetric positive-definite (always stable at $V=0$), "
            f"whereas aerodynamic stiffness $\\mathbf{{C}}_{{\\mathrm{{aero}}}}$ is **non-symmetric**—that non-conservative coupling allows energy extraction from the airflow (flutter).\n"
            f"- **Sweep terms ($\\sin\\Lambda$ and $r = x_A\\sin\\Lambda/s_0$):** Notice how odd powers of $\\sin\\Lambda$ in $\\mathbf{{C}}_{{\\mathrm{{aero}}}}$ flip sign between forward and backward sweep, driving the divergence asymmetry.\n"
            f"- **Span scaling ($s$ vs. $s_0$):** Inertia $\\mathbf{{A}}$ scales with projected span $s$, whereas beam stiffness $\\mathbf{{E}}$ scales with $1/s_0^3$ (bending) and $1/s_0$ (torsion)—so sweeping the wing while keeping $s$ constant lengthens and softens the structural beam $s_0 = s/\\cos\\Lambda$.\n\n"
            f"**Predictions (Analytical Verification):**\n"
            f"- Setting $\\Lambda = 0^\\circ$ gives $s_\\Lambda = 0$, $c_\\Lambda = 1$, $r = 0$, and $s_0 = s$: the swept matrices collapse identically to the textbook straight-wing system, "
            f"recovering the closed-form divergence formula $q_{{\\mathrm{{div}}}} = \\frac{{3GJ}}{{c s^2 a x_A}}$ ($V_{{\\mathrm{{div}}}} \\approx 169\\ \\mathrm{{m/s}}$ for `Reg 2211346`)."
        )


# ==============================================================================
# 9. MAIN STREAMLIT APPLICATION LAYOUT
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

        st.divider()
        st.subheader("Export Settings & Downloads")
        include_svg = st.toggle("Vector SVG Plots (OFF = PNG only)", key="include_svg")

        res = run_cached_simulation(
            tmp_solver.reg_str,
            cfg["aero_damp"], cfg["lift"], cfg["struct"],
            cfg["span"], cfg["sweep_b"], cfg["shape"],
        )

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
    # MAIN AREA: 6 WORKSPACE TABS (NEW BASICS TAB + 5 INTERACTIVE ANALYSIS TABS)
    # --------------------------------------------------------------------------
    tab0, tab1, tab2, tab3, tab4, tab5 = st.tabs([
        "0. Basics: Flutter & Divergence",
        "1. Critical Speeds vs Sweep",
        "2. Frequency vs Speed (V-f)",
        "3. Damping Ratio vs Speed (V-g)",
        "4. Assumptions & Trade-offs",
        "5. Formulas & Matrices",
    ])

    # --- TAB 0: BASICS (FLUTTER, DIVERGENCE & WING SWEEP) ---
    with tab0:
        render_basics_tab(dark_mode)

    # --- TAB 1: CRITICAL SPEEDS ---
    with tab1:
        render_tab1_guide(res, cfg, active_step)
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
        render_tab2_guide(res, cfg, plot_lams)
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
        render_tab3_guide(res, cfg, plot_lams)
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
        render_tab4_guide(cfg, active_step)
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
        render_tab5_guide(M)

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