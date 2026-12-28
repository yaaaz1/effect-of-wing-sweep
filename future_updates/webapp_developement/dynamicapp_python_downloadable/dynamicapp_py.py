"""
dynamicapp_py.py
Interactive Swept-Wing Aeroelasticity Application (Python Port of dynamicapp.m v5)

Features:
  - Exact v5 solver parity:
      * Fixed planform-mass inertia matrix A = m * s * A_shape
      * 12-point Gauss-Legendre quadrature over u in [0, 1]
      * 2-DoF, 3-DoF, and 4-DoF assumed mode shapes
      * Smooth eigenvalue tracking via scipy.optimize.linear_sum_assignment
        (equivalent to MATLAB's matchpairs)
      * NaN divergence jump masking for clean V-g curves
      * Linear interpolation for V_div and V_flu, undamped noise guard
        (f > 0.1 Hz, tol_damp = 1e-6 %), and post-divergence flutter rejection
  - Opens directly at Step 2 (2-DoF, Unsteady Mthetadot = -1.2, 2D 2*pi, z = 1%)
  - 5-Tab GUI matching dynamicapp.m:
      1. Critical Speeds vs Sweep
      2. Frequency vs Speed (V-f)
      3. Damping Ratio vs Speed (V-g)
      4. Assumptions & Trade-offs (filterable multi-line summary)
      5. Formulas & Matrices (live LaTeX rendering + copyable .tex source)
  - Separated Vector SVG toggle (default OFF: PNG only) & colored Export All button
  - All exports saved (and overwritten) inside 'Export DynamicApp/' next to this .py file

Requirements:
  pip install numpy scipy matplotlib
  (tkinter is included with standard Python installations)

Run:
  python dynamicapp_py.py
"""

from pathlib import Path
import tkinter as tk
from tkinter import ttk, messagebox, scrolledtext

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import linear_sum_assignment

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle


# ==============================================================================
# 1. STATIC CATALOG & CONSTANTS
# ==============================================================================
REG_PRESETS = {
    "2211346 (d1=6, d2=4, d3=3)": "2211346",
    "2210267 (d1=7, d2=6, d3=2)": "2210267",
    "2179511 (d1=1, d2=1, d3=5)": "2179511",
    "2181163 (d1=3, d2=6, d3=1)": "2181163",
    "Custom Registration Number...": "Custom",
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

REFINEMENT_PRESETS = {
    1: dict(aero_damp=2, lift=1, struct=2, span=1, sweep_b=1, shape=1),  # 2-DoF QS, z=1%
    2: dict(aero_damp=3, lift=1, struct=2, span=1, sweep_b=1, shape=1),  # +Unsteady (Default)
    3: dict(aero_damp=3, lift=1, struct=2, span=1, sweep_b=1, shape=2),  # +3-DoF u^3
    4: dict(aero_damp=3, lift=2, struct=2, span=1, sweep_b=1, shape=2),  # +3D a_w
}


# ==============================================================================
# 2. AEROELASTIC SOLVER (EXACT PORT OF dynamicapp.m v5)
# ==============================================================================
class AeroelasticSolver:
    """Core v5 swept-wing binary/multi-DoF aeroelasticity engine."""

    def __init__(self):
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

        self.set_registration("2211346")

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

                # Divergence detection via det(K) / det(E) crossing 0
                det_curr = np.linalg.det(K) / detE
                if iV > 0 and np.isnan(Vdiv[iL]) and det_prev > 0 and det_curr <= 0:
                    Vdiv[iL] = vel[iV - 1] - det_prev * (V - vel[iV - 1]) / (det_curr - det_prev)
                det_prev = det_curr

                # First-order state-space eigenvalue problem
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
                    # col_ind corresponds to previous state index
                    inv_ord = np.argsort(col_ind)
                    lam = lam[row_ind[inv_ord]]
                lam_prev = lam

                re = np.real(lam)
                im = np.imag(lam)
                omega_n = np.sqrt(re**2 + im**2)
                with np.errstate(divide="ignore", invalid="ignore"):
                    damp_curr = np.where(omega_n > 0, -100.0 * re / omega_n, np.nan)
                freq_curr = np.abs(im) / (2.0 * np.pi)

                # Flutter detection: first oscillatory mode (f > 0.1 Hz) crossing 0%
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
            vel=vel, Vdiv=Vdiv, Vflu=Vflu,
            freq_all=freq_all, damp_all=damp_all,
            ndof=ndof, n_states=n_states,
        )


# ==============================================================================
# 3. MAIN TKINTER DESKTOP APPLICATION
# ==============================================================================
class DynamicAppPython(tk.Tk):
    """5-tab interactive desktop application matching dynamicapp.m."""

    EXPORT_FOLDER_NAME = "Export DynamicApp"

    def __init__(self):
        super().__init__()
        self.title("Swept-Wing Binary Aeroelasticity App (Python v5)")
        self.geometry("1440x860")
        self.minsize(1160, 720)
        self.configure(bg="#f3f5f9")

        self.solver = AeroelasticSolver()
        self.results = None
        self.active_step = 2
        self.plot_lams = [-30, 0, 30]
        self.last_latex_code = ""
        self.last_tradeoffs_txt = ""

        # Build UI variables
        self.var_student = tk.StringVar(value="2211346 (d1=6, d2=4, d3=3)")
        self.var_custom_reg = tk.StringVar(value="2211346")
        self.var_reg_info = tk.StringVar(value="")

        self.var_aero_damp = tk.IntVar(value=3)
        self.var_lift = tk.IntVar(value=1)
        self.var_struct = tk.IntVar(value=2)
        self.var_span = tk.IntVar(value=1)
        self.var_sweep_b = tk.IntVar(value=1)
        self.var_shape = tk.IntVar(value=1)

        self.var_lam_mag = tk.IntVar(value=30)
        self.var_show_leg = tk.BooleanVar(value=True)
        self.var_color_modes = tk.BooleanVar(value=True)
        self.var_include_svg = tk.BooleanVar(value=False)

        self.var_tradeoff_filter = tk.StringVar(value="All Options (15)")
        self.var_tradeoff_font = tk.StringVar(value="Standard (10 pt)")
        self.var_eq_font = tk.StringVar(value="Large")
        self.var_show_latex = tk.BooleanVar(value=True)
        self._tradeoff_wrap_labels = []

        self._build_ui()
        self._update_reg_label()
        self._update_svg_toggle_style()
        self.apply_refinement_step(2, run_now=False)
        self.run_simulation()

    # --------------------------------------------------------------------------
    # EXPORT DIRECTORY HELPER
    # --------------------------------------------------------------------------
    def get_export_dir(self) -> Path:
        base_dir = Path(__file__).resolve().parent
        export_dir = base_dir / self.EXPORT_FOLDER_NAME
        export_dir.mkdir(parents=True, exist_ok=True)
        return export_dir

    # --------------------------------------------------------------------------
    # UI CONSTRUCTION
    # --------------------------------------------------------------------------
    def _build_ui(self):
        main_pane = ttk.PanedWindow(self, orient=tk.HORIZONTAL)
        main_pane.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)

        # Left control panel (scrollable frame)
        left_outer = ttk.LabelFrame(main_pane, text=" Model Assumptions & Results ", padding=6)
        main_pane.add(left_outer, weight=0)

        left_canvas = tk.Canvas(left_outer, width=355, highlightthickness=0, bg="#f8fafc")
        left_scroll = ttk.Scrollbar(left_outer, orient=tk.VERTICAL, command=left_canvas.yview)
        self.left_frame = ttk.Frame(left_canvas, padding=6)
        self.left_frame.bind(
            "<Configure>",
            lambda e: left_canvas.configure(scrollregion=left_canvas.bbox("all")),
        )
        left_canvas.create_window((0, 0), window=self.left_frame, anchor="nw", width=338)
        left_canvas.configure(yscrollcommand=left_scroll.set)
        left_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        left_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        self._build_left_controls(self.left_frame)

        # Right 5-tab notebook
        self.notebook = ttk.Notebook(main_pane)
        main_pane.add(self.notebook, weight=1)

        self._build_tab_crit()
        self._build_tab_vf()
        self._build_tab_vg()
        self._build_tab_tradeoffs()
        self._build_tab_equations()

    def _add_dropdown(self, parent, label_text, var, options, on_change):
        ttk.Label(parent, text=label_text).pack(anchor="w", pady=(4, 1))
        labels = [o[0] for o in options]
        val_map = {o[0]: o[1] for o in options}
        inv_map = {o[1]: o[0] for o in options}

        str_var = tk.StringVar(value=inv_map[var.get()])
        cb = ttk.Combobox(parent, textvariable=str_var, values=labels, state="readonly")
        cb.pack(fill=tk.X, pady=(0, 2))

        def _selected(_evt=None):
            var.set(val_map[str_var.get()])
            on_change()

        cb.bind("<<ComboboxSelected>>", _selected)
        return cb, str_var, inv_map

    def _build_left_controls(self, f):
        # Student / Registration number
        ttk.Label(f, text="Student / Registration Number:", font=("Segoe UI", 9, "bold")).pack(anchor="w")
        cb_stu = ttk.Combobox(f, textvariable=self.var_student, values=list(REG_PRESETS.keys()), state="readonly")
        cb_stu.pack(fill=tk.X, pady=(2, 2))
        cb_stu.bind("<<ComboboxSelected>>", self._on_student_changed)

        self.ent_custom_reg = ttk.Entry(f, textvariable=self.var_custom_reg, state="disabled")
        self.ent_custom_reg.pack(fill=tk.X, pady=(0, 2))
        self.ent_custom_reg.bind("<Return>", lambda _e: self._on_custom_reg_changed())

        ttk.Label(f, textvariable=self.var_reg_info, font=("Segoe UI", 8), foreground="#475569").pack(anchor="w", pady=(0, 4))

        # 6 assumption dropdowns
        self.dd_refs = {}
        self.dd_refs["aero_damp"] = self._add_dropdown(
            f, "1. Aerodynamic Damping:", self.var_aero_damp,
            [("None (B = 0)", 1), ("Quasi-steady (Mthetadot = 0)", 2), ("Unsteady (Mthetadot = -1.2)", 3)],
            self._on_assumption_changed,
        )
        self.dd_refs["lift"] = self._add_dropdown(
            f, "2. Lift-Curve Slope:", self.var_lift,
            [("2D Theoretical (2*pi)", 1), ("3D Finite Wing (a_w)", 2)],
            self._on_assumption_changed,
        )
        self.dd_refs["struct"] = self._add_dropdown(
            f, "3. Structural Damping:", self.var_struct,
            [("None (z = 0%)", 1), ("Proportional (z = 1%)", 2)],
            self._on_assumption_changed,
        )
        self.dd_refs["span"] = self._add_dropdown(
            f, "4. Span Held Constant:", self.var_span,
            [("Projected span (s = 7.5 m)", 1), ("Structural span (s0 = 7.5 m)", 2)],
            self._on_assumption_changed,
        )
        self.dd_refs["sweep_b"] = self._add_dropdown(
            f, "5. Sweep Terms in Aero Damping B:", self.var_sweep_b,
            [("Yes (Consistent swept B)", 1), ("No (Straight-wing B with s0)", 2)],
            self._on_assumption_changed,
        )
        self.dd_refs["shape"] = self._add_dropdown(
            f, "6. Assumed Mode Shapes:", self.var_shape,
            [
                ("2-DoF (u^2 bend, u twist)", 1),
                ("3-DoF (+u^3 bend, u twist)", 2),
                ("4-DoF (+u^3 bend, +u^2 twist)", 3),
            ],
            self._on_assumption_changed,
        )

        # Refresh button
        btn_refresh = tk.Button(
            f, text="Refresh / Recalculate Model", font=("Segoe UI", 9, "bold"),
            bg="#e3f5e8", fg="#0f5929", relief="groove",
            command=self._on_refresh_clicked,
        )
        btn_refresh.pack(fill=tk.X, pady=(6, 6))

        # |Lambda| slider
        self.lbl_lam = ttk.Label(f, text="7. V-f / V-g Sweep |Lambda|: 30 deg ([-30, 0, +30])")
        self.lbl_lam.pack(anchor="w")
        scale = ttk.Scale(f, from_=5, to=30, orient=tk.HORIZONTAL, command=self._on_lambda_slide)
        scale.set(30)
        scale.pack(fill=tk.X, pady=(2, 4))

        # Display toggles
        row_disp = ttk.Frame(f)
        row_disp.pack(fill=tk.X, pady=(2, 6))
        ttk.Checkbutton(row_disp, text="Show Legends", variable=self.var_show_leg, command=self._update_plots).pack(side=tk.LEFT)
        self.btn_colors = ttk.Checkbutton(
            row_disp, text="Mode Colors: ON", variable=self.var_color_modes, command=self._on_color_modes_toggled
        )
        self.btn_colors.pack(side=tk.RIGHT)

        # Model Refinement Progression (opens at Step 2)
        self.lbl_step = ttk.Label(f, text="Model Refinement Progression (Active: Step 2)", font=("Segoe UI", 9, "bold"))
        self.lbl_step.pack(anchor="w", pady=(4, 2))

        grid_steps = ttk.Frame(f)
        grid_steps.pack(fill=tk.X)
        step_names = ["Step 1: 2-DoF QS", "Step 2: +Unsteady", "Step 3: +3-DoF u^3", "Step 4: +3D a_w"]
        self.step_buttons = {}
        for idx, name in enumerate(step_names, start=1):
            b = tk.Button(
                grid_steps, text=name, font=("Segoe UI", 8), relief="groove",
                command=lambda k=idx: self.apply_refinement_step(k, run_now=True),
            )
            b.grid(row=(idx - 1) // 2, column=(idx - 1) % 2, sticky="ew", padx=2, pady=2)
            self.step_buttons[idx] = b
        grid_steps.columnconfigure(0, weight=1)
        grid_steps.columnconfigure(1, weight=1)

        row_step_act = ttk.Frame(f)
        row_step_act.pack(fill=tk.X, pady=(2, 10))
        ttk.Button(row_step_act, text="Next Step >", command=self._on_next_step).pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(0, 2))
        ttk.Button(row_step_act, text="Export All 4 Steps", command=self._on_export_all_steps).pack(side=tk.RIGHT, fill=tk.X, expand=True, padx=(2, 0))

        # Separated Export Settings & Actions
        ttk.Separator(f, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=(2, 6))
        ttk.Label(f, text="Export Settings & Actions:", font=("Segoe UI", 9, "bold"), foreground="#293d5c").pack(anchor="w", pady=(0, 3))

        self.svg_strip = tk.Frame(f, bg="#f1f5f9", bd=1, relief="solid")
        self.svg_strip.pack(fill=tk.X, pady=(0, 5))
        tk.Label(self.svg_strip, text="Vector SVG Plots:", font=("Segoe UI", 8, "bold italic"), bg="#f1f5f9", fg="#334155").pack(side=tk.LEFT, padx=6, pady=4)
        self.btn_svg_toggle = tk.Button(
            self.svg_strip, text="OFF | PNG Only", font=("Segoe UI", 8, "bold"),
            relief="groove", command=self._on_svg_toggle,
        )
        self.btn_svg_toggle.pack(side=tk.RIGHT, padx=4, pady=3)

        self.btn_export_all = tk.Button(
            f, text="Export All (TXT + PNG + A4 PDF)", font=("Segoe UI", 9, "bold"),
            bg="#1c5cb8", fg="#ffffff", activebackground="#154791", activeforeground="#ffffff",
            relief="flat", pady=5, command=self._on_export_all,
        )
        self.btn_export_all.pack(fill=tk.X, pady=(0, 8))

        # Live Summary Table
        ttk.Label(f, text="Live Summary Table:", font=("Segoe UI", 9, "bold")).pack(anchor="w")
        cols = ("lam", "vdiv", "vflu")
        self.tree_summary = ttk.Treeview(f, columns=cols, show="headings", height=13)
        self.tree_summary.heading("lam", text="Lambda [deg]")
        self.tree_summary.heading("vdiv", text="V_div [m/s]")
        self.tree_summary.heading("vflu", text="V_flu [m/s]")
        for col in cols:
            self.tree_summary.column(col, width=98, anchor="center")
        self.tree_summary.pack(fill=tk.X, pady=(2, 4))

    # --- Tab 1: Critical Speeds ---
    def _build_tab_crit(self):
        tab = ttk.Frame(self.notebook, padding=8)
        self.notebook.add(tab, text="Critical Speeds vs Sweep")
        self.fig_crit = Figure(figsize=(8, 5), dpi=100)
        self.ax_crit = self.fig_crit.add_subplot(111)
        self.canvas_crit = FigureCanvasTkAgg(self.fig_crit, master=tab)
        self.canvas_crit.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.btn_exp_crit = ttk.Button(
            tab, text="Export Critical Speeds (PNG)",
            command=lambda: self._export_single_fig(self.fig_crit, "Critical_Speeds_vs_Sweep_Angle"),
        )
        self.btn_exp_crit.pack(pady=(6, 0))

    # --- Tab 2: V-f ---
    def _build_tab_vf(self):
        tab = ttk.Frame(self.notebook, padding=8)
        self.notebook.add(tab, text="Frequency vs Speed (V-f)")
        self.fig_vf = Figure(figsize=(10, 5), dpi=100)
        self.axes_vf = [self.fig_vf.add_subplot(1, 3, i + 1) for i in range(3)]
        self.canvas_vf = FigureCanvasTkAgg(self.fig_vf, master=tab)
        self.canvas_vf.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.btn_exp_vf = ttk.Button(
            tab, text="Export V-f Comparison (PNG)",
            command=lambda: self._export_single_fig(self.fig_vf, "Vf_Sweep_Comparison"),
        )
        self.btn_exp_vf.pack(pady=(6, 0))

    # --- Tab 3: V-g ---
    def _build_tab_vg(self):
        tab = ttk.Frame(self.notebook, padding=8)
        self.notebook.add(tab, text="Damping Ratio vs Speed (V-g)")
        self.fig_vg = Figure(figsize=(10, 5), dpi=100)
        self.axes_vg = [self.fig_vg.add_subplot(1, 3, i + 1) for i in range(3)]
        self.canvas_vg = FigureCanvasTkAgg(self.fig_vg, master=tab)
        self.canvas_vg.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.btn_exp_vg = ttk.Button(
            tab, text="Export V-g Comparison (PNG)",
            command=lambda: self._export_single_fig(self.fig_vg, "Vg_Sweep_Comparison"),
        )
        self.btn_exp_vg.pack(pady=(6, 0))

    # --- Tab 4: Assumptions & Trade-offs ---
    def _build_tab_tradeoffs(self):
        tab = ttk.Frame(self.notebook, padding=8)
        self.notebook.add(tab, text="Assumptions & Trade-offs")

        # Top dynamic active-model summary banner
        self.txt_banner = tk.Text(
            tab, height=3, wrap="word", bg="#eef5ff", fg="#0f387a",
            font=("Segoe UI", 9, "bold"), relief="solid", bd=1, padx=8, pady=5,
        )
        self.txt_banner.pack(fill=tk.X, pady=(0, 6))
        self.txt_banner.configure(state="disabled")

        # Filter + Text Size + Export toolbar
        bar = ttk.Frame(tab)
        bar.pack(fill=tk.X, pady=(0, 6))

        ttk.Label(bar, text="Show:", font=("Segoe UI", 9, "bold")).pack(side=tk.LEFT, padx=(0, 4))
        cb_f = ttk.Combobox(
            bar, textvariable=self.var_tradeoff_filter,
            values=["All Options (15)", "Active Model Only (7)"], state="readonly", width=21,
        )
        cb_f.pack(side=tk.LEFT, padx=(0, 12))
        cb_f.bind("<<ComboboxSelected>>", lambda _e: self._update_tradeoffs_tab())

        ttk.Label(bar, text="Text Size:", font=("Segoe UI", 9, "bold")).pack(side=tk.LEFT, padx=(0, 4))
        cb_sz = ttk.Combobox(
            bar, textvariable=self.var_tradeoff_font,
            values=["Compact (9 pt)", "Standard (10 pt)", "Large (11 pt)"], state="readonly", width=16,
        )
        cb_sz.pack(side=tk.LEFT)
        cb_sz.bind("<<ComboboxSelected>>", lambda _e: self._update_tradeoffs_tab())

        ttk.Button(bar, text="Export Trade-offs (TXT)", command=self._on_export_tradeoffs).pack(side=tk.RIGHT)

        # Scrollable container for boxed assumption cards
        scroll_host = ttk.Frame(tab)
        scroll_host.pack(fill=tk.BOTH, expand=True)

        self.tradeoffs_canvas = tk.Canvas(scroll_host, highlightthickness=0, bg="#f1f5f9")
        vscroll = ttk.Scrollbar(scroll_host, orient=tk.VERTICAL, command=self.tradeoffs_canvas.yview)
        self.tradeoffs_container = tk.Frame(self.tradeoffs_canvas, bg="#f1f5f9")

        self._tradeoffs_win_id = self.tradeoffs_canvas.create_window(
            (0, 0), window=self.tradeoffs_container, anchor="nw"
        )
        self.tradeoffs_canvas.configure(yscrollcommand=vscroll.set)

        self.tradeoffs_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        vscroll.pack(side=tk.RIGHT, fill=tk.Y)

        def _on_container_cfg(_evt):
            self.tradeoffs_canvas.configure(scrollregion=self.tradeoffs_canvas.bbox("all"))

        def _on_canvas_cfg(evt):
            w = max(480, evt.width - 12)
            self.tradeoffs_canvas.itemconfigure(self._tradeoffs_win_id, width=w)
            wrap_w = max(320, w - 44)
            for lbl in self._tradeoff_wrap_labels:
                if lbl.winfo_exists():
                    lbl.configure(wraplength=wrap_w)

        self.tradeoffs_container.bind("<Configure>", _on_container_cfg)
        self.tradeoffs_canvas.bind("<Configure>", _on_canvas_cfg)
        self._bind_mousewheel(self.tradeoffs_canvas, self.tradeoffs_canvas)

    # --- Tab 5: Formulas & Matrices ---
    def _build_tab_equations(self):
        tab = ttk.Frame(self.notebook, padding=8)
        self.notebook.add(tab, text="Formulas & Matrices")

        # Vertically & horizontally scrollable stack of 5 boxed LaTeX cards
        scroll_host = ttk.Frame(tab)
        scroll_host.pack(fill=tk.BOTH, expand=True)

        self.eq_canvas = tk.Canvas(scroll_host, highlightthickness=0, bg="#eef2f7")
        eq_vscroll = ttk.Scrollbar(scroll_host, orient=tk.VERTICAL, command=self.eq_canvas.yview)
        eq_hscroll = ttk.Scrollbar(scroll_host, orient=tk.HORIZONTAL, command=self.eq_canvas.xview)

        self.eq_cards_frame = tk.Frame(self.eq_canvas, bg="#eef2f7", padx=8, pady=8)
        self.eq_canvas.create_window((0, 0), window=self.eq_cards_frame, anchor="nw")
        self.eq_canvas.configure(yscrollcommand=eq_vscroll.set, xscrollcommand=eq_hscroll.set)

        self.eq_canvas.grid(row=0, column=0, sticky="nsew")
        eq_vscroll.grid(row=0, column=1, sticky="ns")
        eq_hscroll.grid(row=1, column=0, sticky="ew")
        scroll_host.rowconfigure(0, weight=1)
        scroll_host.columnconfigure(0, weight=1)

        self.eq_cards_frame.bind(
            "<Configure>",
            lambda _e: self.eq_canvas.configure(scrollregion=self.eq_canvas.bbox("all")),
        )
        self._bind_mousewheel(self.eq_canvas, self.eq_canvas)

        # Create 5 dedicated Figure cards: Formulation, A, E&D, B, C_aero
        self.eq_figs = {}
        self.eq_canvases = {}
        for key, (fw, fh) in [
            ("form", (11.2, 5.2)),
            ("A", (11.2, 3.0)),
            ("ED", (11.2, 3.2)),
            ("B", (11.2, 3.5)),
            ("C", (11.2, 3.8)),
        ]:
            card = tk.Frame(self.eq_cards_frame, bg="#ffffff", bd=1, relief="solid",
                            highlightbackground="#cbd5e1", highlightthickness=1)
            card.pack(fill=tk.X, pady=(0, 10))
            fig = Figure(figsize=(fw, fh), dpi=100, facecolor="white")
            canvas = FigureCanvasTkAgg(fig, master=card)
            widget = canvas.get_tk_widget()
            widget.pack(fill=tk.BOTH, expand=True)
            self._bind_mousewheel(widget, self.eq_canvas)
            self.eq_figs[key] = fig
            self.eq_canvases[key] = canvas

        # Toolbar: View Font + Unified 2-page A4 PDF Export
        bar = ttk.Frame(tab)
        bar.pack(fill=tk.X, pady=(6, 4))
        ttk.Label(bar, text="View Font:", font=("Segoe UI", 9, "bold")).pack(side=tk.LEFT, padx=(0, 4))
        cb_font = ttk.Combobox(
            bar, textvariable=self.var_eq_font,
            values=["Standard", "Large", "Extra Large"], state="readonly", width=13,
        )
        cb_font.pack(side=tk.LEFT)
        cb_font.bind("<<ComboboxSelected>>", lambda _e: self._update_equations_tab())

        btn_pdf = tk.Button(
            bar, text="Export Formulas & Matrices (A4 PDF)", font=("Segoe UI", 9, "bold"),
            bg="#d9eaff", fg="#0d4099", relief="groove", padx=10,
            command=self._on_export_eq_pdf,
        )
        btn_pdf.pack(side=tk.RIGHT)

        # Live LaTeX source code bar
        lbar = ttk.Frame(tab)
        lbar.pack(fill=tk.X, pady=(2, 2))
        ttk.Label(
            lbar,
            text="LaTeX Source Code (updates live with active assumptions — ready for Overleaf/Report):",
            font=("Segoe UI", 9, "bold"), foreground="#0f387a",
        ).pack(side=tk.LEFT)

        self.btn_toggle_latex = ttk.Button(lbar, text="Hide LaTeX", width=11, command=self._on_toggle_latex)
        self.btn_toggle_latex.pack(side=tk.RIGHT, padx=(4, 0))
        ttk.Button(lbar, text="Export .tex", width=11, command=self._on_export_tex).pack(side=tk.RIGHT, padx=(4, 0))
        ttk.Button(lbar, text="Copy LaTeX", width=11, command=self._on_copy_latex).pack(side=tk.RIGHT, padx=(4, 0))

        self.txt_latex = scrolledtext.ScrolledText(tab, height=7, wrap="none", font=("Courier New", 9), bg="#f8fafc")
        self.txt_latex.pack(fill=tk.X)

    def _bind_mousewheel(self, widget, target_canvas):
        """Enable smooth vertical mouse-wheel scrolling when hovering over a canvas or its children."""
        def _on_wheel(event):
            if event.delta:
                target_canvas.yview_scroll(int(-1 * (event.delta / 120)), "units")
            elif getattr(event, "num", None) == 4:
                target_canvas.yview_scroll(-3, "units")
            elif getattr(event, "num", None) == 5:
                target_canvas.yview_scroll(3, "units")

        widget.bind("<MouseWheel>", _on_wheel, add="+")
        widget.bind("<Button-4>", _on_wheel, add="+")
        widget.bind("<Button-5>", _on_wheel, add="+")

    def _on_toggle_latex(self):
        if self.var_show_latex.get():
            self.var_show_latex.set(False)
            self.btn_toggle_latex.configure(text="Show LaTeX")
            self.txt_latex.pack_forget()
        else:
            self.var_show_latex.set(True)
            self.btn_toggle_latex.configure(text="Hide LaTeX")
            self.txt_latex.pack(fill=tk.X)

    # --------------------------------------------------------------------------
    # CALLBACKS
    # --------------------------------------------------------------------------
    def _get_cfg(self) -> dict:
        return dict(
            aero_damp=self.var_aero_damp.get(),
            lift=self.var_lift.get(),
            struct=self.var_struct.get(),
            span=self.var_span.get(),
            sweep_b=self.var_sweep_b.get(),
            shape=self.var_shape.get(),
        )

    def _update_reg_label(self):
        s = self.solver
        self.var_reg_info.set(f"d1={s.d1}, d2={s.d2}, d3={s.d3} | xf={s.xf:.3f}m | EI={s.EI:.2e} | GJ={s.GJ:.2e}")

    def _on_student_changed(self, _evt=None):
        code = REG_PRESETS[self.var_student.get()]
        if code == "Custom":
            self.ent_custom_reg.configure(state="normal")
            self.solver.set_registration(self.var_custom_reg.get())
        else:
            self.ent_custom_reg.configure(state="disabled")
            self.var_custom_reg.set(code)
            self.solver.set_registration(code)
        self._update_reg_label()
        self.run_simulation()

    def _on_custom_reg_changed(self):
        self.solver.set_registration(self.var_custom_reg.get())
        self._update_reg_label()
        self.run_simulation()

    def _on_assumption_changed(self):
        self._sync_step_highlight()
        self.run_simulation()

    def _on_refresh_clicked(self):
        code = REG_PRESETS[self.var_student.get()]
        self.solver.set_registration(self.var_custom_reg.get() if code == "Custom" else code)
        self._update_reg_label()
        self._sync_step_highlight()
        self.run_simulation()

    def apply_refinement_step(self, step_idx: int, run_now: bool = True):
        preset = REFINEMENT_PRESETS[step_idx]
        self.var_aero_damp.set(preset["aero_damp"])
        self.var_lift.set(preset["lift"])
        self.var_struct.set(preset["struct"])
        self.var_span.set(preset["span"])
        self.var_sweep_b.set(preset["sweep_b"])
        self.var_shape.set(preset["shape"])

        for key, (_cb, str_var, inv_map) in self.dd_refs.items():
            str_var.set(inv_map[preset[key]])

        self._sync_step_highlight()
        if run_now:
            self.run_simulation()

    def _sync_step_highlight(self):
        cfg = self._get_cfg()
        matched = 0
        for k, p in REFINEMENT_PRESETS.items():
            if cfg == p:
                matched = k
                break
        self.active_step = matched
        self.lbl_step.configure(
            text=f"Model Refinement Progression (Active: Step {matched})" if matched else "Model Refinement Progression (Custom)"
        )
        for k, btn in self.step_buttons.items():
            if k == matched:
                btn.configure(bg="#d9eaff", fg="#0d4099", font=("Segoe UI", 8, "bold"))
            else:
                btn.configure(bg="#f5f5f5", fg="#262626", font=("Segoe UI", 8, "normal"))

    def _on_next_step(self):
        nxt = self.active_step + 1 if 1 <= self.active_step < 4 else 1
        self.apply_refinement_step(nxt, run_now=True)

    def _on_lambda_slide(self, val):
        snapped = int(round(float(val) / 5.0) * 5)
        snapped = max(5, min(30, snapped))
        if snapped == self.var_lam_mag.get():
            return
        self.var_lam_mag.set(snapped)
        self.plot_lams = [-snapped, 0, snapped]
        self.lbl_lam.configure(text=f"7. V-f / V-g Sweep |Lambda|: {snapped} deg ([-{snapped}, 0, +{snapped}])")
        if self.results is not None:
            self._update_plots()

    def _on_color_modes_toggled(self):
        self.btn_colors.configure(text="Mode Colors: ON" if self.var_color_modes.get() else "Mode Colors: OFF")
        self._update_plots()

    def _on_svg_toggle(self):
        self.var_include_svg.set(not self.var_include_svg.get())
        self._update_svg_toggle_style()

    def _update_svg_toggle_style(self):
        if self.var_include_svg.get():
            self.btn_svg_toggle.configure(text="ON | PNG + SVG", bg="#178573", fg="#ffffff")
            self.svg_strip.configure(bg="#e3f7f2")
            self.btn_export_all.configure(text="Export All (TXT + PNG/SVG + PDF)")
            tag = "PNG+SVG"
        else:
            self.btn_svg_toggle.configure(text="OFF | PNG Only", bg="#f7ebd6", fg="#75470d")
            self.svg_strip.configure(bg="#f1f5f9")
            self.btn_export_all.configure(text="Export All (TXT + PNG + PDF)")
            tag = "PNG"

        self.btn_exp_crit.configure(text=f"Export Critical Speeds ({tag})")
        self.btn_exp_vf.configure(text=f"Export V-f Comparison ({tag})")
        self.btn_exp_vg.configure(text=f"Export V-g Comparison ({tag})")

    # --------------------------------------------------------------------------
    # SIMULATION & RENDERING
    # --------------------------------------------------------------------------
    def run_simulation(self):
        self.configure(cursor="watch")
        self.update_idletasks()
        try:
            self.results = self.solver.run(self._get_cfg())
            self._update_summary_table()
            self._update_tradeoffs_tab()
            self._update_equations_tab()
            self._update_plots()
        finally:
            self.configure(cursor="")

    def _update_summary_table(self):
        for row in self.tree_summary.get_children():
            self.tree_summary.delete(row)
        r = self.results
        for lam, vd, vf in zip(self.solver.lam_deg, r["Vdiv"], r["Vflu"]):
            vd_s = "NaN" if np.isnan(vd) else f"{vd:.2f}"
            vf_s = "NaN" if np.isnan(vf) else f"{vf:.2f}"
            self.tree_summary.insert("", tk.END, values=(int(lam), vd_s, vf_s))

    def _update_plots(self):
        if self.results is None:
            return
        r = self.results
        vel = r["vel"]
        ndof = r["ndof"]
        n_states = r["n_states"]
        show_leg = self.var_show_leg.get()
        use_colors = self.var_color_modes.get()
        cmap = matplotlib.colormaps["tab10"]

        # Tab 1: Critical speeds
        ax = self.ax_crit
        ax.clear()
        ax.plot(self.solver.lam_deg, r["Vdiv"], "-bo", linewidth=1.6, markersize=6, label="Divergence speed")
        ax.plot(self.solver.lam_deg, r["Vflu"], "-rs", linewidth=1.6, markersize=6, label="Flutter speed")
        ax.set_title("Divergence and Flutter Speed vs Sweep Angle")
        ax.set_xlabel(r"Sweep angle $\Lambda$ [deg]")
        ax.set_ylabel("Critical speed [m/s]")
        ax.set_xlim(self.solver.lam_deg[0], self.solver.lam_deg[-1])
        ax.grid(True, alpha=0.4)
        if show_leg:
            ax.legend(loc="best")
        self.fig_crit.tight_layout()
        self.canvas_crit.draw_idle()

        # Tabs 2 & 3: V-f and V-g
        for p, lam_val in enumerate(self.plot_lams):
            iL = int(np.where(self.solver.lam_deg == lam_val)[0][0])

            # V-f
            ax_f = self.axes_vf[p]
            ax_f.clear()
            for imode in range(ndof):
                idx_pos = ndof + imode
                idx_neg = ndof - 1 - imode
                col = cmap(imode % 10) if use_colors else "black"
                ax_f.plot(vel, r["freq_all"][idx_pos, :, iL], color=col, linewidth=1.2,
                          label=f"Mode {imode + 1}" if use_colors else ("Modal frequencies" if imode == 0 else None))
                ax_f.plot(vel, r["freq_all"][idx_neg, :, iL], color=col, linewidth=1.2)
            ax_f.set_xlim(0, self.solver.velend)
            ax_f.set_title(rf"Frequency vs Speed ($\Lambda = {lam_val}^\circ$)")
            ax_f.set_xlabel("Air Speed (m/s)")
            ax_f.set_ylabel("Frequency (Hz)" if p == 0 else "")
            ax_f.grid(True, alpha=0.4)
            if show_leg:
                ax_f.legend(loc="best", fontsize=8)

            # V-g with NaN jump masking
            ax_g = self.axes_vg[p]
            ax_g.clear()
            damp_data = r["damp_all"][:, :, iL].copy()
            jump_mask = np.zeros_like(damp_data, dtype=bool)
            jump_mask[:, 1:] = np.abs(np.diff(damp_data, axis=1)) > 50.0
            damp_data[jump_mask] = np.nan

            for imode in range(ndof):
                idx_pos = ndof + imode
                idx_neg = ndof - 1 - imode
                col = cmap(imode % 10) if use_colors else "black"
                ax_g.plot(vel, damp_data[idx_pos, :], color=col, linewidth=1.2,
                          label=f"Mode {imode + 1}" if use_colors else ("Modal damping" if imode == 0 else None))
                ax_g.plot(vel, damp_data[idx_neg, :], color=col, linewidth=1.2)

            ax_g.axhline(0, color="k" if use_colors else "r", linestyle="--" if use_colors else "-", linewidth=1.1)
            if not np.isnan(r["Vflu"][iL]):
                ax_g.plot(r["Vflu"][iL], 0, "bo", markersize=6, label=f"Flutter: V_f = {r['Vflu'][iL]:.2f} m/s")
            if not np.isnan(r["Vdiv"][iL]):
                ax_g.axvline(r["Vdiv"][iL], color="m", linestyle="--", linewidth=1.1)
                ax_g.plot(r["Vdiv"][iL], -100, "ms", markersize=6, label=f"Divergence: V_d = {r['Vdiv'][iL]:.2f} m/s")

            ax_g.set_xlim(0, self.solver.velend)
            ax_g.set_ylim(-105, 105)
            ax_g.set_title(rf"Damping Ratio vs Speed ($\Lambda = {lam_val}^\circ$)")
            ax_g.set_xlabel("Air Speed (m/s)")
            ax_g.set_ylabel("Damping Ratio (%)" if p == 0 else "")
            ax_g.grid(True, alpha=0.4)
            if show_leg:
                ax_g.legend(loc="upper left", fontsize=7.5)

        self.fig_vf.tight_layout()
        self.fig_vg.tight_layout()
        self.canvas_vf.draw_idle()
        self.canvas_vg.draw_idle()

    def _update_tradeoffs_tab(self):
        cfg = self._get_cfg()
        ad, li, st, sp, sb, sh = (
            cfg["aero_damp"], cfg["lift"], cfg["struct"],
            cfg["span"], cfg["sweep_b"], cfg["shape"],
        )
        active_idx = {
            ad - 1,
            3 + li - 1,
            5 + st - 1,
            7 + sp - 1,
            9 + sb - 1,
            11 + sh - 1,
            14,
        }
        aero_n = {1: "No Aero Damp (B=0)", 2: "Quasi-steady (Mthetadot=0)", 3: "Unsteady (Mthetadot=-1.2)"}
        lift_n = {1: "2D 2*pi", 2: "3D a_w"}
        str_n = {1: "z=0%", 2: "z=1%"}
        span_n = {1: "Fixed s=7.5m", 2: "Fixed s0=7.5m"}
        swb_n = {1: "Swept B (cos^3)", 2: "Straight-wing B"}
        shp_n = {1: "2-DoF", 2: "3-DoF", 3: "4-DoF"}

        notes = []
        if ad == 1:
            notes.append("UNPHYSICAL undamped aero (overestimates V_flu; coalescence flutter only)")
        elif ad == 2:
            notes.append("Conservative V_flu (omits unsteady pitch damping)")
        else:
            notes.append("Realistic unsteady strip-theory pitch damping")
        if sh == 1:
            notes.append("OVERESTIMATES V_flu near Lambda=0 (2-DoF u^2 over-stiffens bending by 27%)")
        elif sh == 2:
            notes.append("Well-converged 3-DoF bending-torsion coupling")
        else:
            notes.append("4-DoF softened torsion (sensitivity check)")
        notes.append("Conservative 2D lift (2*pi)" if li == 1 else "3D tip-relief lift (a_w)")
        notes.append("Conservative z=0% damping" if st == 1 else "Realistic z=1% proportional damping")
        if sp == 2:
            notes.append("Fixed s0 overestimates swept V_div")
        if sb == 2:
            notes.append("Straight-wing B overestimates swept V_flu")

        step_tag = f"Step {self.active_step} Preset" if self.active_step else "Custom Configuration"
        line1 = (
            f"ACTIVE MODEL [{step_tag} | Reg {self.solver.reg_str}]: "
            f"{aero_n[ad]} | {lift_n[li]} | {str_n[st]} | "
            f"{span_n[sp]} | {swb_n[sb]} | {shp_n[sh]} | Fixed-s Mass A"
        )
        line2 = "FIDELITY & CONSERVATISM: " + "; ".join(notes) + "."

        self.txt_banner.configure(state="normal")
        self.txt_banner.delete("1.0", tk.END)
        self.txt_banner.insert("1.0", line1 + "\n" + line2)
        self.txt_banner.configure(state="disabled")

        only_active = self.var_tradeoff_filter.get().startswith("Active")
        font_pt = {"Compact (9 pt)": 9, "Standard (10 pt)": 10, "Large (11 pt)": 11}.get(
            self.var_tradeoff_font.get(), 10
        )

        # Clear previous boxed cards
        for child in self.tradeoffs_container.winfo_children():
            child.destroy()
        self._tradeoff_wrap_labels = []

        avail_w = max(560, self.tradeoffs_canvas.winfo_width() - 16)
        wrap_w = max(360, avail_w - 48)

        export_lines = [
            "# SWEPT-WING AEROELASTICITY (Python v5) - ASSUMPTIONS & TRADE-OFFS",
            "", line1, line2, "=" * 76, "",
        ]

        for idx, (cat, opt, eff, pro, con) in enumerate(TRADEOFF_CATALOG):
            is_act = idx in active_idx
            if only_active and not is_act:
                continue

            # Distinct boxed card styling: light blue highlight for active assumptions
            if is_act:
                border_col = "#2563eb"
                hdr_bg = "#d8e9ff"
                hdr_fg = "#0b2d6b"
                body_bg = "#f0f7ff"
                badge_bg, badge_fg, badge_txt = "#1d4ed8", "#ffffff", "ACTIVE"
            else:
                border_col = "#cbd5e1"
                hdr_bg = "#eef2f6"
                hdr_fg = "#1e293b"
                body_bg = "#ffffff"
                badge_bg, badge_fg, badge_txt = "#e2e8f0", "#475569", "Alternative"

            card = tk.Frame(
                self.tradeoffs_container, bg=body_bg,
                highlightbackground=border_col, highlightcolor=border_col,
                highlightthickness=2 if is_act else 1, bd=0,
            )
            card.pack(fill=tk.X, padx=6, pady=5)
            self._bind_mousewheel(card, self.tradeoffs_canvas)

            # Box header strip with light blue highlight on active assumption titles
            hdr = tk.Frame(card, bg=hdr_bg, padx=10, pady=5)
            hdr.pack(fill=tk.X)
            self._bind_mousewheel(hdr, self.tradeoffs_canvas)

            lbl_title = tk.Label(
                hdr, text=f"{cat}   —   {opt}",
                font=("Segoe UI", font_pt, "bold"), bg=hdr_bg, fg=hdr_fg, anchor="w", justify="left",
            )
            lbl_title.pack(side=tk.LEFT, fill=tk.X, expand=True)
            self._bind_mousewheel(lbl_title, self.tradeoffs_canvas)

            lbl_badge = tk.Label(
                hdr, text=f" {badge_txt} ", font=("Segoe UI", max(8, font_pt - 1), "bold"),
                bg=badge_bg, fg=badge_fg, padx=6, pady=1,
            )
            lbl_badge.pack(side=tk.RIGHT, padx=(8, 0))
            self._bind_mousewheel(lbl_badge, self.tradeoffs_canvas)

            # Box body with 3 clearly separated multi-line rows
            body = tk.Frame(card, bg=body_bg, padx=10, pady=6)
            body.pack(fill=tk.X)
            self._bind_mousewheel(body, self.tradeoffs_canvas)

            for lbl_txt, lbl_col, val_txt in [
                ("Effect on V_div / V_flu:", "#0369a1", eff),
                ("Why Choose It:", "#15803d", pro),
                ("Why Not Choose It:", "#b91c1c", con),
            ]:
                row = tk.Frame(body, bg=body_bg)
                row.pack(fill=tk.X, pady=2)
                self._bind_mousewheel(row, self.tradeoffs_canvas)

                l_key = tk.Label(
                    row, text=lbl_txt, font=("Segoe UI", font_pt, "bold"),
                    bg=body_bg, fg=lbl_col, anchor="w",
                )
                l_key.pack(anchor="w")
                self._bind_mousewheel(l_key, self.tradeoffs_canvas)

                l_val = tk.Label(
                    row, text=val_txt, font=("Segoe UI", font_pt),
                    bg=body_bg, fg="#0f172a", anchor="w", justify="left", wraplength=wrap_w,
                )
                l_val.pack(anchor="w", fill=tk.X, padx=(12, 0))
                self._bind_mousewheel(l_val, self.tradeoffs_canvas)
                self._tradeoff_wrap_labels.append(l_val)

            tag = "[ACTIVE] " if is_act else "[Option] "
            export_lines.extend([
                f"{tag}{cat}  |  {opt}",
                f"   Effect on V_div / V_flu : {eff}",
                f"   Why Choose It           : {pro}",
                f"   Why Not Choose It       : {con}",
                "",
            ])

        self.last_tradeoffs_txt = "\n".join(export_lines)
        self.tradeoffs_canvas.yview_moveto(0.0)

    # --------------------------------------------------------------------------
    # TAB 5: CLOSED-FORM MATRICES (MATHTEXT-SAFE RENDERER + FULL LATEX + A4 PDF)
    # --------------------------------------------------------------------------
    def _get_matrix_cells(self, cfg: dict) -> dict:
        """Return mathtext-safe cell grids for A, E, B, C_aero matching dynamicapp.m."""
        ad, li, st, sp, sb, sh = (
            cfg["aero_damp"], cfg["lift"], cfg["struct"],
            cfg["span"], cfg["sweep_b"], cfg["shape"],
        )
        dof = {1: "2-DoF", 2: "3-DoF", 3: "4-DoF"}[sh]
        step = f"Step {self.active_step} Preset" if self.active_step else "Custom Model"

        # Structural Inertia Matrix A (fixed planform mass on s)
        ibt4 = r"$\frac{s}{4}(\frac{c^2}{2} - c x_f)$"
        ibt5 = r"$\frac{s}{5}(\frac{c^2}{2} - c x_f)$"
        ibt6 = r"$\frac{s}{6}(\frac{c^2}{2} - c x_f)$"
        itt3 = r"$\frac{s}{3}(\frac{c^3}{3} - c^2 x_f + x_f^2 c)$"
        itt4 = r"$\frac{s}{4}(\frac{c^3}{3} - c^2 x_f + x_f^2 c)$"
        itt5 = r"$\frac{s}{5}(\frac{c^3}{3} - c^2 x_f + x_f^2 c)$"

        if sh == 1:
            rows_A = [
                [r"$\frac{sc}{5}$", ibt4],
                [ibt4, itt3],
            ]
            rows_E = [
                [r"$\frac{4EI}{s_0^3}$", r"$0$"],
                [r"$0$", r"$\frac{GJ}{s_0}$"],
            ]
        elif sh == 2:
            rows_A = [
                [r"$\frac{sc}{5}$", r"$\frac{sc}{6}$", ibt4],
                [r"$\frac{sc}{6}$", r"$\frac{sc}{7}$", ibt5],
                [ibt4, ibt5, itt3],
            ]
            rows_E = [
                [r"$\frac{4EI}{s_0^3}$", r"$\frac{6EI}{s_0^3}$", r"$0$"],
                [r"$\frac{6EI}{s_0^3}$", r"$\frac{12EI}{s_0^3}$", r"$0$"],
                [r"$0$", r"$0$", r"$\frac{GJ}{s_0}$"],
            ]
        else:
            rows_A = [
                [r"$\frac{sc}{5}$", r"$\frac{sc}{6}$", ibt4, ibt5],
                [r"$\frac{sc}{6}$", r"$\frac{sc}{7}$", ibt5, ibt6],
                [ibt4, ibt5, itt3, itt4],
                [ibt5, ibt6, itt4, itt5],
            ]
            rows_E = [
                [r"$\frac{4EI}{s_0^3}$", r"$\frac{6EI}{s_0^3}$", r"$0$", r"$0$"],
                [r"$\frac{6EI}{s_0^3}$", r"$\frac{12EI}{s_0^3}$", r"$0$", r"$0$"],
                [r"$0$", r"$0$", r"$\frac{GJ}{s_0}$", r"$\frac{GJ}{s_0}$"],
                [r"$0$", r"$0$", r"$\frac{GJ}{s_0}$", r"$\frac{4GJ}{3s_0}$"],
            ]

        # Aerodynamic Damping Matrix B
        if ad == 1:
            b_title = f"Aerodynamic Damping Matrix B  ({dof}, Disabled)"
            lhs_B = None
            rows_B = None
        else:
            m_tag = "Quasi-steady: M_thetadot = 0" if ad == 2 else "Unsteady: M_thetadot = -1.2"
            if sb == 1:
                b_title = f"Aerodynamic Damping Matrix B  ({dof}, Consistent Swept, {m_tag})"
                lhs_B = r"$\mathbf{B} =$"
                t11 = r"$0$" if ad == 2 else r"$-\frac{c^3 s_0 c_\Lambda^3 M_{\dot{\theta}}}{24}$"
                t12 = r"$0$" if ad == 2 else r"$-\frac{c^3 s_0 c_\Lambda^3 M_{\dot{\theta}}}{32}$"
                t22 = r"$0$" if ad == 2 else r"$-\frac{c^3 s_0 c_\Lambda^3 M_{\dot{\theta}}}{40}$"
                b11 = r"$\frac{1}{2}cas(\frac{1}{5}-\frac{r}{2}+\frac{r^2}{3})$"
                b12 = r"$\frac{1}{2}cas(\frac{1}{6}-\frac{2r}{5}+\frac{r^2}{4})$"
                b21 = r"$\frac{1}{2}cas(\frac{1}{6}-\frac{3r}{5}+\frac{3r^2}{4}-\frac{r^3}{3})$"
                b22 = r"$\frac{1}{2}cas(\frac{1}{7}-\frac{r}{2}+\frac{3r^2}{5}-\frac{r^3}{4})$"
                b31 = r"$-\frac{1}{2}cas x_A c_\Lambda(\frac{1}{4}-\frac{r}{3})$"
                b32 = r"$-\frac{1}{2}cas x_A c_\Lambda(\frac{1}{5}-\frac{r}{4})$"
                b41 = r"$-\frac{1}{2}cas x_A c_\Lambda(\frac{1}{5}-\frac{r}{2}+\frac{r^2}{3})$"
                b42 = r"$-\frac{1}{2}cas x_A c_\Lambda(\frac{1}{6}-\frac{2r}{5}+\frac{r^2}{4})$"
                if sh == 1:
                    rows_B = [[b11, r"$0$"], [b31, t11]]
                elif sh == 2:
                    rows_B = [[b11, b12, r"$0$"], [b21, b22, r"$0$"], [b31, b32, t11]]
                else:
                    rows_B = [
                        [b11, b12, r"$0$", r"$0$"],
                        [b21, b22, r"$0$", r"$0$"],
                        [b31, b32, t11, t12],
                        [b41, b42, t12, t22],
                    ]
            else:
                b_title = f"Aerodynamic Damping Matrix B  ({dof}, Straight-Wing Eq. 10.14 with s0, {m_tag})"
                lhs_B = r"$\mathbf{B} =$"
                t11 = r"$0$" if ad == 2 else r"$-\frac{c^3 s_0 M_{\dot{\theta}}}{24}$"
                t12 = r"$0$" if ad == 2 else r"$-\frac{c^3 s_0 M_{\dot{\theta}}}{32}$"
                t22 = r"$0$" if ad == 2 else r"$-\frac{c^3 s_0 M_{\dot{\theta}}}{40}$"
                if sh == 1:
                    rows_B = [[r"$\frac{cas_0}{10}$", r"$0$"], [r"$-\frac{ca x_A s_0}{8}$", t11]]
                elif sh == 2:
                    rows_B = [
                        [r"$\frac{cas_0}{10}$", r"$\frac{cas_0}{12}$", r"$0$"],
                        [r"$\frac{cas_0}{12}$", r"$\frac{cas_0}{14}$", r"$0$"],
                        [r"$-\frac{ca x_A s_0}{8}$", r"$-\frac{ca x_A s_0}{10}$", t11],
                    ]
                else:
                    rows_B = [
                        [r"$\frac{cas_0}{10}$", r"$\frac{cas_0}{12}$", r"$0$", r"$0$"],
                        [r"$\frac{cas_0}{12}$", r"$\frac{cas_0}{14}$", r"$0$", r"$0$"],
                        [r"$-\frac{ca x_A s_0}{8}$", r"$-\frac{ca x_A s_0}{10}$", t11, t12],
                        [r"$-\frac{ca x_A s_0}{10}$", r"$-\frac{ca x_A s_0}{12}$", t12, t22],
                    ]

        # Aerodynamic Stiffness Matrix C_aero (Swept Strip Theory, complete closed form)
        p21 = r"(\frac{1}{4}-\frac{2r}{3}+\frac{r^2}{2})"
        p22 = r"(\frac{1}{5}-\frac{r}{2}+\frac{r^2}{3})"
        p31 = r"(\frac{1}{5}-\frac{3r}{4}+r^2-\frac{r^3}{2})"
        p32 = r"(\frac{1}{6}-\frac{3r}{5}+\frac{3r^2}{4}-\frac{r^3}{3})"
        pt1 = r"(\frac{1}{3}-\frac{r}{2})"
        pt2 = r"(\frac{1}{4}-\frac{r}{3})"

        if sh == 1:
            rows_C = [
                [rf"$2 s_\Lambda {p21}$", rf"$s_0 c_\Lambda {p21}$"],
                [rf"$-2 x_A c_\Lambda s_\Lambda {pt1}$", rf"$-x_A s_0 c_\Lambda^2 {pt1}$"],
            ]
        elif sh == 2:
            rows_C = [
                [rf"$2 s_\Lambda {p21}$", rf"$3 s_\Lambda {p22}$", rf"$s_0 c_\Lambda {p21}$"],
                [rf"$2 s_\Lambda {p31}$", rf"$3 s_\Lambda {p32}$", rf"$s_0 c_\Lambda {p31}$"],
                [rf"$-2 x_A c_\Lambda s_\Lambda {pt1}$", rf"$-3 x_A c_\Lambda s_\Lambda {pt2}$", rf"$-x_A s_0 c_\Lambda^2 {pt1}$"],
            ]
        else:
            rows_C = [
                [rf"$2 s_\Lambda {p21}$", rf"$3 s_\Lambda {p22}$", rf"$s_0 c_\Lambda {p21}$", rf"$s_0 c_\Lambda {p22}$"],
                [rf"$2 s_\Lambda {p31}$", rf"$3 s_\Lambda {p32}$", rf"$s_0 c_\Lambda {p31}$", rf"$s_0 c_\Lambda {p32}$"],
                [rf"$-2 x_A c_\Lambda s_\Lambda {pt1}$", rf"$-3 x_A c_\Lambda s_\Lambda {pt2}$", rf"$-x_A s_0 c_\Lambda^2 {pt1}$", rf"$-x_A s_0 c_\Lambda^2 {pt2}$"],
                [rf"$-2 x_A c_\Lambda s_\Lambda {p21}$", rf"$-3 x_A c_\Lambda s_\Lambda {p22}$", rf"$-x_A s_0 c_\Lambda^2 {p21}$", rf"$-x_A s_0 c_\Lambda^2 {p22}$"],
            ]

        return dict(
            ad=ad, li=li, st=st, sp=sp, sb=sb, sh=sh,
            dof=dof, step=step,
            rows_A=rows_A, rows_E=rows_E,
            b_title=b_title, lhs_B=lhs_B, rows_B=rows_B,
            rows_C=rows_C,
        )

    def _draw_matrix_block(self, ax, x_left, y_mid, lhs_str, rows, x_right, mat_h, font_size, lhs_pad=0.11):
        """Render a complete closed-form matrix with crisp [ ] brackets using pure Matplotlib mathtext."""
        n_rows = len(rows)
        n_cols = len(rows[0])

        ax.text(x_left, y_mid, lhs_str, fontsize=font_size, color="#0f172a", va="center", ha="left")
        bx0 = x_left + lhs_pad
        bx1 = x_right
        by0 = y_mid - mat_h / 2.0
        by1 = y_mid + mat_h / 2.0
        tick = 0.011

        # Left and right square brackets
        ax.plot([bx0 + tick, bx0, bx0, bx0 + tick], [by1, by1, by0, by0], color="#0f172a", linewidth=1.35)
        ax.plot([bx1 - tick, bx1, bx1, bx1 - tick], [by1, by1, by0, by0], color="#0f172a", linewidth=1.35)

        col_w = (bx1 - bx0 - 2 * tick) / n_cols
        row_h = mat_h / n_rows

        for r_idx, row_vals in enumerate(rows):
            cy = by1 - (r_idx + 0.5) * row_h
            for c_idx, cell_tex in enumerate(row_vals):
                cx = bx0 + tick + (c_idx + 0.5) * col_w
                ax.text(cx, cy, cell_tex, fontsize=font_size, color="#0f172a", va="center", ha="center")

    def _draw_card_formulation(self, ax, M, fscale=1.0, box_rect=None):
        """Draw Card 1: Governing Formulation & Active Model Definitions."""
        if box_rect is not None:
            x0, y0, w, h = box_rect
            ax.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
            tx = lambda u: x0 + u * w
            ty = lambda v: y0 + v * h
        else:
            tx = lambda u: u
            ty = lambda v: v

        ad, li, st, sp, sh = M["ad"], M["li"], M["st"], M["sp"], M["sh"]
        ax.text(tx(0.025), ty(0.955), f"1. Governing Aeroelastic Formulation  ({M['step']}, {M['dof']})",
                fontsize=12.8 * fscale, fontweight="bold", color="#0f387a", va="top")
        ax.plot([tx(0.025), tx(0.975)], [ty(0.885), ty(0.885)], color="#cbd5e1", linewidth=0.9)

        if ad == 1 and st == 1:
            eom = r"$\mathbf{A}\ddot{\mathbf{q}} + (\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E})\mathbf{q} = \mathbf{0} \quad (\mathbf{B}=\mathbf{0},\ \mathbf{D}=\mathbf{0})$"
        elif ad == 1:
            eom = r"$\mathbf{A}\ddot{\mathbf{q}} + \mathbf{D}\dot{\mathbf{q}} + (\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E})\mathbf{q} = \mathbf{0} \quad (\mathbf{B}=\mathbf{0})$"
        elif st == 1:
            eom = r"$\mathbf{A}\ddot{\mathbf{q}} + \rho V \mathbf{B}\dot{\mathbf{q}} + (\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E})\mathbf{q} = \mathbf{0} \quad (\mathbf{D}=\mathbf{0})$"
        else:
            eom = r"$\mathbf{A}\ddot{\mathbf{q}} + (\rho V \mathbf{B} + \mathbf{D})\dot{\mathbf{q}} + (\rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E})\mathbf{q} = \mathbf{0}$"

        ax.text(tx(0.03), ty(0.85), "Coupled Equations of Motion & State-Space Form:",
                fontsize=10.2 * fscale, fontweight="bold", color="#0f387a", va="top")
        ax.text(tx(0.05), ty(0.76), eom, fontsize=11.0 * fscale, color="#0f172a", va="top")
        ax.text(tx(0.05), ty(0.65),
                r"$\dot{\mathbf{x}} = \mathbf{M}_{\mathrm{ss}}\mathbf{x}, \quad \mathbf{K}_{\mathrm{eff}} = \rho V^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E}, \quad \mathbf{C}_{\mathrm{eff}} = \rho V \mathbf{B} + \mathbf{D}$",
                fontsize=10.0 * fscale, color="#334155", va="top")

        ax.plot([tx(0.025), tx(0.975)], [ty(0.56), ty(0.56)], color="#e2e8f0", linewidth=0.8)
        ax.text(tx(0.03), ty(0.53), r"Assumed Mode Shapes  ($u = y_0/s_0 \in [0, 1]$, clamped root):",
                fontsize=10.2 * fscale, fontweight="bold", color="#0f387a", va="top")
        wt = {
            1: r"$w(u,t) = u^2 q_{b1}(t), \quad \theta(u,t) = u\, q_{t1}(t)$",
            2: r"$w(u,t) = u^2 q_{b1}(t) + u^3 q_{b2}(t), \quad \theta(u,t) = u\, q_{t1}(t)$",
            3: r"$w(u,t) = u^2 q_{b1}(t) + u^3 q_{b2}(t), \quad \theta(u,t) = u\, q_{t1}(t) + u^2 q_{t2}(t)$",
        }[sh]
        ax.text(tx(0.05), ty(0.44), wt, fontsize=10.5 * fscale, color="#0f172a", va="top")

        ax.plot([tx(0.025), tx(0.975)], [ty(0.36), ty(0.36)], color="#e2e8f0", linewidth=0.8)
        span_t = r"$s = s_{\mathrm{ref}},\ s_0 = s/\cos\Lambda,\ S = 2sc = \mathrm{const.}$" if sp == 1 else r"$s_0 = s_{\mathrm{ref}},\ s = s_0\cos\Lambda$"
        lift_t = r"$a = 2\pi$ (2D)" if li == 1 else r"$a = \frac{2\pi}{1 + 2/\mathrm{AR}},\ \mathrm{AR} = \frac{2s}{c}$ (3D finite wing)"
        ax.text(tx(0.03), ty(0.33), f"Geometry & Aero:   {span_t}    |    {lift_t}",
                fontsize=9.6 * fscale, color="#0f172a", va="top")
        ax.text(tx(0.03), ty(0.22),
                r"Mass & Offset:   $\mathbf{A} \propto m s$ ($M_{\mathrm{semiwing}} = msc$),   $r = \frac{x_A \sin\Lambda}{s_0}$,   $x_A = x_f - \frac{c}{4}$",
                fontsize=9.6 * fscale, color="#334155", va="top")
        ax.text(tx(0.03), ty(0.11),
                r"Stability:   Divergence $\det(\rho V_{\mathrm{div}}^2 \mathbf{C}_{\mathrm{aero}} + \mathbf{E}) = 0$   |   "
                r"Flutter $\zeta = -100\,\mathrm{Re}(\lambda)/|\lambda| = 0\%,\ f > 0.1\ \mathrm{Hz},\ V_{\mathrm{flu}} < V_{\mathrm{div}}$",
                fontsize=9.3 * fscale, color="#0f172a", va="top")

    def _draw_card_matrix_A(self, ax, M, fscale=1.0, box_rect=None):
        if box_rect is not None:
            x0, y0, w, h = box_rect
            ax.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
            tx = lambda u: x0 + u * w
            ty = lambda v: y0 + v * h
        else:
            tx = lambda u: u
            ty = lambda v: v
            w, h = 1.0, 1.0

        ax.text(tx(0.025), ty(0.93),
                f"2. Structural Inertia Matrix A  ({M['dof']}, fixed planform mass on s, Report Eq. 17 form)",
                fontsize=11.5 * fscale, fontweight="bold", color="#0f387a", va="top")
        ax.plot([tx(0.025), tx(0.975)], [ty(0.81), ty(0.81)], color="#cbd5e1", linewidth=0.9)

        fs = {1: 12.2, 2: 11.0, 3: 9.2}[M["sh"]] * fscale
        self._draw_matrix_block(
            ax, tx(0.035), ty(0.47), r"$\mathbf{A} = m$", M["rows_A"],
            x_right=tx(0.96), mat_h=0.52 * h, font_size=fs, lhs_pad=0.095 * w,
        )
        ax.plot([tx(0.025), tx(0.975)], [ty(0.15), ty(0.15)], color="#e2e8f0", linewidth=0.8)
        ax.text(tx(0.025), ty(0.075),
                r"Symmetric positive-definite mass matrix integrated on projected span $s$ so $M_{\mathrm{semiwing}} = msc = 1500\ \mathrm{kg}$ stays constant.",
                fontsize=8.8 * fscale, color="#334155", va="center")

    def _draw_card_matrix_ED(self, ax, M, fscale=1.0, box_rect=None):
        if box_rect is not None:
            x0, y0, w, h = box_rect
            ax.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
            tx = lambda u: x0 + u * w
            ty = lambda v: y0 + v * h
        else:
            tx = lambda u: u
            ty = lambda v: v
            w, h = 1.0, 1.0

        ax.text(tx(0.025), ty(0.93),
                f"3. Structural Stiffness Matrix E & Structural Damping Matrix D  ({M['dof']}, beam span s0)",
                fontsize=11.5 * fscale, fontweight="bold", color="#0f387a", va="top")
        ax.plot([tx(0.025), tx(0.975)], [ty(0.82), ty(0.82)], color="#cbd5e1", linewidth=0.9)

        fs = {1: 12.5, 2: 11.4, 3: 10.2}[M["sh"]] * fscale
        self._draw_matrix_block(
            ax, tx(0.04), ty(0.55), r"$\mathbf{E} =$", M["rows_E"],
            x_right=tx(0.72 if M["sh"] < 3 else 0.84), mat_h=0.44 * h, font_size=fs, lhs_pad=0.07 * w,
        )
        ax.plot([tx(0.025), tx(0.975)], [ty(0.26), ty(0.26)], color="#e2e8f0", linewidth=0.8)

        if M["st"] == 1:
            ax.text(tx(0.035), ty(0.13),
                    r"Structural damping (disabled):   $\mathbf{D} = \mathbf{0} \quad (\zeta_1 = \zeta_2 = 0\%)$",
                    fontsize=10.2 * fscale, color="#0f172a", va="center")
        else:
            ax.text(tx(0.035), ty(0.19),
                    r"Rayleigh proportional damping ($\zeta_1 = \zeta_2 = 1\%$):   $\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}$",
                    fontsize=10.0 * fscale, color="#0f172a", va="center")
            ax.text(tx(0.035), ty(0.075),
                    r"$\alpha = \frac{2\omega_1\omega_2(\zeta_1\omega_2 - \zeta_2\omega_1)}{\omega_2^2 - \omega_1^2}, \qquad \beta = \frac{2(\zeta_2\omega_2 - \zeta_1\omega_1)}{\omega_2^2 - \omega_1^2}$",
                    fontsize=10.0 * fscale, color="#334155", va="center")

    def _draw_card_matrix_B(self, ax, M, fscale=1.0, box_rect=None):
        if box_rect is not None:
            x0, y0, w, h = box_rect
            ax.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
            tx = lambda u: x0 + u * w
            ty = lambda v: y0 + v * h
        else:
            tx = lambda u: u
            ty = lambda v: v
            w, h = 1.0, 1.0

        ax.text(tx(0.025), ty(0.94), f"4. {M['b_title']}",
                fontsize=11.5 * fscale, fontweight="bold", color="#0f387a", va="top")
        ax.plot([tx(0.025), tx(0.975)], [ty(0.83), ty(0.83)], color="#cbd5e1", linewidth=0.9)

        if M["rows_B"] is None:
            ax.text(tx(0.04), ty(0.50),
                    r"$\mathbf{B} = \mathbf{0}$   (Aerodynamic damping disabled;  $\mathbf{C}_{\mathrm{eff}} = \mathbf{D}$)",
                    fontsize=12.0 * fscale, color="#0f172a", va="center")
        else:
            fs_map = {1: 11.4, 2: 9.8, 3: 8.2} if M["sb"] == 1 else {1: 12.2, 2: 11.2, 3: 9.8}
            self._draw_matrix_block(
                ax, tx(0.025), ty(0.49), M["lhs_B"], M["rows_B"],
                x_right=tx(0.975), mat_h=0.56 * h, font_size=fs_map[M["sh"]] * fscale, lhs_pad=0.068 * w,
            )

        ax.plot([tx(0.025), tx(0.975)], [ty(0.14), ty(0.14)], color="#e2e8f0", linewidth=0.8)
        ax.text(tx(0.025), ty(0.07),
                r"Closed-form evaluation with $r = \frac{x_A\sin\Lambda}{s_0}$, $s = s_0\cos\Lambda$, $c_\Lambda = \cos\Lambda$, and $\mathbf{C}_{\mathrm{aero,damp}} = \rho V \mathbf{B}$.",
                fontsize=8.8 * fscale, color="#334155", va="center")

    def _draw_card_matrix_C(self, ax, M, fscale=1.0, box_rect=None):
        if box_rect is not None:
            x0, y0, w, h = box_rect
            ax.add_patch(Rectangle((x0, y0), w, h, facecolor="white", edgecolor="#94a3b8", linewidth=0.9))
            tx = lambda u: x0 + u * w
            ty = lambda v: y0 + v * h
        else:
            tx = lambda u: u
            ty = lambda v: v
            w, h = 1.0, 1.0

        ax.text(tx(0.025), ty(0.94),
                f"5. Aerodynamic Stiffness Matrix C_aero  ({M['dof']}, Swept Strip Theory Sec. 7.4, Closed Form)",
                fontsize=11.5 * fscale, fontweight="bold", color="#0f387a", va="top")
        ax.plot([tx(0.025), tx(0.975)], [ty(0.84), ty(0.84)], color="#cbd5e1", linewidth=0.9)

        fs = {1: 11.2, 2: 9.2, 3: 7.5}[M["sh"]] * fscale
        self._draw_matrix_block(
            ax, tx(0.02), ty(0.51), r"$\mathbf{C}_{\mathrm{aero}} = \frac{1}{2} c a c_\Lambda$",
            M["rows_C"], x_right=tx(0.98), mat_h=0.56 * h, font_size=fs, lhs_pad=0.145 * w,
        )

        ax.plot([tx(0.025), tx(0.975)], [ty(0.16), ty(0.16)], color="#e2e8f0", linewidth=0.8)
        ax.text(tx(0.025), ty(0.105),
                r"Notation: $r = \frac{x_A\sin\Lambda}{s_0}$, $x_A = x_f - \frac{c}{4} = ec$, $c_\Lambda = \cos\Lambda$, $s_\Lambda = \sin\Lambda$, $s_0\cos\Lambda = s$.",
                fontsize=8.6 * fscale, color="#334155", va="center")
        ax.text(tx(0.025), ty(0.042),
                r"Dynamic-pressure form ($q = \frac{1}{2}\rho V^2$): $\mathbf{K}_{\mathrm{aero}} = \rho V^2 \mathbf{C}_{\mathrm{aero}} = 2q\,\mathbf{C}_{\mathrm{aero}}$ (Eq. 7.44 for 2-DoF).",
                fontsize=8.6 * fscale, color="#334155", va="center")

    def _build_latex_source(self) -> str:
        cfg = self._get_cfg()
        ad, li, st, sp, sb, sh = (
            cfg["aero_damp"], cfg["lift"], cfg["struct"],
            cfg["span"], cfg["sweep_b"], cfg["shape"],
        )
        dof = {1: "2-DoF", 2: "3-DoF", 3: "4-DoF"}[sh]
        step = f"Step {self.active_step} Preset" if self.active_step else "Custom Model"

        if ad == 1 and st == 1:
            eom = r"\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{B} = \mathbf{0},\; \mathbf{D} = \mathbf{0})"
        elif ad == 1:
            eom = r"\mathbf{A}\ddot{\mathbf{q}} + \mathbf{D}\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{B} = \mathbf{0})"
        elif st == 1:
            eom = r"\mathbf{A}\ddot{\mathbf{q}} + \rho V \mathbf{B}\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{D} = \mathbf{0})"
        else:
            eom = r"\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0}"

        modes = {
            1: r"w(u,t) = u^{2} q_{b1}(t), \qquad \theta(u,t) = u\, q_{t1}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{t1} \end{bmatrix}^{T}",
            2: r"w(u,t) = u^{2} q_{b1}(t) + u^{3} q_{b2}(t), \qquad \theta(u,t) = u\, q_{t1}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{b2} & q_{t1} \end{bmatrix}^{T}",
            3: r"w(u,t) = u^{2} q_{b1}(t) + u^{3} q_{b2}(t), \qquad \theta(u,t) = u\, q_{t1}(t) + u^{2} q_{t2}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{b2} & q_{t1} & q_{t2} \end{bmatrix}^{T}",
        }[sh]

        span_t = r"s = s_{\mathrm{ref}}, \quad s_{0} = \frac{s}{\cos\Lambda}" if sp == 1 else r"s_{0} = s_{\mathrm{ref}}, \quad s = s_{0}\cos\Lambda"
        lift_t = r"a = 2\pi" if li == 1 else r"a = \frac{2\pi}{1 + 2/\mathrm{AR}}, \quad \mathrm{AR} = \frac{2s}{c}"
        damp_t = (
            r"\mathbf{D} = \mathbf{0} \qquad (\zeta_{1} = \zeta_{2} = 0\%)"
            if st == 1 else
            r"\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}, \qquad \alpha = \frac{2\omega_{1}\omega_{2}(\zeta_{1}\omega_{2}-\zeta_{2}\omega_{1})}{\omega_{2}^{2}-\omega_{1}^{2}}, \qquad \beta = \frac{2(\zeta_{2}\omega_{2}-\zeta_{1}\omega_{1})}{\omega_{2}^{2}-\omega_{1}^{2}}"
        )

        # Matrix A rows
        if sh == 1:
            matA = (
                r"  \frac{s c}{5} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\" + "\n"
                r"  \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"
            )
            matE = r"  \frac{4 E I}{s_{0}^{3}} & 0 \\" + "\n" + r"  0 & \frac{G J}{s_{0}}"
        elif sh == 2:
            matA = (
                r"  \frac{s c}{5} & \frac{s c}{6} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\" + "\n"
                r"  \frac{s c}{6} & \frac{s c}{7} & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\" + "\n"
                r"  \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"
            )
            matE = (
                r"  \frac{4 E I}{s_{0}^{3}} & \frac{6 E I}{s_{0}^{3}} & 0 \\" + "\n"
                r"  \frac{6 E I}{s_{0}^{3}} & \frac{12 E I}{s_{0}^{3}} & 0 \\" + "\n"
                r"  0 & 0 & \frac{G J}{s_{0}}"
            )
        else:
            matA = (
                r"  \frac{s c}{5} & \frac{s c}{6} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\" + "\n"
                r"  \frac{s c}{6} & \frac{s c}{7} & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{6}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\" + "\n"
                r"  \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) & \frac{s}{4}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) \\" + "\n"
                r"  \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{6}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{4}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) & \frac{s}{5}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)"
            )
            matE = (
                r"  \frac{4 E I}{s_{0}^{3}} & \frac{6 E I}{s_{0}^{3}} & 0 & 0 \\" + "\n"
                r"  \frac{6 E I}{s_{0}^{3}} & \frac{12 E I}{s_{0}^{3}} & 0 & 0 \\" + "\n"
                r"  0 & 0 & \frac{G J}{s_{0}} & \frac{G J}{s_{0}} \\" + "\n"
                r"  0 & 0 & \frac{G J}{s_{0}} & \frac{4 G J}{3 s_{0}}"
            )

        # Matrix B & C_aero
        M = self._get_matrix_cells(cfg)
        if M["rows_B"] is None:
            texB_block = r"\mathbf{B} = \mathbf{0}"
        else:
            b_rows = [
                "  " + " & ".join(cell.strip("$") for cell in row)
                for row in M["rows_B"]
            ]
            texB_block = "\\mathbf{B} = \\begin{bmatrix}\n" + " \\\\\n".join(b_rows) + "\n\\end{bmatrix}"

        c_rows = [
            "  " + " & ".join(cell.strip("$") for cell in row)
            for row in M["rows_C"]
        ]
        texC_block = (
            "\\mathbf{C}_{\\mathrm{aero}} = \\frac{1}{2} c a \\cos\\Lambda \\begin{bmatrix}\n"
            + " \\\\\n".join(c_rows)
            + "\n\\end{bmatrix}"
        )

        return (
            f"% Swept-Wing Aeroelasticity Model ({step}, {dof}, Reg {self.solver.reg_str})\n"
            f"% Requires: \\usepackage{{amsmath}}\n\n"
            f"% === 1. GOVERNING EQUATION OF MOTION ===\n"
            f"\\begin{{equation}}\n  {eom}\n\\end{{equation}}\n\n"
            f"% === 2. ASSUMED MODE SHAPES & GEOMETRY ===\n"
            f"\\begin{{equation}}\n  {modes}\n\\end{{equation}}\n"
            f"\\begin{{equation}}\n  {span_t}, \\qquad {lift_t}, \\qquad r = \\frac{{x_{{A}}\\sin\\Lambda}}{{s_{{0}}}}\n\\end{{equation}}\n\n"
            f"% === 3. STRUCTURAL INERTIA MATRIX A ===\n"
            f"\\begin{{equation}}\n\\mathbf{{A}} = m \\begin{{bmatrix}}\n{matA}\n\\end{{bmatrix}}\n\\end{{equation}}\n\n"
            f"% === 4. STRUCTURAL STIFFNESS E & DAMPING D ===\n"
            f"\\begin{{equation}}\n\\mathbf{{E}} = \\begin{{bmatrix}}\n{matE}\n\\end{{bmatrix}}\n\\end{{equation}}\n"
            f"\\begin{{equation}}\n  {damp_t}\n\\end{{equation}}\n\n"
            f"% === 5. AERODYNAMIC DAMPING MATRIX B ===\n"
            f"\\begin{{equation}}\n{texB_block}\n\\end{{equation}}\n\n"
            f"% === 6. AERODYNAMIC STIFFNESS MATRIX C_aero ===\n"
            f"\\begin{{equation}}\n{texC_block}\n\\end{{equation}}\n"
        )

    def _update_equations_tab(self):
        cfg = self._get_cfg()
        M = self._get_matrix_cells(cfg)
        fscale = {"Standard": 0.90, "Large": 1.05, "Extra Large": 1.22}[self.var_eq_font.get()]

        # Adapt card figure width for wider 3-DoF / 4-DoF matrices
        w_in = {1: 10.6, 2: 12.2, 3: 14.0}[M["sh"]] * max(1.0, fscale * 0.95)
        h_map = {
            1: {"form": 4.9, "A": 2.7, "ED": 2.9, "B": 2.9, "C": 3.1},
            2: {"form": 4.9, "A": 3.3, "ED": 3.3, "B": 3.6, "C": 3.9},
            3: {"form": 4.9, "A": 4.0, "ED": 3.8, "B": 4.3, "C": 4.7},
        }[M["sh"]]

        draw_fns = {
            "form": self._draw_card_formulation,
            "A": self._draw_card_matrix_A,
            "ED": self._draw_card_matrix_ED,
            "B": self._draw_card_matrix_B,
            "C": self._draw_card_matrix_C,
        }

        for key, fn in draw_fns.items():
            fig = self.eq_figs[key]
            canvas = self.eq_canvases[key]
            fig.set_size_inches(w_in, h_map[key] * (0.9 + 0.1 * fscale), forward=False)
            canvas.get_tk_widget().configure(
                width=int(w_in * 100), height=int(h_map[key] * (0.9 + 0.1 * fscale) * 100)
            )
            fig.clear()
            ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
            ax.set_xlim(0.0, 1.0)
            ax.set_ylim(0.0, 1.0)
            ax.axis("off")
            fn(ax, M, fscale=fscale, box_rect=None)
            canvas.draw_idle()

        self.last_latex_code = self._build_latex_source()
        self.txt_latex.delete("1.0", tk.END)
        self.txt_latex.insert("1.0", self.last_latex_code)

    def _export_formulas_a4_pdf(self, pdf_path: Path):
        """Export all 5 boxed sections cleanly into ONE 2-page ISO A4 vector PDF (no split boxes)."""
        cfg = self._get_cfg()
        M = self._get_matrix_cells(cfg)
        z_tag = "0%" if M["st"] == 1 else "1%"
        sub_line = f"{M['step']}  |  {M['dof']}  |  Reg {self.solver.reg_str}  |  z = {z_tag}  |  Fixed-planform mass A(s)"

        with PdfPages(pdf_path) as pdf:
            # --- PAGE 1: Formulation + Matrix A + Matrices E & D ---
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

            self._draw_card_formulation(ax1, M, fscale=0.68, box_rect=(0.04, 0.54, 0.92, 0.385))
            self._draw_card_matrix_A(ax1, M, fscale=0.66, box_rect=(0.04, 0.285, 0.92, 0.24))
            self._draw_card_matrix_ED(ax1, M, fscale=0.66, box_rect=(0.04, 0.035, 0.92, 0.235))
            pdf.savefig(fig1, facecolor="white")

            # --- PAGE 2: Matrix B + Matrix C_aero ---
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

            self._draw_card_matrix_B(ax2, M, fscale=0.64, box_rect=(0.04, 0.495, 0.92, 0.43))
            self._draw_card_matrix_C(ax2, M, fscale=0.62, box_rect=(0.04, 0.035, 0.92, 0.445))
            pdf.savefig(fig2, facecolor="white")

    # --------------------------------------------------------------------------
    # EXPORTS (ALL INTO 'Export DynamicApp/' NEXT TO THIS .py FILE)
    # --------------------------------------------------------------------------
    def _save_fig_pair(self, fig: Figure, base_name: str, export_dir: Path) -> str:
        png_path = export_dir / f"{base_name}.png"
        fig.savefig(png_path, dpi=300, facecolor="white", bbox_inches="tight")
        if self.var_include_svg.get():
            svg_path = export_dir / f"{base_name}.svg"
            fig.savefig(svg_path, facecolor="white", bbox_inches="tight")
            return f"{base_name}.png and {base_name}.svg"
        return f"{base_name}.png"

    def _export_single_fig(self, fig: Figure, base_name: str):
        try:
            d = self.get_export_dir()
            desc = self._save_fig_pair(fig, base_name, d)
            messagebox.showinfo("Export Complete", f"Saved {desc} in:\n{d}")
        except Exception as exc:
            messagebox.showerror("Export Error", str(exc))

    def _on_export_tradeoffs(self):
        try:
            d = self.get_export_dir()
            out = d / "Model_Assumptions_and_Tradeoffs.txt"
            out.write_text(self.last_tradeoffs_txt, encoding="utf-8")
            messagebox.showinfo("Export Complete", f"Saved {out.name} in:\n{d}")
        except Exception as exc:
            messagebox.showerror("Export Error", str(exc))

    def _on_copy_latex(self):
        self.clipboard_clear()
        self.clipboard_append(self.last_latex_code)
        messagebox.showinfo("Copied", "Active LaTeX source copied to clipboard.")

    def _on_export_tex(self):
        try:
            d = self.get_export_dir()
            out = d / "Model_Formulas_and_Matrices.tex"
            out.write_text(self.last_latex_code, encoding="utf-8")
            messagebox.showinfo("Export Complete", f"Saved {out.name} in:\n{d}")
        except Exception as exc:
            messagebox.showerror("Export Error", str(exc))

    def _on_export_eq_pdf(self):
        try:
            d = self.get_export_dir()
            out = d / "Model_Formulas_and_Matrices.pdf"
            self._export_formulas_a4_pdf(out)
            messagebox.showinfo("A4 PDF Export Complete", f"Saved unified 2-page A4 vector PDF ({out.name}) in:\n{d}")
        except Exception as exc:
            messagebox.showerror("Export Error", str(exc))

    def _write_summary_txt(self, path: Path):
        r = self.results
        cfg = self._get_cfg()
        s = self.solver
        lines = [
            "# SWEPT-WING AEROELASTICITY (Python v5) WORKSPACE EXPORT",
            "",
            f"Registration Number : {s.reg_str} (d1={s.d1}, d2={s.d2}, d3={s.d3})",
            f"Wing Geometry       : s_ref = {s.s_ref:.2f} m, c = {s.c:.2f} m, m = {s.m:.1f} kg/m^2 (Fixed-s mass A)",
            f"Elastic Axis & Stiff: xf = {s.xf:.4f} m, xA = {s.xA:.4f} m, EI = {s.EI:.4e}, GJ = {s.GJ:.4e}",
            f"Options             : {cfg}",
            "",
            "Lambda [deg] | V_div [m/s] | V_flutter [m/s]",
            "----------------------------------------------",
        ]
        for lam, vd, vf in zip(s.lam_deg, r["Vdiv"], r["Vflu"]):
            lines.append(f"{int(lam):12d} | {vd:11.2f} | {vf:15.2f}")
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def _export_current_set(self, suffix: str = ""):
        d = self.get_export_dir()
        self._write_summary_txt(d / f"workspace_export{suffix}.txt")
        self._save_fig_pair(self.fig_crit, f"Critical_Speeds_vs_Sweep_Angle{suffix}", d)
        self._save_fig_pair(self.fig_vf, f"Vf_Sweep_Comparison{suffix}", d)
        self._save_fig_pair(self.fig_vg, f"Vg_Sweep_Comparison{suffix}", d)
        self._export_formulas_a4_pdf(d / f"Model_Formulas_and_Matrices{suffix}.pdf")
        (d / f"Model_Formulas_and_Matrices{suffix}.tex").write_text(self.last_latex_code, encoding="utf-8")

    def _on_export_all(self):
        try:
            d = self.get_export_dir()
            self._export_current_set("")
            fmt = "PNG + SVG" if self.var_include_svg.get() else "PNG only"
            messagebox.showinfo("Export All Complete", f"Saved TXT, plots ({fmt}), PDF, and .tex in:\n{d}")
        except Exception as exc:
            messagebox.showerror("Export Error", str(exc))

    def _on_export_all_steps(self):
        try:
            d = self.get_export_dir()
            for k in range(1, 5):
                self.apply_refinement_step(k, run_now=True)
                self._export_current_set(f"_Step{k}")
            messagebox.showinfo("Batch Export Complete", f"Saved _Step1.._Step4 exports in:\n{d}")
        except Exception as exc:
            messagebox.showerror("Batch Export Error", str(exc))


if __name__ == "__main__":
    app = DynamicAppPython()
    app.mainloop()