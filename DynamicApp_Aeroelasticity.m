classdef DynamicApp_Aeroelasticity < matlab.apps.AppBase
% DYNAMICAPP_AEROELASTICITY Interactive Swept-Wing Aeroelasticity Application (v5)
%
% Features:
%   - Fixed planform-mass inertia matrix A (A = m * s * A, constant mass across sweep)
%   - 12-point Gauss-Legendre quadrature for 2-DoF, 3-DoF, and 4-DoF assumed shapes
%   - Smooth eigenvalue tracking via matchpairs & NaN divergence jump masking
%   - Linear interpolation for static divergence (V_div) and flutter (V_flu) speeds
%   - Opens at Step 2 of the 4-Step Model Refinement Progression (all with z = 1%)
%     + Next Step & Batch Export All 4 Steps
%   - Dedicated Refresh / Recalculate Model button & reliable auto-refresh callbacks
%   - Mode Colors toggle (per-mode conjugate-pair coloring vs monochrome black)
%   - Separated, distinctly styled Plot SVG Export toggle (default OFF: PNG only)
%     and highlighted primary Export All button
%   - Separate tabs for Critical Speeds, V-f, V-g, Multi-Line Scrollable 6-Column
%     Assumptions & Trade-offs Table, and Scrollable High-Legibility LaTeX Formulas
%     & Complete Closed-Form Matrices (unified 2-page A4 vector PDF + live LaTeX code)

% Untyped properties for cross-version MATLAB compatibility
properties (Access = public)
    % Main figure and layout
    UIFigure
    MainGrid
    LeftPanel
    LeftGrid
    RightTabGroup

    % Student / registration number controls
    StudentLabel
    StudentDropDown
    CustomRegEdit
    RegParamsLabel

    % Model assumption dropdowns
    AeroDampLabel
    AeroDampDropDown
    LiftLabel
    LiftDropDown
    StructLabel
    StructDropDown
    SpanLabel
    SpanDropDown
    SweepBLabel
    SweepBDropDown
    ShapeLabel
    ShapeDropDown

    % Manual refresh / recalculate button
    RefreshButton

    % Sweep |Lambda| slider for V-f / V-g plots
    LambdaSliderLabel
    LambdaSlider

    % Display options (legends + mode colors toggle)
    DisplayOptionsGrid
    LegendCheckBox
    ColorModesButton

    % Model refinement progression controls
    StepHeaderLabel
    StepButtonsGrid
    StepButtons
    StepActionsGrid
    NextStepButton
    ExportStepsButton

    % Separated export controls & live summary table
    ExportSpacerLabel
    ExportSectionLabel
    SvgToggleGrid
    SvgToggleLabel
    IncludeSvgButton
    ExportButton
    SummaryTable

    % Tab 1: Critical Speeds vs Sweep
    TabCritSpeeds
    TabCritGrid
    AxCrit
    TabCritBtnGrid
    ExportCritBtn

    % Tab 2: Frequency vs Speed (V-f)
    TabFreq
    TabFreqOuterGrid
    TabFreqPlotsGrid
    TabFreqBtnsGrid
    AxFreq
    ExportFreqBtns

    % Tab 3: Damping Ratio vs Speed (V-g)
    TabDamp
    TabDampOuterGrid
    TabDampPlotsGrid
    TabDampBtnsGrid
    AxDamp
    ExportDampBtns

    % Tab 4: Assumptions & Trade-offs (Multi-Line 6-Column Table View)
    TabTradeoffs
    TabTradeoffsGrid
    TradeoffsBanner
    TradeoffsToolbarGrid
    TradeoffsFilterLabel
    TradeoffsFilterDropDown
    TradeoffsFontLabel
    TradeoffsFontDropDown
    ExportTradeoffsBtn
    TradeoffsHeaderGrid
    TradeoffsBodyGrid

    % Tab 5: Scrollable LaTeX Formulas & Complete Closed-Form Matrices (A4 PDF + LaTeX code)
    TabEquations
    TabEquationsGrid
    EqScrollGrid
    AxEqFormulas
    AxEqMatrixA
    AxEqMatrixED
    AxEqMatrixB
    AxEqMatrixC
    EqBtnsGrid
    EqFontDropDown
    ExportFormulasPdfBtn
    EqLatexHeaderGrid
    EqLatexLabel
    CopyLatexBtn
    ExportTexBtn
    ToggleLatexBtn
    EqLatexTextArea
end

properties (Access = private)
    % Wing reference geometry, mass, and flow parameters
    s_ref     = 7.5;          % Reference semi-span [m]
    c         = 2.0;          % Chord [m]
    m         = 100.0;        % Mass per unit area of wing [kg/m^2]
    rho       = 1.225;        % Air density [kg/m^3]
    velstart  = 1.0;          % Minimum airspeed [m/s]
    velend    = 250.0;        % Maximum airspeed [m/s]
    velinc    = 0.1;          % Velocity step [m/s]
    Lam_deg   = -30:5:30;     % Sweep angle range [deg]
    plot_Lams = [-30, 0, 30]; % Selected sweep angles for V-f / V-g tabs

    % Registration-derived parameters (default: 2211346 -> d1=6, d2=4, d3=3)
    reg_str  = '2211346';
    d1       = 6;
    d2       = 4;
    d3       = 3;
    xcm      = 1.0;
    xf       = 0.98;
    e        = 0.24;
    xA       = 0.48;
    GJ       = 1.98e6;
    EI       = 5.58e7;

    % Cached simulation results (so slider/color/legend updates are instant)
    Vel
    Vdiv
    Vflu
    freq_all
    damp_all
    ndof     = 2;
    n_states = 4;

    % Precomputed 12-point Gauss-Legendre nodes and weights on u in [0, 1]
    u_gl
    w_gl

    % Active refinement step (opens at Step 2 by default; 0 if Custom)
    activeStep = 2;

    % Re-entrancy flags to prevent dropped or stale UI refreshes
    isSimulating = false;
    pendingRerun = false;

    % Static engineering trade-off catalog (15 rows x 5 base fields)
    tradeoffCatalog

    % Cached plain-text report for Tab 4 and LaTeX source for Tab 5
    lastTradeoffsTxt = '';
    lastLatexCode    = '';
end

%% CALLBACKS AND LOGIC
methods (Access = private)

    function initGaussLegendre(app)
        % Precompute 12-point Gauss-Legendre quadrature on u in [0, 1]
        N_gl         = 12;
        beta_gl      = 0.5 ./ sqrt(1 - (2 * (1:N_gl-1)).^(-2));
        T_gl         = diag(beta_gl, 1) + diag(beta_gl, -1);
        [V_gl, D_gl] = eig(T_gl);
        app.u_gl     = (diag(D_gl) + 1).' / 2;   % 1 x N_gl
        app.w_gl     = (V_gl(1, :).^2);          % 1 x N_gl (sum = 1)
    end

    function initTradeoffCatalog(app)
        % Define the 15 engineering trade-off rows across 7 categories
        app.tradeoffCatalog = { ...
            '1. Aero Damping', ...
            'None (B = 0)', ...
            'Overestimates V_flu (no aero damping; flutter only from circulatory stiffness, ~78 m/s at Lambda = 0 vs ~69 m/s with unsteady B); no effect on V_div.', ...
            'Purely academic undamped check.', ...
            'Unphysical in real airflow.'; ...
            '1. Aero Damping', ...
            'Quasi-steady (Mthetadot = 0)', ...
            'Underestimates V_flu (missing wake-lag pitch damping); no effect on V_div.', ...
            'Simplest velocity-proportional damping.', ...
            'Omits dominant unsteady pitch damping.'; ...
            '1. Aero Damping', ...
            'Unsteady (Mthetadot = -1.2) [Recommended]', ...
            'Realistic strip-theory V_flu; no effect on V_div.', ...
            'Captures unsteady pitch-rate damping while keeping B speed-independent.', ...
            'Ignores reduced-frequency k = omega*c/(2V) dependence.'; ...
            '2. Lift-Curve Slope', ...
            '2D Theoretical (2*pi)', ...
            'Underestimates (conservative) both V_div and V_flu by overpredicting lift.', ...
            'Matches Wright & Cooper Ch. 10 and prog4.m.', ...
            'Neglects 3D finite-wing tip relief.'; ...
            '2. Lift-Curve Slope', ...
            '3D Finite Wing (a_w) [Finer Aero]', ...
            'Raises both V_div and V_flu (less conservative than 2*pi).', ...
            'Accounts for finite aspect ratio (AR = 7.5) tip relief.', ...
            'Still applies a uniform spanwise a_w instead of true 3D spanwise loading.'; ...
            '3. Struct. Damping', ...
            'None (z = 0%)', ...
            'Underestimates (conservative) V_flu; no effect on V_div.', ...
            'Conservative lower bound; keeps weak 2-DoF +/-20 deg flutter visible.', ...
            'Real wings have ~1% structural/joint damping.'; ...
            '3. Struct. Damping', ...
            'Proportional (z = 1%) [Recommended]', ...
            'Raises V_flu (less conservative) and suppresses weak humps; no effect on V_div.', ...
            'Realistic structural damping; used across all refinement steps & prog4.m.', ...
            'Rayleigh fit (alpha*A + beta*E) is calibrated only to the first two wind-off modes.'; ...
            '4. Span Constant', ...
            'Projected s = 7.5 m (s0 = s/cos Lambda) [Recommended]', ...
            'Lower V_div and V_flu at high |Lambda| due to longer, softer beam s0.', ...
            'Keeps planform area S = 2sc and AR constant across sweep; matches prog2-prog4.', ...
            'Structural beam length changes with sweep.'; ...
            '4. Span Constant', ...
            'Structural s0 = 7.5 m (s = s0*cos Lambda)', ...
            'Overestimates V_div at high |Lambda| (prevents structural softening); slightly lowers V_flu.', ...
            'Keeps structural beam identical.', ...
            'Shrinks wing area S and AR as cos(Lambda).'; ...
            '5. Sweep Terms in B', ...
            'Consistent swept B (cos^3 Lambda) [Recommended]', ...
            'Lower (more conservative) V_flu at high |Lambda|; no effect on V_div.', ...
            'Applies exact Section 7.4 swept-strip kinematics and V_n = V*cos(Lambda) consistently with C_aero.', ...
            'Predicts ~4-6% lower V_flu than NACA 1014 s-prefactor (prog4.m).'; ...
            '5. Sweep Terms in B', ...
            'Straight-wing B with s0', ...
            'Overestimates V_flu at high |Lambda|; no effect on V_div.', ...
            'Direct copy of unswept Eq. 10.14.', ...
            'Inconsistent with swept C_aero kinematics.'; ...
            '6. Mode Shapes', ...
            '2-DoF (u^2 bend, u twist)', ...
            'Overestimates V_flu (misses straight-wing flutter completely because u^2 over-stiffens bending by 27%, inverting f_bend > f_tors).', ...
            'Simplest textbook baseline.', ...
            'Masks primary bending-torsion flutter.'; ...
            '6. Mode Shapes', ...
            '3-DoF (u^2 + u^3 bend, u twist) [Recommended]', ...
            'Restores f_bend < f_tors and captures V_flu across all sweep angles; converges within <= 0.81% of u^4 bending.', ...
            'Physically accurate and well-converged.', ...
            'Linear twist u is slightly stiffer than u + u^2.'; ...
            '6. Mode Shapes', ...
            '4-DoF (+u^3 bend, +u^2 twist)', ...
            'Lowers both V_div and V_flu further by softening torsion.', ...
            'Higher-order twist sensitivity check.', ...
            '3-DoF already captures the main physics; quadratic twist can over-soften without higher-order validation.'; ...
            '7. Mass Matrix A', ...
            'Fixed on s [Definitive v5]', ...
            'Zero effect on V_div; < 1% shift in V_flu vs. s0-mass.', ...
            'Keeps semi-wing mass constant (m s c = 1500 kg; full wing 3000 kg) over fixed planform area S = 2sc.', ...
            'Assumes mass per unit beam length scales with cos(Lambda) rather than staying constant.' ...
        };
    end

    function parseRegistrationNumber(app, regText)
        % Extract last 3 digits (d1, d2, d3) and compute wing structural properties
        digitsOnly = regexprep(strtrim(char(regText)), '[^0-9]', '');
        if numel(digitsOnly) < 3
            digitsOnly = '2211346';
            app.CustomRegEdit.Value = digitsOnly;
        end
        app.reg_str = digitsOnly;
        app.d1 = str2double(digitsOnly(end));
        app.d2 = str2double(digitsOnly(end-1));
        app.d3 = str2double(digitsOnly(end-2));

        app.xcm = 0.5 * app.c;
        app.xf  = (0.400 + 0.015 * app.d1) * app.c;
        app.e   = app.xf / app.c - 0.25;
        app.xA  = app.e * app.c;
        app.GJ  = (0.75 + 0.06 * app.d2) * 2.0e6;
        app.EI  = (0.75 + 0.06 * app.d3) * 6.0e7;

        app.RegParamsLabel.Text = sprintf( ...
            'd1=%d, d2=%d, d3=%d | xf=%.3fm | EI=%.2e | GJ=%.2e', ...
            app.d1, app.d2, app.d3, app.xf, app.EI, app.GJ);
    end

    function onStudentChanged(app, ~, ~)
        try
            val = app.StudentDropDown.Value;
            if strcmp(val, 'Custom')
                app.CustomRegEdit.Enable = 'on';
                app.parseRegistrationNumber(app.CustomRegEdit.Value);
            else
                app.CustomRegEdit.Enable = 'off';
                app.CustomRegEdit.Value  = val;
                app.parseRegistrationNumber(val);
            end
            app.runSimulation();
        catch ME
            uialert(app.UIFigure, ME.message, 'Student Update Error', 'Icon', 'error');
        end
    end

    function onCustomRegChanged(app, ~, ~)
        try
            app.parseRegistrationNumber(app.CustomRegEdit.Value);
            app.runSimulation();
        catch ME
            uialert(app.UIFigure, ME.message, 'Registration Update Error', 'Icon', 'error');
        end
    end

    function onAssumptionChanged(app, ~, ~)
        % Sync step highlight and immediately recompute when any dropdown changes
        try
            app.syncStepHighlight();
            app.runSimulation();
        catch ME
            uialert(app.UIFigure, ME.message, 'Model Update Error', 'Icon', 'error');
        end
    end

    function onRefreshButtonPushed(app, ~, ~)
        % Manually sync all UI inputs and force a full recalculation & redraw
        try
            if strcmp(app.StudentDropDown.Value, 'Custom')
                app.parseRegistrationNumber(app.CustomRegEdit.Value);
            else
                app.parseRegistrationNumber(app.StudentDropDown.Value);
            end

            snapped = round(app.LambdaSlider.Value / 5) * 5;
            snapped = max(5, min(30, snapped));
            app.LambdaSlider.Value = snapped;
            app.plot_Lams = [-snapped, 0, snapped];
            app.LambdaSliderLabel.Text = sprintf( ...
                '7. V-f / V-g Sweep |Lambda|: %d deg ([-%d, 0, +%d])', ...
                snapped, snapped, snapped);
            app.updateExportButtonLabels();

            app.syncStepHighlight();
            app.runSimulation();
        catch ME
            uialert(app.UIFigure, ME.message, 'Refresh Error', 'Icon', 'error');
        end
    end

    function onStepButtonPushed(app, stepIdx)
        % Apply one of the 4 model refinement presets and immediately re-run
        app.applyRefinementStep(stepIdx, true);
    end

    function onNextStepPushed(app, ~, ~)
        % Cycle through Steps 1 -> 2 -> 3 -> 4 -> 1
        if app.activeStep >= 1 && app.activeStep < 4
            nextIdx = app.activeStep + 1;
        else
            nextIdx = 1;
        end
        app.applyRefinementStep(nextIdx, true);
    end

    function applyRefinementStep(app, stepIdx, doRun)
        % Set all 6 model dropdowns to match the requested refinement step
        % (Structural damping stays fixed at Option 2: Proportional z = 1%)
        switch stepIdx
            case 1  % Coarse 2-DoF (Quasi-steady, 2D 2*pi, z = 1%)
                app.AeroDampDropDown.Value = 2;
                app.LiftDropDown.Value     = 1;
                app.StructDropDown.Value   = 2;
                app.SpanDropDown.Value     = 1;
                app.SweepBDropDown.Value   = 1;
                app.ShapeDropDown.Value    = 1;
            case 2  % + Unsteady Damping (Mthetadot = -1.2, z = 1%)
                app.AeroDampDropDown.Value = 3;
                app.LiftDropDown.Value     = 1;
                app.StructDropDown.Value   = 2;
                app.SpanDropDown.Value     = 1;
                app.SweepBDropDown.Value   = 1;
                app.ShapeDropDown.Value    = 1;
            case 3  % + Cubic Bending (3-DoF, z = 1%)
                app.AeroDampDropDown.Value = 3;
                app.LiftDropDown.Value     = 1;
                app.StructDropDown.Value   = 2;
                app.SpanDropDown.Value     = 1;
                app.SweepBDropDown.Value   = 1;
                app.ShapeDropDown.Value    = 2;
            case 4  % + 3D Finite-Wing (a_w, z = 1%)
                app.AeroDampDropDown.Value = 3;
                app.LiftDropDown.Value     = 2;
                app.StructDropDown.Value   = 2;
                app.SpanDropDown.Value     = 1;
                app.SweepBDropDown.Value   = 1;
                app.ShapeDropDown.Value    = 2;
        end
        app.syncStepHighlight();
        if doRun
            app.runSimulation();
        end
    end

    function syncStepHighlight(app)
        % Match current dropdown combination against Steps 1..4 (all with z = 1%)
        cfg = [ ...
            app.AeroDampDropDown.Value, ...
            app.LiftDropDown.Value, ...
            app.StructDropDown.Value, ...
            app.SpanDropDown.Value, ...
            app.SweepBDropDown.Value, ...
            app.ShapeDropDown.Value];

        presets = [ ...
            2, 1, 2, 1, 1, 1; ... % Step 1 (z = 1%)
            3, 1, 2, 1, 1, 1; ... % Step 2 (z = 1%)
            3, 1, 2, 1, 1, 2; ... % Step 3 (z = 1%)
            3, 2, 2, 1, 1, 2];    % Step 4 (z = 1%)

        matched = 0;
        for k = 1:4
            if isequal(cfg, presets(k, :))
                matched = k;
                break;
            end
        end
        app.activeStep = matched;

        if matched > 0
            app.StepHeaderLabel.Text = sprintf('Model Refinement Progression (Active: Step %d)', matched);
        else
            app.StepHeaderLabel.Text = 'Model Refinement Progression (Custom)';
        end

        % Apply subtle blue accent highlight to active preset button
        for k = 1:4
            if k == matched
                app.StepButtons(k).FontWeight      = 'bold';
                app.StepButtons(k).BackgroundColor = [0.85, 0.92, 1.00];
                app.StepButtons(k).FontColor       = [0.05, 0.25, 0.60];
            else
                app.StepButtons(k).FontWeight      = 'normal';
                app.StepButtons(k).BackgroundColor = [0.96, 0.96, 0.96];
                app.StepButtons(k).FontColor       = [0.15, 0.15, 0.15];
            end
        end
    end

    function onLambdaSliderChanging(app, ~, event)
        snapped = round(event.Value / 5) * 5;
        snapped = max(5, min(30, snapped));
        app.applyLambdaSelection(snapped);
    end

    function onLambdaSliderChanged(app, ~, ~)
        snapped = round(app.LambdaSlider.Value / 5) * 5;
        snapped = max(5, min(30, snapped));
        app.LambdaSlider.Value = snapped;
        app.applyLambdaSelection(snapped);
    end

    function applyLambdaSelection(app, lamMag)
        app.plot_Lams = [-lamMag, 0, lamMag];
        app.LambdaSliderLabel.Text = sprintf( ...
            '7. V-f / V-g Sweep |Lambda|: %d deg ([-%d, 0, +%d])', ...
            lamMag, lamMag, lamMag);
        app.updateExportButtonLabels();
        app.updatePlots();
    end

    function onColorModesToggled(app, ~, ~)
        if app.ColorModesButton.Value
            app.ColorModesButton.Text = 'Mode Colors: ON';
        else
            app.ColorModesButton.Text = 'Mode Colors: OFF';
        end
        app.updatePlots();
    end

    function onIncludeSvgToggled(app, ~, ~)
        % Toggle whether plot exports also save SVG files alongside PNG
        app.updateExportButtonLabels();
    end

    function updateExportButtonLabels(app)
        % Keep plot export button labels and distinct SVG toggle styling synchronized
        incSvg = ~isempty(app.IncludeSvgButton) && isvalid(app.IncludeSvgButton) ...
            && app.IncludeSvgButton.Value;

        if incSvg
            app.IncludeSvgButton.Text            = 'ON  |  PNG + SVG';
            app.IncludeSvgButton.BackgroundColor = [0.09, 0.52, 0.45];
            app.IncludeSvgButton.FontColor       = [1.00, 1.00, 1.00];
            app.IncludeSvgButton.FontWeight      = 'bold';
            if ~isempty(app.SvgToggleGrid) && isvalid(app.SvgToggleGrid)
                app.SvgToggleGrid.BackgroundColor = [0.89, 0.97, 0.95];
            end
            app.ExportButton.Text = 'Export All (TXT + PNG/SVG + A4 PDF)';
            fmtTag                = 'PNG+SVG';
        else
            app.IncludeSvgButton.Text            = 'OFF  |  PNG Only';
            app.IncludeSvgButton.BackgroundColor = [0.97, 0.92, 0.84];
            app.IncludeSvgButton.FontColor       = [0.46, 0.28, 0.05];
            app.IncludeSvgButton.FontWeight      = 'bold';
            if ~isempty(app.SvgToggleGrid) && isvalid(app.SvgToggleGrid)
                app.SvgToggleGrid.BackgroundColor = [0.95, 0.95, 0.97];
            end
            app.ExportButton.Text = 'Export All (TXT + PNG + A4 PDF)';
            fmtTag                = 'PNG';
        end

        if ~isempty(app.ExportCritBtn) && isvalid(app.ExportCritBtn)
            app.ExportCritBtn.Text = sprintf('Export Critical Speeds (%s)', fmtTag);
        end
        for p = 1:3
            if numel(app.ExportFreqBtns) >= p && isvalid(app.ExportFreqBtns(p))
                app.ExportFreqBtns(p).Text = sprintf('Export V-f (%d deg, %s)', app.plot_Lams(p), fmtTag);
            end
            if numel(app.ExportDampBtns) >= p && isvalid(app.ExportDampBtns(p))
                app.ExportDampBtns(p).Text = sprintf('Export V-g (%d deg, %s)', app.plot_Lams(p), fmtTag);
            end
        end
    end

    function onEqFontScaleChanged(app, ~, ~)
        % Re-render Tab 5 cards immediately when font size preset is changed
        try
            app.updateEquationsTab();
            drawnow;
        catch ME
            uialert(app.UIFigure, ME.message, 'Font Update Error', 'Icon', 'error');
        end
    end

    function onToggleLatexCodePushed(app, ~, ~)
        % Collapse or expand the LaTeX source code panel below Tab 5 cards
        if app.ToggleLatexBtn.Value
            app.ToggleLatexBtn.Text        = 'Hide LaTeX';
            app.EqLatexTextArea.Visible    = 'on';
            app.TabEquationsGrid.RowHeight = {'1x', 32, 26, 175};
        else
            app.ToggleLatexBtn.Text        = 'Show LaTeX';
            app.EqLatexTextArea.Visible    = 'off';
            app.TabEquationsGrid.RowHeight = {'1x', 32, 26, 0};
        end
    end

    function onCopyLatexPushed(app, ~, ~)
        % Copy the active report-ready LaTeX source code to the system clipboard
        try
            if isempty(app.lastLatexCode)
                app.updateEquationsTab();
            end
            clipboard('copy', app.lastLatexCode);
            uialert(app.UIFigure, ...
                'Active LaTeX formulas & closed-form matrices copied to clipboard.', ...
                'Copied to Clipboard', 'Icon', 'success');
        catch ME
            uialert(app.UIFigure, ME.message, 'Clipboard Error', 'Icon', 'error');
        end
    end

    function writeLatexFile(app, filename)
        % Write the active report-ready LaTeX source code to a .tex file
        if isempty(app.lastLatexCode)
            app.updateEquationsTab();
        end
        fid = fopen(filename, 'w');
        if fid < 0
            error('Could not open %s for writing.', filename);
        end
        cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>
        fprintf(fid, '%s\n', app.lastLatexCode);
    end

    function onExportTexPushed(app, ~, ~)
        % Save active LaTeX source code as Model_Formulas_and_Matrices.tex
        try
            fileName = 'Model_Formulas_and_Matrices.tex';
            app.writeLatexFile(fileName);
            uialert(app.UIFigure, ...
                sprintf('Saved %s in:\n%s', fileName, pwd), ...
                'LaTeX Export Complete', 'Icon', 'success');
        catch ME
            uialert(app.UIFigure, ME.message, 'LaTeX Export Error', 'Icon', 'error');
        end
    end

    function onTradeoffsViewChanged(app, ~, ~)
        % Refresh Tab 4 multi-line table immediately when filter or text size changes
        try
            app.updateTradeoffsTab();
            drawnow;
        catch ME
            uialert(app.UIFigure, ME.message, 'Trade-offs View Error', 'Icon', 'error');
        end
    end

    function onExportTradeoffsTxtPushed(app, ~, ~)
        % Export the Assumptions & Trade-offs table summary to a clean TXT file
        try
            if isempty(app.lastTradeoffsTxt)
                app.updateTradeoffsTab();
            end
            fileName = 'Model_Assumptions_and_Tradeoffs.txt';
            fid = fopen(fileName, 'w');
            if fid < 0
                error('Could not open %s for writing.', fileName);
            end
            cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>
            fprintf(fid, '%s', app.lastTradeoffsTxt);
            uialert(app.UIFigure, ...
                sprintf('Saved %s in:\n%s', fileName, pwd), ...
                'Export Complete', 'Icon', 'success');
        catch ME
            uialert(app.UIFigure, ME.message, 'Export Error', 'Icon', 'error');
        end
    end

    function S = computeSystemMatrices(app, lamDeg)
        % Assemble A, E, D, C_aero, B at sweep angle lamDeg using active assumptions
        S.aero_damp_opt = app.AeroDampDropDown.Value;
        S.lift_opt      = app.LiftDropDown.Value;
        S.struct_opt    = app.StructDropDown.Value;
        S.span_opt      = app.SpanDropDown.Value;
        S.sweep_B_opt   = app.SweepBDropDown.Value;
        S.shape_opt     = app.ShapeDropDown.Value;

        % 1. Aerodynamic damping parameters
        switch S.aero_damp_opt
            case 1  % None
                S.aero_damp_on = 0;
                S.Mthetadot    = 0;
            case 2  % Quasi-steady
                S.aero_damp_on = 1;
                S.Mthetadot    = 0;
            case 3  % Simplified unsteady
                S.aero_damp_on = 1;
                S.Mthetadot    = -1.2;
        end

        % 3. Structural damping ratios
        if S.struct_opt == 1
            S.z1 = 0.0;
            S.z2 = 0.0;
        else
            S.z1 = 0.01;
            S.z2 = 0.01;
        end

        % 4. Assumed mode shapes (DoF selection)
        switch S.shape_opt
            case 1  % 2-DoF (u^2 bend, u twist)
                nb = 1;
                nt = 1;
            case 2  % 3-DoF (+u^3 bend, u twist)
                nb = 2;
                nt = 1;
            case 3  % 4-DoF (+u^3 bend, +u^2 twist)
                nb = 2;
                nt = 2;
        end
        ndof   = nb + nt;
        S.nb   = nb;
        S.nt   = nt;
        S.ndof = ndof;
        pb     = (2 : nb+1).';
        pt     = (1 : nt).';

        % Sweep kinematics & span scaling
        Lam = deg2rad(lamDeg);
        cL  = cos(Lam);
        sL  = sin(Lam);

        if S.span_opt == 1
            s  = app.s_ref;
            s0 = s / cL;
        else
            s0 = app.s_ref;
            s  = s0 * cL;
        end

        % 2. Lift-curve slope. AR = 2s/c follows the projected span, so with
        % structural span (option 2) it shrinks with cos(Lambda)
        a1   = 2 * pi;
        S.AR = 2 * s / app.c;
        if S.lift_opt == 1
            S.a = a1;
        else
            S.a = a1 / (1 + a1 / (pi * S.AR));
        end

        c    = app.c;
        m    = app.m;
        xf   = app.xf;
        xA   = app.xA;
        EI   = app.EI;
        GJ   = app.GJ;
        u_gl = app.u_gl;
        w_gl = app.w_gl;

        % Mode shape basis functions and derivatives on u in [0, 1]
        r   = xA * sL / s0;
        b   = u_gl .^ pb;
        db  = pb .* (u_gl .^ (pb - 1)) / s0;
        dbb = pb .* (pb - 1) .* (u_gl .^ (pb - 2)) / s0^2;
        t   = u_gl .^ pt;
        dt  = pt .* (u_gl .^ (pt - 1)) / s0;

        % STRUCTURAL INERTIA MATRIX A (ndof x ndof) - v5 fixed planform mass on s
        A = zeros(ndof);
        A(1:nb, 1:nb)           = c * (b .* w_gl) * b.';
        A(1:nb, nb+1:ndof)      = (c^2/2 - c*xf) * (b .* w_gl) * t.';
        A(nb+1:ndof, 1:nb)      = A(1:nb, nb+1:ndof).';
        A(nb+1:ndof, nb+1:ndof) = (c^3/3 - xf*c^2 + xf^2*c) * (t .* w_gl) * t.';
        S.A = m * s * A;

        % STRUCTURAL STIFFNESS MATRIX E (ndof x ndof)
        E = zeros(ndof);
        E(1:nb, 1:nb)           = EI * s0 * (dbb .* w_gl) * dbb.';
        E(nb+1:ndof, nb+1:ndof) = GJ * s0 * (dt .* w_gl)  * dt.';
        S.E = E;

        % PROPORTIONAL STRUCTURAL DAMPING D = alpha*A + beta*E
        if S.z1 == 0 && S.z2 == 0
            alpha = 0;
            beta  = 0;
        else
            omega2 = sort(real(eig(S.A \ S.E)));
            w1     = sqrt(max(omega2(1), 0));
            w2     = sqrt(max(omega2(2), 0));
            alpha  = 2 * w1 * w2 * (-S.z2 * w1 + S.z1 * w2) / (w2^2 - w1^2);
            beta   = 2 * (S.z2 * w2 - S.z1 * w1) / (w2^2 - w1^2);
        end
        S.D = alpha * S.A + beta * S.E;

        % AERODYNAMIC STIFFNESS MATRIX C_aero (ndof x ndof)
        Hb       = (u_gl - r) .^ pb;
        Ht       = -xA * cL * ((u_gl - r) .^ pt);
        H        = [Hb; Ht];
        T        = [db * sL; t * cL];
        S.C_aero = 0.5 * c * S.a * cL * s0 * (H .* w_gl) * T.';

        % AERODYNAMIC DAMPING MATRIX B (ndof x ndof)
        if S.sweep_B_opt == 1
            G  = H;
            cf = cL;
        else
            G  = [b; -xA * t];
            cf = 1;
        end
        B = zeros(ndof);
        B(:, 1:nb)              = 0.5 * c * S.a * cf * s0 * (G .* w_gl) * b.';
        B(nb+1:ndof, nb+1:ndof) = (-c^3 * s0 * cf^3 * S.Mthetadot / 8) * (t .* w_gl) * t.';
        S.B = B;
    end

    function runSimulation(app)
        % Core v5 Aeroelastic Solver (fixed planform mass A = m * s * A)
        % Protected against overlapping callbacks so rapid dropdown edits never stall
        if app.isSimulating
            app.pendingRerun = true;
            return;
        end
        app.isSimulating = true;

        try
            app.UIFigure.Pointer = 'watch';
        catch
        end
        drawnow;

        try
            keepRunning = true;
            while keepRunning
                app.pendingRerun = false;

                Vel = app.velstart : app.velinc : app.velend;
                nV  = length(Vel);
                nL  = length(app.Lam_deg);

                S0       = app.computeSystemMatrices(app.Lam_deg(1));
                ndof     = S0.ndof;
                n_states = 2 * ndof;

                app.ndof     = ndof;
                app.n_states = n_states;

                Vdiv     = NaN(1, nL);
                Vflu     = NaN(1, nL);
                tol_damp = 1e-6;   % [%] round-off tolerance for flutter crossing
                freq_all = NaN(n_states, nV, nL);
                damp_all = NaN(n_states, nV, nL);
                rho      = app.rho;

                %% SWEEP-ANGLE LOOP
                for iL = 1:nL
                    S            = app.computeSystemMatrices(app.Lam_deg(iL));
                    A            = S.A;
                    E            = S.E;
                    D            = S.D;
                    C_aero       = S.C_aero;
                    B            = S.B;
                    aero_damp_on = S.aero_damp_on;

                    %% VELOCITY LOOP
                    detE        = det(E);
                    det_prev    = NaN;
                    damp_prev   = NaN(n_states, 1);
                    lambda_prev = NaN(n_states, 1);

                    for iV = 1:nV
                        V = Vel(iV);
                        K = rho * V^2 * C_aero + E;
                        C = aero_damp_on * rho * V * B + D;

                        % Static divergence detection via det(K) = 0
                        det_curr = det(K) / detE;
                        if iV > 1 && isnan(Vdiv(iL)) && det_prev > 0 && det_curr <= 0
                            Vdiv(iL) = Vel(iV-1) - det_prev * (V - Vel(iV-1)) / (det_curr - det_prev);
                        end
                        det_prev = det_curr;

                        % First-order state-space eigenvalue problem with smooth mode tracking
                        Mat    = [zeros(ndof), eye(ndof); -A \ K, -A \ C];
                        lambda = eig(Mat);
                        if iV == 1
                            [~, order] = sortrows([imag(lambda), real(lambda)]);
                            lambda     = lambda(order);
                        else
                            pairs        = matchpairs(abs(lambda - lambda_prev.'), 1e6);
                            [~, inv_ord] = sort(pairs(:, 2));
                            lambda       = lambda(pairs(inv_ord, 1));
                        end
                        lambda_prev = lambda;

                        re        = real(lambda);
                        im        = imag(lambda);
                        omega_n   = sqrt(re.^2 + im.^2);
                        damp_curr = -100 * re ./ omega_n;
                        freq_curr = abs(im) / (2 * pi);

                        % Flutter detection: first oscillatory mode (f > 0.1 Hz) whose
                        % damping crosses 0% from above, with a tolerance so round-off
                        % in undamped cases (B = 0, z = 0) is not read as flutter
                        if iV > 1 && isnan(Vflu(iL))
                            osc   = abs(im) / (2 * pi) > 0.1;
                            m_idx = find(osc & damp_curr < -tol_damp & damp_prev >= -tol_damp, 1);
                            if ~isempty(m_idx)
                                d_1      = damp_prev(m_idx);
                                d_2      = damp_curr(m_idx);
                                Vflu(iL) = Vel(iV-1) - d_1 * (V - Vel(iV-1)) / (d_2 - d_1);
                            end
                        end
                        damp_prev = damp_curr;

                        freq_all(:, iV, iL) = freq_curr;
                        damp_all(:, iV, iL) = damp_curr;
                    end
                end

                % Flutter is accepted only below the divergence speed (README criterion)
                for iL = 1:nL
                    if ~isnan(Vdiv(iL)) && ~isnan(Vflu(iL)) && Vflu(iL) >= Vdiv(iL)
                        Vflu(iL) = NaN;
                    end
                end

                app.Vel      = Vel;
                app.Vdiv     = Vdiv;
                app.Vflu     = Vflu;
                app.freq_all = freq_all;
                app.damp_all = damp_all;

                % Refresh summary table, trade-offs table, graphical formulas/matrices, and plots
                app.updateSummaryTable();
                app.updateTradeoffsTab();
                app.updateEquationsTab();
                app.updatePlots();
                drawnow;

                keepRunning = app.pendingRerun;
            end
        catch ME
            app.isSimulating = false;
            app.pendingRerun = false;
            try
                app.UIFigure.Pointer = 'arrow';
            catch
            end
            rethrow(ME);
        end

        app.isSimulating = false;
        try
            app.UIFigure.Pointer = 'arrow';
        catch
        end
        drawnow;
    end

    function updateSummaryTable(app)
        nL = length(app.Lam_deg);
        tblData = cell(nL, 3);
        for iL = 1:nL
            tblData{iL, 1} = app.Lam_deg(iL);
            if isnan(app.Vdiv(iL))
                tblData{iL, 2} = 'NaN';
            else
                tblData{iL, 2} = round(app.Vdiv(iL), 2);
            end
            if isnan(app.Vflu(iL))
                tblData{iL, 3} = 'NaN';
            else
                tblData{iL, 3} = round(app.Vflu(iL), 2);
            end
        end
        app.SummaryTable.Data = tblData;
    end

    function lbl = makeTableCellLabel(~, parentGrid, txt, fontSize, fontColor, isBold, hAlign)
        % Create a multi-line word-wrapped table cell label safely across MATLAB versions
        weight = 'normal';
        if isBold
            weight = 'bold';
        end
        lbl = uilabel(parentGrid, ...
            'Text', txt, ...
            'FontSize', fontSize, ...
            'FontWeight', weight, ...
            'FontColor', fontColor, ...
            'HorizontalAlignment', hAlign, ...
            'VerticalAlignment', 'top');
        try
            lbl.WordWrap = 'on';
        catch
        end
    end

    function updateTradeoffsTab(app)
        % Update top summary banner + native 6-column multi-line wrapped comparison table
        ad = app.AeroDampDropDown.Value;
        li = app.LiftDropDown.Value;
        st = app.StructDropDown.Value;
        sp = app.SpanDropDown.Value;
        sb = app.SweepBDropDown.Value;
        sh = app.ShapeDropDown.Value;

        activeMask = false(15, 1);
        activeMask(ad)      = true;
        activeMask(3 + li)  = true;
        activeMask(5 + st)  = true;
        activeMask(7 + sp)  = true;
        activeMask(9 + sb)  = true;
        activeMask(11 + sh) = true;
        activeMask(15)      = true;

        aeroNames  = {'No Aero Damp (B=0)', 'Quasi-steady (Mthetadot=0)', 'Unsteady (Mthetadot=-1.2)'};
        liftNames  = {'2D 2*pi', '3D a_w'};
        strNames   = {'z=0%', 'z=1%'};
        spanNames  = {'Fixed s=7.5m', 'Fixed s0=7.5m'};
        swBNames   = {'Swept B (cos^3)', 'Straight-wing B'};
        shapeNames = {'2-DoF', '3-DoF', '4-DoF'};

        if app.activeStep > 0
            stepTag = sprintf('Step %d Preset', app.activeStep);
        else
            stepTag = 'Custom Configuration';
        end

        notes = {};
        if ad == 1
            notes{end+1} = 'UNPHYSICAL undamped aero (overestimates V_flu; coalescence flutter from circulatory stiffness only)'; %#ok<AGROW>
        elseif ad == 2
            notes{end+1} = 'Conservative V_flu (omits unsteady pitch damping)'; %#ok<AGROW>
        else
            notes{end+1} = 'Realistic unsteady strip-theory pitch damping'; %#ok<AGROW>
        end

        if sh == 1
            notes{end+1} = 'OVERESTIMATES V_flu near Lambda=0 (2-DoF u^2 over-stiffens bending by 27%)'; %#ok<AGROW>
        elseif sh == 2
            notes{end+1} = 'Well-converged 3-DoF bending-torsion coupling'; %#ok<AGROW>
        else
            notes{end+1} = '4-DoF softened torsion (lower V_div & V_flu sensitivity check)'; %#ok<AGROW>
        end

        if li == 1
            notes{end+1} = 'Conservative 2D lift (2*pi)'; %#ok<AGROW>
        else
            notes{end+1} = '3D tip-relief lift (a_w, higher V_div & V_flu)'; %#ok<AGROW>
        end

        if st == 1
            notes{end+1} = 'Conservative z=0% damping'; %#ok<AGROW>
        else
            notes{end+1} = 'Realistic z=1% proportional damping'; %#ok<AGROW>
        end

        if sp == 2
            notes{end+1} = 'Fixed s0 overestimates swept V_div (shrinks planform area)'; %#ok<AGROW>
        end
        if sb == 2
            notes{end+1} = 'Straight-wing B overestimates swept V_flu'; %#ok<AGROW>
        end

        line1 = sprintf('ACTIVE MODEL [%s | Reg %s]: %s | %s | %s | %s | %s | %s | Fixed-s Mass A', ...
            stepTag, app.reg_str, aeroNames{ad}, liftNames{li}, strNames{st}, ...
            spanNames{sp}, swBNames{sb}, shapeNames{sh});
        line2 = ['FIDELITY & CONSERVATISM: ' strjoin(notes, '; ') '.'];
        app.TradeoffsBanner.Value = {line1; line2};

        filterMode = 'all';
        if ~isempty(app.TradeoffsFilterDropDown) && isvalid(app.TradeoffsFilterDropDown)
            filterMode = app.TradeoffsFilterDropDown.Value;
        end
        fontPt = 12;
        if ~isempty(app.TradeoffsFontDropDown) && isvalid(app.TradeoffsFontDropDown)
            fontPt = app.TradeoffsFontDropDown.Value;
        end

        % Determine visible rows
        visRows = [];
        for r = 1:15
            if strcmp(filterMode, 'all') || activeMask(r)
                visRows(end+1) = r; %#ok<AGROW>
            end
        end

        % Measure available table width so multi-line row heights never clip vertically
        availW = 1040;
        try
            pos = app.TabTradeoffs.InnerPosition;
            if numel(pos) >= 3 && pos(3) > 400
                availW = pos(3) - 20;
            end
        catch
        end

        % Column layout shared identically by header and every table row
        colWidths = {62, 122, 180, '1.45x', '1.15x', '1.15x'};
        flexTotal = max(360, availW - (62 + 122 + 180 + 78));
        pxW = [62, 122, 180, ...
            flexTotal * (1.45 / 3.75), ...
            flexTotal * (1.15 / 3.75), ...
            flexTotal * (1.15 / 3.75)];

        % Conservative characters-per-line estimate (accounts for word wrapping & bold text)
        avgCharPx = fontPt * 0.68;
        lineH     = round(fontPt * 1.52);

        % Rebuild scrollable 6-column multi-line table rows
        bodyGrid = app.TradeoffsBodyGrid;
        delete(allchild(bodyGrid));

        nVis = numel(visRows);
        rowHeights = cell(1, nVis);

        exportLines = { ...
            '# SWEPT-WING AEROELASTICITY (v5) - ASSUMPTIONS & TRADE-OFFS'; ...
            ''; line1; line2; ...
            '========================================================================'; ''};

        for k = 1:nVis
            r     = visRows(k);
            isAct = activeMask(r);

            if isAct
                statusTxt = 'ACTIVE';
                rowBg     = [0.89, 0.94, 1.00];
                txtColor  = [0.06, 0.22, 0.52];
            else
                statusTxt = '';
                if mod(k, 2) == 1
                    rowBg = [1.00, 1.00, 1.00];
                else
                    rowBg = [0.97, 0.98, 0.995];
                end
                txtColor  = [0.15, 0.17, 0.20];
            end

            cellsTxt = { ...
                statusTxt, ...
                app.tradeoffCatalog{r, 1}, ...
                app.tradeoffCatalog{r, 2}, ...
                app.tradeoffCatalog{r, 3}, ...
                app.tradeoffCatalog{r, 4}, ...
                app.tradeoffCatalog{r, 5}};

            % Compute required wrapped line count across all 6 columns
            maxLines = 1;
            for cIdx = 2:6
                cpl = max(10, floor((pxW(cIdx) - 8) / avgCharPx));
                estLines = ceil(numel(cellsTxt{cIdx}) / (cpl * 0.84));
                if estLines > maxLines
                    maxLines = estLines;
                end
            end
            rowHeights{k} = max(42, maxLines * lineH + 18);

            % Create 1x6 row grid inside the scrollable table body
            rGrid = uigridlayout(bodyGrid, [1, 6]);
            rGrid.Layout.Row      = k;
            rGrid.Layout.Column   = 1;
            rGrid.ColumnWidth     = colWidths;
            rGrid.RowHeight       = {'1x'};
            rGrid.Padding         = [6, 7, 6, 7];
            rGrid.ColumnSpacing   = 8;
            rGrid.BackgroundColor = rowBg;

            % Column 1: Status
            c1 = app.makeTableCellLabel(rGrid, cellsTxt{1}, fontPt - 1, txtColor, true, 'center');
            c1.Layout.Column = 1;

            % Column 2: Category
            c2 = app.makeTableCellLabel(rGrid, cellsTxt{2}, fontPt, txtColor, true, 'left');
            c2.Layout.Column = 2;

            % Column 3: Option
            c3 = app.makeTableCellLabel(rGrid, cellsTxt{3}, fontPt, txtColor, isAct, 'left');
            c3.Layout.Column = 3;

            % Columns 4-6: Effect, Why Choose It, Why Not Choose It (all multi-line wrapped)
            for cIdx = 4:6
                cLbl = app.makeTableCellLabel(rGrid, cellsTxt{cIdx}, fontPt, txtColor, isAct, 'left');
                cLbl.Layout.Column = cIdx;
            end

            % Add row to plain-text export buffer
            if isAct
                tag = '[ACTIVE] ';
            else
                tag = '[Option] ';
            end
            exportLines{end+1} = sprintf('%s%s  |  %s', tag, cellsTxt{2}, cellsTxt{3}); %#ok<AGROW>
            exportLines{end+1} = ['   Effect on V_div / V_flu : ', cellsTxt{4}]; %#ok<AGROW>
            exportLines{end+1} = ['   Why Choose It           : ', cellsTxt{5}]; %#ok<AGROW>
            exportLines{end+1} = ['   Why Not Choose It       : ', cellsTxt{6}]; %#ok<AGROW>
            exportLines{end+1} = ''; %#ok<AGROW>
        end

        bodyGrid.RowHeight   = rowHeights;
        bodyGrid.ColumnWidth = {'1x'};
        app.lastTradeoffsTxt = strjoin(exportLines, newline);
    end

    function prepFormulaCanvas(~, ax)
        % Reset and configure a clean white paper-style axes for LaTeX rendering
        cla(ax, 'reset');
        set(ax, 'Color', [1, 1, 1], ...
            'XLim', [0, 1], 'YLim', [0, 1], ...
            'XTick', [], 'YTick', [], ...
            'XColor', 'none', 'YColor', 'none', ...
            'Box', 'off');
        try
            ax.Toolbar.Visible = 'off';
            disableDefaultInteractivity(ax);
        catch
        end
        hold(ax, 'on');
        rectangle(ax, 'Position', [0.003, 0.003, 0.994, 0.994], ...
            'EdgeColor', [0.82, 0.86, 0.92], 'LineWidth', 1.1);
    end

    function F = getActiveFormulaStrings(app)
        % Single source of truth for all LaTeX strings displayed in Tab 5 and exported to A4 PDF
        ad = app.AeroDampDropDown.Value;
        li = app.LiftDropDown.Value;
        st = app.StructDropDown.Value;
        sp = app.SpanDropDown.Value;
        sb = app.SweepBDropDown.Value;
        sh = app.ShapeDropDown.Value;

        F.ad = ad; F.li = li; F.st = st; F.sp = sp; F.sb = sb; F.sh = sh;

        if app.activeStep > 0
            F.stepLabel = ['Step ' num2str(app.activeStep) ' Preset'];
        else
            F.stepLabel = 'Custom Model';
        end
        dofTags  = {'2-DoF', '3-DoF', '4-DoF'};
        F.dofStr = dofTags{sh};

        % 1. Governing Equations of Motion
        if ad == 1 && st == 1
            F.eomTex  = '$\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{B} = \mathbf{0},\;\mathbf{D} = \mathbf{0})$';
            F.ceffTex = '$\mathbf{C}_{\mathrm{eff}}(V) = \mathbf{0}, \qquad \mathbf{K}_{\mathrm{eff}}(V) = \rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E} = \mathbf{K}_{\mathrm{aero}} + \mathbf{E}$';
        elseif ad == 1 && st == 2
            F.eomTex  = '$\mathbf{A}\ddot{\mathbf{q}} + \mathbf{D}\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{B} = \mathbf{0})$';
            F.ceffTex = '$\mathbf{C}_{\mathrm{eff}}(V) = \mathbf{D}, \qquad \mathbf{K}_{\mathrm{eff}}(V) = \rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E} = \mathbf{K}_{\mathrm{aero}} + \mathbf{E}$';
        elseif ad > 1 && st == 1
            F.eomTex  = '$\mathbf{A}\ddot{\mathbf{q}} + \rho V \mathbf{B}\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{D} = \mathbf{0})$';
            F.ceffTex = '$\mathbf{C}_{\mathrm{eff}}(V) = \rho V \mathbf{B}, \qquad \mathbf{K}_{\mathrm{eff}}(V) = \rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E} = \mathbf{K}_{\mathrm{aero}} + \mathbf{E}$';
        else
            F.eomTex  = '$\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0}$';
            F.ceffTex = '$\mathbf{C}_{\mathrm{eff}}(V) = \rho V \mathbf{B} + \mathbf{D}, \qquad \mathbf{K}_{\mathrm{eff}}(V) = \rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E} = \mathbf{K}_{\mathrm{aero}} + \mathbf{E}$';
        end
        F.ssTex = '$\dot{\mathbf{x}} = \mathbf{M}_{\mathrm{ss}}\mathbf{x}, \qquad \mathbf{x} = \left[\begin{array}{c} \mathbf{q} \\ \dot{\mathbf{q}} \end{array}\right], \qquad \mathbf{M}_{\mathrm{ss}} = \left[\begin{array}{cc} \mathbf{0} & \mathbf{I} \\ -\mathbf{A}^{-1}\mathbf{K}_{\mathrm{eff}} & -\mathbf{A}^{-1}\mathbf{C}_{\mathrm{eff}} \end{array}\right]$';

        % 2. Assumed Mode Shapes
        switch sh
            case 1
                F.qTex  = '$\mathbf{q} = \left[\; q_{b1},\; q_{t1} \;\right]^{T}$~~(2-DoF)';
                F.wtTex = '$w(u,t) = u^{2} q_{b1}(t), \qquad \theta(u,t) = u\, q_{t1}(t)$';
            case 2
                F.qTex  = '$\mathbf{q} = \left[\; q_{b1},\; q_{b2},\; q_{t1} \;\right]^{T}$~~(3-DoF)';
                F.wtTex = '$w(u,t) = u^{2} q_{b1}(t) + u^{3} q_{b2}(t), \qquad \theta(u,t) = u\, q_{t1}(t)$';
            case 3
                F.qTex  = '$\mathbf{q} = \left[\; q_{b1},\; q_{b2},\; q_{t1},\; q_{t2} \;\right]^{T}$~~(4-DoF)';
                F.wtTex = '$w(u,t) = u^{2} q_{b1}(t) + u^{3} q_{b2}(t), \qquad \theta(u,t) = u\, q_{t1}(t) + u^{2} q_{t2}(t)$';
        end

        % 3. Geometry, Mass & Aerodynamics
        if sp == 1
            F.spanTex = 'Span held constant (projected):~~$s = s_{\mathrm{ref}}, \quad s_{0} = \frac{s}{\cos\Lambda}, \quad S = 2sc = \mathrm{const.}$';
        else
            F.spanTex = 'Span held constant (structural):~~$s_{0} = s_{\mathrm{ref}}, \quad s = s_{0}\cos\Lambda, \quad S = 2s_{0}c\cos\Lambda$';
        end
        if li == 1
            F.liftTex = 'Lift-curve slope (2D thin-airfoil):~~$a = 2\pi$';
        elseif sp == 1
            F.liftTex = 'Lift-curve slope (3D finite wing):~~$a = \frac{2\pi}{1 + 2/\mathrm{AR}}, \quad \mathrm{AR} = \frac{2s}{c} = \mathrm{const.}$';
        else
            F.liftTex = 'Lift-curve slope (3D finite wing):~~$a = \frac{2\pi}{1 + 2/\mathrm{AR}}, \quad \mathrm{AR} = \frac{2s}{c} = \frac{2s_{0}\cos\Lambda}{c}$';
        end
        F.massTex = 'Inertia scaling (v5 fixed planform mass):~~$\mathbf{A} \propto m\,s, \quad M_{\mathrm{semiwing}} = m s c$~~(Report Eq. 17)';
        F.kinTex  = 'Swept-strip offset:~~$r = \frac{x_{A}\sin\Lambda}{s_{0}}, \quad x_{A} = e c = x_{f} - \frac{c}{4}, \quad q = \frac{1}{2}\rho V^{2}, \quad p = \rho V$';

        % 4. Stability Criteria
        F.divTex = 'Static divergence:~~$\det\!\left(\rho V_{\mathrm{div}}^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right) = 0$';
        F.fluTex = 'Dynamic flutter:~~$\zeta = -\frac{100\,\mathrm{Re}(\lambda)}{|\lambda|} = 0\%, \quad f = \frac{|\mathrm{Im}(\lambda)|}{2\pi} > 0.1\;\mathrm{Hz}, \quad V_{\mathrm{flu}} < V_{\mathrm{div}}$';

        % Card 2: Structural Inertia Matrix A
        F.aHeader = ['\textbf{Structural Inertia Matrix} $\mathbf{A}$~~(' F.dofStr ', fixed planform mass on $s$, Report Eq. 17 form)'];
        switch sh
            case 1
                F.texA = [ ...
                    '$\mathbf{A} = m \left[\begin{array}{cc} ' ...
                    '\frac{s c}{5} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\[12pt] ' ...
                    '\frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) ' ...
                    '\end{array}\right]$'];
            case 2
                F.texA = [ ...
                    '$\mathbf{A} = m \left[\begin{array}{ccc} ' ...
                    '\frac{s c}{5} & \frac{s c}{6} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\[11pt] ' ...
                    '\frac{s c}{6} & \frac{s c}{7} & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\[11pt] ' ...
                    '\frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) ' ...
                    '\end{array}\right]$'];
            case 3
                F.texA = [ ...
                    '$\mathbf{A} = m \left[\begin{array}{cccc} ' ...
                    '\frac{s c}{5} & \frac{s c}{6} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\[10pt] ' ...
                    '\frac{s c}{6} & \frac{s c}{7} & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{6}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\[10pt] ' ...
                    '\frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) & \frac{s}{4}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) \\[10pt] ' ...
                    '\frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{6}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{4}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) & \frac{s}{5}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) ' ...
                    '\end{array}\right]$'];
        end
        F.aFoot = 'Symmetric positive-definite mass matrix evaluated on projected span $s$ so semi-wing mass $M_{\mathrm{semiwing}} = m s c$ stays constant with sweep.';

        % Card 3: Structural Stiffness Matrix E & Damping D
        F.edHeader = ['\textbf{Structural Stiffness Matrix} $\mathbf{E}$ \textbf{\& Structural Damping Matrix} $\mathbf{D}$~~(' F.dofStr ', beam span $s_{0}$)'];
        switch sh
            case 1
                F.texE = [ ...
                    '$\mathbf{E} = \left[\begin{array}{cc} ' ...
                    '\frac{4 E I}{s_{0}^{3}} & 0 \\[12pt] ' ...
                    '0 & \frac{G J}{s_{0}} ' ...
                    '\end{array}\right]$'];
            case 2
                F.texE = [ ...
                    '$\mathbf{E} = \left[\begin{array}{ccc} ' ...
                    '\frac{4 E I}{s_{0}^{3}} & \frac{6 E I}{s_{0}^{3}} & 0 \\[11pt] ' ...
                    '\frac{6 E I}{s_{0}^{3}} & \frac{12 E I}{s_{0}^{3}} & 0 \\[11pt] ' ...
                    '0 & 0 & \frac{G J}{s_{0}} ' ...
                    '\end{array}\right]$'];
            case 3
                F.texE = [ ...
                    '$\mathbf{E} = \left[\begin{array}{cccc} ' ...
                    '\frac{4 E I}{s_{0}^{3}} & \frac{6 E I}{s_{0}^{3}} & 0 & 0 \\[10pt] ' ...
                    '\frac{6 E I}{s_{0}^{3}} & \frac{12 E I}{s_{0}^{3}} & 0 & 0 \\[10pt] ' ...
                    '0 & 0 & \frac{G J}{s_{0}} & \frac{G J}{s_{0}} \\[10pt] ' ...
                    '0 & 0 & \frac{G J}{s_{0}} & \frac{4 G J}{3 s_{0}} ' ...
                    '\end{array}\right]$'];
        end
        if st == 1
            F.texD1 = 'Structural damping (disabled):~~$\mathbf{D} = \mathbf{0} \qquad (\zeta_{1} = \zeta_{2} = 0\%)$';
            F.texD2 = '';
        else
            F.texD1 = 'Rayleigh proportional damping ($\zeta_{1} = \zeta_{2} = 1\%$):~~$\mathbf{D} = \alpha \mathbf{A} + \beta \mathbf{E}$';
            F.texD2 = '$\alpha = \frac{2 \omega_{1} \omega_{2} (\zeta_{1}\omega_{2} - \zeta_{2}\omega_{1})}{\omega_{2}^{2} - \omega_{1}^{2}}, \qquad \beta = \frac{2 (\zeta_{2}\omega_{2} - \zeta_{1}\omega_{1})}{\omega_{2}^{2} - \omega_{1}^{2}}$';
        end

        % Card 4: Aerodynamic Damping Matrix B
        if ad == 1
            F.bHeader = ['\textbf{Aerodynamic Damping Matrix} $\mathbf{B}$~~(' F.dofStr ', Disabled)'];
            F.texB    = '$\mathbf{B} = \mathbf{0}$~~(Aerodynamic damping disabled; $\mathbf{C}_{\mathrm{eff}} = \mathbf{D}$)';
        else
            if ad == 2
                mTag = 'Quasi-steady: $M_{\dot{\theta}} = 0$';
            else
                mTag = 'Unsteady: $M_{\dot{\theta}} = -1.2$';
            end
            if sb == 1
                F.bHeader = ['\textbf{Aerodynamic Damping Matrix} $\mathbf{B}$~~(' F.dofStr ', Consistent Swept, ' mTag ')'];
                if ad == 2
                    t11 = '0'; t12 = '0'; t22 = '0';
                else
                    t11 = '-\frac{c^{3} s_{0} c_{\Lambda}^{3} M_{\dot{\theta}}}{24}';
                    t12 = '-\frac{c^{3} s_{0} c_{\Lambda}^{3} M_{\dot{\theta}}}{32}';
                    t22 = '-\frac{c^{3} s_{0} c_{\Lambda}^{3} M_{\dot{\theta}}}{40}';
                end
                switch sh
                    case 1
                        if ad == 3
                            t11 = '-\frac{c^{3} s_{0} \cos^{3}\Lambda\, M_{\dot{\theta}}}{24}';
                        end
                        F.texB = [ ...
                            '$\mathbf{B} = \left[\begin{array}{cc} ' ...
                            '\frac{1}{2} c a s \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & 0 \\[12pt] ' ...
                            '-\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) & ' t11 ' ' ...
                            '\end{array}\right]$'];
                    case 2
                        if ad == 3
                            t11 = '-\frac{c^{3} s_{0} \cos^{3}\Lambda\, M_{\dot{\theta}}}{24}';
                        end
                        F.texB = [ ...
                            '$\mathbf{B} = \left[\begin{array}{ccc} ' ...
                            '\frac{1}{2} c a s \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & \frac{1}{2} c a s \!\left(\frac{1}{6} - \frac{2r}{5} + \frac{r^{2}}{4}\right) & 0 \\[11pt] ' ...
                            '\frac{1}{2} c a s \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) & \frac{1}{2} c a s \!\left(\frac{1}{7} - \frac{r}{2} + \frac{3r^{2}}{5} - \frac{r^{3}}{4}\right) & 0 \\[11pt] ' ...
                            '-\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) & -\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{5} - \frac{r}{4}\right) & ' t11 ' ' ...
                            '\end{array}\right]$'];
                    case 3
                        F.texB = [ ...
                            '$\mathbf{B} = \left[\begin{array}{cccc} ' ...
                            '\frac{1}{2} c a s \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & \frac{1}{2} c a s \!\left(\frac{1}{6} - \frac{2r}{5} + \frac{r^{2}}{4}\right) & 0 & 0 \\[10pt] ' ...
                            '\frac{1}{2} c a s \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) & \frac{1}{2} c a s \!\left(\frac{1}{7} - \frac{r}{2} + \frac{3r^{2}}{5} - \frac{r^{3}}{4}\right) & 0 & 0 \\[10pt] ' ...
                            '-\frac{1}{2} c a s x_{A} c_{\Lambda} \!\left(\frac{1}{4} - \frac{r}{3}\right) & -\frac{1}{2} c a s x_{A} c_{\Lambda} \!\left(\frac{1}{5} - \frac{r}{4}\right) & ' t11 ' & ' t12 ' \\[10pt] ' ...
                            '-\frac{1}{2} c a s x_{A} c_{\Lambda} \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & -\frac{1}{2} c a s x_{A} c_{\Lambda} \!\left(\frac{1}{6} - \frac{2r}{5} + \frac{r^{2}}{4}\right) & ' t12 ' & ' t22 ' ' ...
                            '\end{array}\right]$'];
                end
            else
                F.bHeader = ['\textbf{Aerodynamic Damping Matrix} $\mathbf{B}$~~(' F.dofStr ', Straight-Wing Eq. 10.14 with $s_{0}$, ' mTag ')'];
                if ad == 2
                    t11 = '0'; t12 = '0'; t22 = '0';
                else
                    t11 = '-\frac{c^{3} s_{0} M_{\dot{\theta}}}{24}';
                    t12 = '-\frac{c^{3} s_{0} M_{\dot{\theta}}}{32}';
                    t22 = '-\frac{c^{3} s_{0} M_{\dot{\theta}}}{40}';
                end
                switch sh
                    case 1
                        F.texB = [ ...
                            '$\mathbf{B} = \left[\begin{array}{cc} ' ...
                            '\frac{c a s_{0}}{10} & 0 \\[12pt] ' ...
                            '-\frac{c a x_{A} s_{0}}{8} & ' t11 ' ' ...
                            '\end{array}\right]$'];
                    case 2
                        F.texB = [ ...
                            '$\mathbf{B} = \left[\begin{array}{ccc} ' ...
                            '\frac{c a s_{0}}{10} & \frac{c a s_{0}}{12} & 0 \\[11pt] ' ...
                            '\frac{c a s_{0}}{12} & \frac{c a s_{0}}{14} & 0 \\[11pt] ' ...
                            '-\frac{c a x_{A} s_{0}}{8} & -\frac{c a x_{A} s_{0}}{10} & ' t11 ' ' ...
                            '\end{array}\right]$'];
                    case 3
                        F.texB = [ ...
                            '$\mathbf{B} = \left[\begin{array}{cccc} ' ...
                            '\frac{c a s_{0}}{10} & \frac{c a s_{0}}{12} & 0 & 0 \\[10pt] ' ...
                            '\frac{c a s_{0}}{12} & \frac{c a s_{0}}{14} & 0 & 0 \\[10pt] ' ...
                            '-\frac{c a x_{A} s_{0}}{8} & -\frac{c a x_{A} s_{0}}{10} & ' t11 ' & ' t12 ' \\[10pt] ' ...
                            '-\frac{c a x_{A} s_{0}}{10} & -\frac{c a x_{A} s_{0}}{12} & ' t12 ' & ' t22 ' ' ...
                            '\end{array}\right]$'];
                end
            end
        end
        F.bFoot = 'Complete closed-form evaluation with $r = \frac{x_{A}\sin\Lambda}{s_{0}}$, $s = s_{0}\cos\Lambda$, $c_{\Lambda} = \cos\Lambda$, and $\mathbf{C}_{\mathrm{aero,damp}} = \rho V \mathbf{B} = p\,\mathbf{B}$.';

        % Card 5: Aerodynamic Stiffness Matrix C_aero
        F.cHeader = ['\textbf{Aerodynamic Stiffness Matrix} $\mathbf{C}_{\mathrm{aero}}$~~(' F.dofStr ', Swept Strip Theory Sec. 7.4, Complete Closed Form)'];
        switch sh
            case 1
                F.texC = [ ...
                    '$\mathbf{C}_{\mathrm{aero}} = \frac{1}{2} c a \cos\Lambda \left[\begin{array}{cc} ' ...
                    '2 \sin\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) \\[12pt] ' ...
                    '-2 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right) & -x_{A} s_{0} \cos^{2}\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right) ' ...
                    '\end{array}\right]$'];
            case 2
                F.texC = [ ...
                    '$\mathbf{C}_{\mathrm{aero}} = \frac{1}{2} c a \cos\Lambda \left[\begin{array}{ccc} ' ...
                    '2 \sin\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & 3 \sin\Lambda \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) \\[11pt] ' ...
                    '2 \sin\Lambda \!\left(\frac{1}{5} - \frac{3r}{4} + r^{2} - \frac{r^{3}}{2}\right) & 3 \sin\Lambda \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{5} - \frac{3r}{4} + r^{2} - \frac{r^{3}}{2}\right) \\[11pt] ' ...
                    '-2 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right) & -3 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) & -x_{A} s_{0} \cos^{2}\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right) ' ...
                    '\end{array}\right]$'];
            case 3
                F.texC = [ ...
                    '$\mathbf{C}_{\mathrm{aero}} = \frac{1}{2} c a c_{\Lambda} \left[\begin{array}{cccc} ' ...
                    '2 s_{\Lambda} \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & 3 s_{\Lambda} \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & s_{0} c_{\Lambda} \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & s_{0} c_{\Lambda} \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) \\[10pt] ' ...
                    '2 s_{\Lambda} \!\left(\frac{1}{5} - \frac{3r}{4} + r^{2} - \frac{r^{3}}{2}\right) & 3 s_{\Lambda} \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) & s_{0} c_{\Lambda} \!\left(\frac{1}{5} - \frac{3r}{4} + r^{2} - \frac{r^{3}}{2}\right) & s_{0} c_{\Lambda} \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) \\[10pt] ' ...
                    '-2 x_{A} c_{\Lambda} s_{\Lambda} \!\left(\frac{1}{3} - \frac{r}{2}\right) & -3 x_{A} c_{\Lambda} s_{\Lambda} \!\left(\frac{1}{4} - \frac{r}{3}\right) & -x_{A} s_{0} c_{\Lambda}^{2} \!\left(\frac{1}{3} - \frac{r}{2}\right) & -x_{A} s_{0} c_{\Lambda}^{2} \!\left(\frac{1}{4} - \frac{r}{3}\right) \\[10pt] ' ...
                    '-2 x_{A} c_{\Lambda} s_{\Lambda} \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & -3 x_{A} c_{\Lambda} s_{\Lambda} \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & -x_{A} s_{0} c_{\Lambda}^{2} \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & -x_{A} s_{0} c_{\Lambda}^{2} \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) ' ...
                    '\end{array}\right]$'];
        end
        F.cFoot1 = 'Notation:~~$r = \frac{x_{A}\sin\Lambda}{s_{0}}, \;\; x_{A} = x_{f} - \frac{c}{4} = e c, \;\; c_{\Lambda} = \cos\Lambda, \;\; s_{\Lambda} = \sin\Lambda, \;\; s_{0}\cos\Lambda = s$.';
        F.cFoot2 = 'Relation to dynamic-pressure form ($q = \frac{1}{2}\rho V^{2}$):~~$\mathbf{K}_{\mathrm{aero}} = \rho V^{2}\mathbf{C}_{\mathrm{aero}} = 2 q\,\mathbf{C}_{\mathrm{aero}}$ (reduces to Eq. 7.44 for 2-DoF).';
    end

    function L = buildReportLatexLines(app)
        % Build clean, Overleaf-ready LaTeX source code matching all active model assumptions
        ad = app.AeroDampDropDown.Value;
        li = app.LiftDropDown.Value;
        st = app.StructDropDown.Value;
        sp = app.SpanDropDown.Value;
        sb = app.SweepBDropDown.Value;
        sh = app.ShapeDropDown.Value;

        if app.activeStep > 0
            stepLabel = sprintf('Step %d Preset', app.activeStep);
        else
            stepLabel = 'Custom Model';
        end
        dofTag = {'2-DoF', '3-DoF', '4-DoF'};

        L = { ...
            sprintf('%% Swept-Wing Aeroelasticity Model (%s, %s, Reg %s)', stepLabel, dofTag{sh}, app.reg_str); ...
            '% Requires: \usepackage{amsmath}'; ...
            ''; ...
            '% === 1. GOVERNING EQUATION OF MOTION & STATE-SPACE FORM ==='; ...
            '\begin{equation}'};

        if ad == 1 && st == 1
            L{end+1, 1} = '\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{B} = \mathbf{0},\; \mathbf{D} = \mathbf{0})';
        elseif ad == 1 && st == 2
            L{end+1, 1} = '\mathbf{A}\ddot{\mathbf{q}} + \mathbf{D}\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{B} = \mathbf{0})';
        elseif ad > 1 && st == 1
            L{end+1, 1} = '\mathbf{A}\ddot{\mathbf{q}} + \rho V \mathbf{B}\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0} \qquad (\mathbf{D} = \mathbf{0})';
        else
            L{end+1, 1} = '\mathbf{A}\ddot{\mathbf{q}} + \left(\rho V \mathbf{B} + \mathbf{D}\right)\dot{\mathbf{q}} + \left(\rho V^{2}\mathbf{C}_{\mathrm{aero}} + \mathbf{E}\right)\mathbf{q} = \mathbf{0}';
        end
        L{end+1, 1} = '\end{equation}';
        L{end+1, 1} = '\begin{equation}';
        L{end+1, 1} = '\dot{\mathbf{x}} = \mathbf{M}_{\mathrm{ss}}\mathbf{x}, \qquad \mathbf{M}_{\mathrm{ss}} = \begin{bmatrix} \mathbf{0} & \mathbf{I} \\ -\mathbf{A}^{-1}\mathbf{K}_{\mathrm{eff}} & -\mathbf{A}^{-1}\mathbf{C}_{\mathrm{eff}} \end{bmatrix}';
        L{end+1, 1} = '\end{equation}';
        L{end+1, 1} = '';

        % 2. Mode shapes & geometry
        L{end+1, 1} = '% === 2. ASSUMED MODE SHAPES & GEOMETRY (u = y_0 / s_0 in [0, 1]) ===';
        L{end+1, 1} = '\begin{equation}';
        switch sh
            case 1
                L{end+1, 1} = 'w(u,t) = u^{2} q_{b1}(t), \qquad \theta(u,t) = u\, q_{t1}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{t1} \end{bmatrix}^{T}';
            case 2
                L{end+1, 1} = 'w(u,t) = u^{2} q_{b1}(t) + u^{3} q_{b2}(t), \qquad \theta(u,t) = u\, q_{t1}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{b2} & q_{t1} \end{bmatrix}^{T}';
            case 3
                L{end+1, 1} = 'w(u,t) = u^{2} q_{b1}(t) + u^{3} q_{b2}(t), \qquad \theta(u,t) = u\, q_{t1}(t) + u^{2} q_{t2}(t), \qquad \mathbf{q} = \begin{bmatrix} q_{b1} & q_{b2} & q_{t1} & q_{t2} \end{bmatrix}^{T}';
        end
        L{end+1, 1} = '\end{equation}';

        L{end+1, 1} = '\begin{equation}';
        if sp == 1
            spanTex = 's = s_{\mathrm{ref}}, \quad s_{0} = \frac{s}{\cos\Lambda}';
        else
            spanTex = 's_{0} = s_{\mathrm{ref}}, \quad s = s_{0}\cos\Lambda';
        end
        if li == 1
            liftTex = 'a = 2\pi';
        else
            liftTex = 'a = \frac{2\pi}{1 + 2/\mathrm{AR}}, \quad \mathrm{AR} = \frac{2s}{c}';
        end
        L{end+1, 1} = [spanTex, ', \qquad ', liftTex, ', \qquad r = \frac{x_{A}\sin\Lambda}{s_{0}}, \quad x_{A} = x_{f} - \frac{c}{4}'];
        L{end+1, 1} = '\end{equation}';
        L{end+1, 1} = '';

        % 3. Structural Inertia Matrix A
        L{end+1, 1} = '% === 3. STRUCTURAL INERTIA MATRIX A (FIXED PLANFORM MASS ON s) ===';
        L{end+1, 1} = '\begin{equation}';
        L{end+1, 1} = '\mathbf{A} = m \begin{bmatrix}';
        switch sh
            case 1
                L{end+1, 1} = '  \frac{s c}{5} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\';
                L{end+1, 1} = '  \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)';
            case 2
                L{end+1, 1} = '  \frac{s c}{5} & \frac{s c}{6} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\';
                L{end+1, 1} = '  \frac{s c}{6} & \frac{s c}{7} & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\';
                L{end+1, 1} = '  \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)';
            case 3
                L{end+1, 1} = '  \frac{s c}{5} & \frac{s c}{6} & \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\';
                L{end+1, 1} = '  \frac{s c}{6} & \frac{s c}{7} & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{6}\!\left(\frac{c^{2}}{2} - c x_{f}\right) \\';
                L{end+1, 1} = '  \frac{s}{4}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{3}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) & \frac{s}{4}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) \\';
                L{end+1, 1} = '  \frac{s}{5}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{6}\!\left(\frac{c^{2}}{2} - c x_{f}\right) & \frac{s}{4}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right) & \frac{s}{5}\!\left(\frac{c^{3}}{3} - c^{2} x_{f} + x_{f}^{2} c\right)';
        end
        L{end+1, 1} = '\end{bmatrix}';
        L{end+1, 1} = '\end{equation}';
        L{end+1, 1} = '';

        % 4. Structural Stiffness Matrix E & Damping D
        L{end+1, 1} = '% === 4. STRUCTURAL STIFFNESS MATRIX E & DAMPING MATRIX D ===';
        L{end+1, 1} = '\begin{equation}';
        L{end+1, 1} = '\mathbf{E} = \begin{bmatrix}';
        switch sh
            case 1
                L{end+1, 1} = '  \frac{4 E I}{s_{0}^{3}} & 0 \\';
                L{end+1, 1} = '  0 & \frac{G J}{s_{0}}';
            case 2
                L{end+1, 1} = '  \frac{4 E I}{s_{0}^{3}} & \frac{6 E I}{s_{0}^{3}} & 0 \\';
                L{end+1, 1} = '  \frac{6 E I}{s_{0}^{3}} & \frac{12 E I}{s_{0}^{3}} & 0 \\';
                L{end+1, 1} = '  0 & 0 & \frac{G J}{s_{0}}';
            case 3
                L{end+1, 1} = '  \frac{4 E I}{s_{0}^{3}} & \frac{6 E I}{s_{0}^{3}} & 0 & 0 \\';
                L{end+1, 1} = '  \frac{6 E I}{s_{0}^{3}} & \frac{12 E I}{s_{0}^{3}} & 0 & 0 \\';
                L{end+1, 1} = '  0 & 0 & \frac{G J}{s_{0}} & \frac{G J}{s_{0}} \\';
                L{end+1, 1} = '  0 & 0 & \frac{G J}{s_{0}} & \frac{4 G J}{3 s_{0}}';
        end
        L{end+1, 1} = '\end{bmatrix}';
        L{end+1, 1} = '\end{equation}';

        L{end+1, 1} = '\begin{equation}';
        if st == 1
            L{end+1, 1} = '\mathbf{D} = \mathbf{0} \qquad (\zeta_{1} = \zeta_{2} = 0\%)';
        else
            L{end+1, 1} = '\mathbf{D} = \alpha\mathbf{A} + \beta\mathbf{E}, \qquad \alpha = \frac{2\omega_{1}\omega_{2}(\zeta_{1}\omega_{2}-\zeta_{2}\omega_{1})}{\omega_{2}^{2}-\omega_{1}^{2}}, \qquad \beta = \frac{2(\zeta_{2}\omega_{2}-\zeta_{1}\omega_{1})}{\omega_{2}^{2}-\omega_{1}^{2}} \qquad (\zeta_{1}=\zeta_{2}=1\%)';
        end
        L{end+1, 1} = '\end{equation}';
        L{end+1, 1} = '';

        % 5. Aerodynamic Damping Matrix B
        L{end+1, 1} = '% === 5. AERODYNAMIC DAMPING MATRIX B (COMPLETE CLOSED FORM) ===';
        L{end+1, 1} = '\begin{equation}';
        if ad == 1
            L{end+1, 1} = '\mathbf{B} = \mathbf{0}';
        else
            L{end+1, 1} = '\mathbf{B} = \begin{bmatrix}';
            if sb == 1
                if ad == 2
                    t11 = '0'; t12 = '0'; t22 = '0';
                else
                    t11 = '-\frac{c^{3} s_{0} \cos^{3}\Lambda\, M_{\dot{\theta}}}{24}';
                    t12 = '-\frac{c^{3} s_{0} \cos^{3}\Lambda\, M_{\dot{\theta}}}{32}';
                    t22 = '-\frac{c^{3} s_{0} \cos^{3}\Lambda\, M_{\dot{\theta}}}{40}';
                end
                switch sh
                    case 1
                        L{end+1, 1} = '  \frac{1}{2} c a s \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & 0 \\';
                        L{end+1, 1} = ['  -\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) & ', t11];
                    case 2
                        L{end+1, 1} = '  \frac{1}{2} c a s \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & \frac{1}{2} c a s \!\left(\frac{1}{6} - \frac{2r}{5} + \frac{r^{2}}{4}\right) & 0 \\';
                        L{end+1, 1} = '  \frac{1}{2} c a s \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) & \frac{1}{2} c a s \!\left(\frac{1}{7} - \frac{r}{2} + \frac{3r^{2}}{5} - \frac{r^{3}}{4}\right) & 0 \\';
                        L{end+1, 1} = ['  -\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) & -\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{5} - \frac{r}{4}\right) & ', t11];
                    case 3
                        L{end+1, 1} = '  \frac{1}{2} c a s \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & \frac{1}{2} c a s \!\left(\frac{1}{6} - \frac{2r}{5} + \frac{r^{2}}{4}\right) & 0 & 0 \\';
                        L{end+1, 1} = '  \frac{1}{2} c a s \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) & \frac{1}{2} c a s \!\left(\frac{1}{7} - \frac{r}{2} + \frac{3r^{2}}{5} - \frac{r^{3}}{4}\right) & 0 & 0 \\';
                        L{end+1, 1} = ['  -\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) & -\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{5} - \frac{r}{4}\right) & ', t11, ' & ', t12, ' \\'];
                        L{end+1, 1} = ['  -\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & -\frac{1}{2} c a s x_{A} \cos\Lambda \!\left(\frac{1}{6} - \frac{2r}{5} + \frac{r^{2}}{4}\right) & ', t12, ' & ', t22];
                end
            else
                if ad == 2
                    t11 = '0'; t12 = '0'; t22 = '0';
                else
                    t11 = '-\frac{c^{3} s_{0} M_{\dot{\theta}}}{24}';
                    t12 = '-\frac{c^{3} s_{0} M_{\dot{\theta}}}{32}';
                    t22 = '-\frac{c^{3} s_{0} M_{\dot{\theta}}}{40}';
                end
                switch sh
                    case 1
                        L{end+1, 1} = '  \frac{c a s_{0}}{10} & 0 \\';
                        L{end+1, 1} = ['  -\frac{c a x_{A} s_{0}}{8} & ', t11];
                    case 2
                        L{end+1, 1} = '  \frac{c a s_{0}}{10} & \frac{c a s_{0}}{12} & 0 \\';
                        L{end+1, 1} = '  \frac{c a s_{0}}{12} & \frac{c a s_{0}}{14} & 0 \\';
                        L{end+1, 1} = ['  -\frac{c a x_{A} s_{0}}{8} & -\frac{c a x_{A} s_{0}}{10} & ', t11];
                    case 3
                        L{end+1, 1} = '  \frac{c a s_{0}}{10} & \frac{c a s_{0}}{12} & 0 & 0 \\';
                        L{end+1, 1} = '  \frac{c a s_{0}}{12} & \frac{c a s_{0}}{14} & 0 & 0 \\';
                        L{end+1, 1} = ['  -\frac{c a x_{A} s_{0}}{8} & -\frac{c a x_{A} s_{0}}{10} & ', t11, ' & ', t12, ' \\'];
                        L{end+1, 1} = ['  -\frac{c a x_{A} s_{0}}{10} & -\frac{c a x_{A} s_{0}}{12} & ', t12, ' & ', t22];
                end
            end
            L{end+1, 1} = '\end{bmatrix}';
        end
        L{end+1, 1} = '\end{equation}';
        L{end+1, 1} = '';

        % 6. Aerodynamic Stiffness Matrix C_aero
        L{end+1, 1} = '% === 6. AERODYNAMIC STIFFNESS MATRIX C_aero (COMPLETE CLOSED FORM) ===';
        L{end+1, 1} = '\begin{equation}';
        L{end+1, 1} = '\mathbf{C}_{\mathrm{aero}} = \frac{1}{2} c a \cos\Lambda \begin{bmatrix}';
        switch sh
            case 1
                L{end+1, 1} = '  2 \sin\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) \\';
                L{end+1, 1} = '  -2 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right) & -x_{A} s_{0} \cos^{2}\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right)';
            case 2
                L{end+1, 1} = '  2 \sin\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & 3 \sin\Lambda \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) \\';
                L{end+1, 1} = '  2 \sin\Lambda \!\left(\frac{1}{5} - \frac{3r}{4} + r^{2} - \frac{r^{3}}{2}\right) & 3 \sin\Lambda \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{5} - \frac{3r}{4} + r^{2} - \frac{r^{3}}{2}\right) \\';
                L{end+1, 1} = '  -2 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right) & -3 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) & -x_{A} s_{0} \cos^{2}\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right)';
            case 3
                L{end+1, 1} = '  2 \sin\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & 3 \sin\Lambda \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) \\';
                L{end+1, 1} = '  2 \sin\Lambda \!\left(\frac{1}{5} - \frac{3r}{4} + r^{2} - \frac{r^{3}}{2}\right) & 3 \sin\Lambda \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{5} - \frac{3r}{4} + r^{2} - \frac{r^{3}}{2}\right) & s_{0} \cos\Lambda \!\left(\frac{1}{6} - \frac{3r}{5} + \frac{3r^{2}}{4} - \frac{r^{3}}{3}\right) \\';
                L{end+1, 1} = '  -2 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right) & -3 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) & -x_{A} s_{0} \cos^{2}\Lambda \!\left(\frac{1}{3} - \frac{r}{2}\right) & -x_{A} s_{0} \cos^{2}\Lambda \!\left(\frac{1}{4} - \frac{r}{3}\right) \\';
                L{end+1, 1} = '  -2 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & -3 x_{A} \cos\Lambda \sin\Lambda \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right) & -x_{A} s_{0} \cos^{2}\Lambda \!\left(\frac{1}{4} - \frac{2r}{3} + \frac{r^{2}}{2}\right) & -x_{A} s_{0} \cos^{2}\Lambda \!\left(\frac{1}{5} - \frac{r}{2} + \frac{r^{2}}{3}\right)';
        end
        L{end+1, 1} = '\end{bmatrix}';
        L{end+1, 1} = '\end{equation}';
    end

    function updateEquationsTab(app)
        % Render high-legibility scrollable LaTeX cards for governing equations and
        % complete closed-form matrices (A, E & D, B, C_aero) + update LaTeX source box
        F = app.getActiveFormulaStrings();

        % Global font multiplier from Tab 5 Font Size dropdown (Default: Large = 1.0)
        fScale = 1.0;
        if ~isempty(app.EqFontDropDown) && isvalid(app.EqFontDropDown)
            fScale = app.EqFontDropDown.Value;
        end

        colHead = [0.06, 0.22, 0.50]; % Dark academic blue for headings
        colSub  = [0.22, 0.34, 0.52]; % Muted blue for subtitles & footers
        colText = [0.06, 0.06, 0.06]; % Crisp near-black for equations & matrices
        colLine = [0.85, 0.88, 0.93]; % Subtle divider rule

        % Adapt card heights and scrollable width to DoF & font scale so large matrices never clip
        switch F.sh
            case 1
                baseH = [820, 380, 440, 390, 430];
                baseW = 1120;
            case 2
                baseH = [820, 460, 500, 490, 530];
                baseW = 1360;
            case 3
                baseH = [820, 550, 570, 590, 640];
                baseW = 1620;
        end
        scaledH = round(baseH * (0.85 + 0.15 * fScale));
        scaledW = round(baseW * max(1.0, fScale));
        app.EqScrollGrid.RowHeight   = num2cell(scaledH);
        app.EqScrollGrid.ColumnWidth = {scaledW};

        %% CARD 1: GOVERNING FORMULATION & ACTIVE MODEL DEFINITIONS
        axF = app.AxEqFormulas;
        app.prepFormulaCanvas(axF);

        text(axF, 0.025, 0.974, ...
            ['\textbf{Governing Aeroelastic Formulation}~~(' F.stepLabel ', ' F.dofStr ')'], ...
            'Interpreter', 'latex', 'FontSize', 20.0 * fScale, 'Color', colHead, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
        plot(axF, [0.025, 0.975], [0.920, 0.920], 'Color', colLine, 'LineWidth', 1.1);

        text(axF, 0.025, 0.902, '\textbf{1. Coupled Equations of Motion \& First-Order State-Space Form}', ...
            'Interpreter', 'latex', 'FontSize', 16.5 * fScale, 'Color', colHead, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.856, F.eomTex, ...
            'Interpreter', 'latex', 'FontSize', 16.5 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.804, F.ceffTex, ...
            'Interpreter', 'latex', 'FontSize', 15.2 * fScale, 'Color', colSub, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.748, F.ssTex, ...
            'Interpreter', 'latex', 'FontSize', 16.0 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        plot(axF, [0.025, 0.975], [0.618, 0.618], 'Color', colLine, 'LineWidth', 0.9);

        text(axF, 0.025, 0.598, '\textbf{2. Assumed Mode Shapes}~~($u = y_{0}/s_{0} \in [0,1]$, clamped root)', ...
            'Interpreter', 'latex', 'FontSize', 16.5 * fScale, 'Color', colHead, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.550, F.qTex, ...
            'Interpreter', 'latex', 'FontSize', 16.0 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.500, F.wtTex, ...
            'Interpreter', 'latex', 'FontSize', 16.0 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        plot(axF, [0.025, 0.975], [0.450, 0.450], 'Color', colLine, 'LineWidth', 0.9);

        text(axF, 0.025, 0.432, '\textbf{3. Swept-Wing Geometry, Mass \& Aerodynamics}', ...
            'Interpreter', 'latex', 'FontSize', 16.5 * fScale, 'Color', colHead, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.386, F.spanTex, ...
            'Interpreter', 'latex', 'FontSize', 15.5 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.330, F.liftTex, ...
            'Interpreter', 'latex', 'FontSize', 15.5 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.274, F.massTex, ...
            'Interpreter', 'latex', 'FontSize', 15.5 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.222, F.kinTex, ...
            'Interpreter', 'latex', 'FontSize', 15.0 * fScale, 'Color', colSub, 'VerticalAlignment', 'top');
        plot(axF, [0.025, 0.975], [0.174, 0.174], 'Color', colLine, 'LineWidth', 0.9);

        text(axF, 0.025, 0.156, '\textbf{4. Static Divergence \& Dynamic Flutter Criteria}', ...
            'Interpreter', 'latex', 'FontSize', 16.5 * fScale, 'Color', colHead, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.110, F.divTex, ...
            'Interpreter', 'latex', 'FontSize', 15.5 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        text(axF, 0.042, 0.056, F.fluTex, ...
            'Interpreter', 'latex', 'FontSize', 15.5 * fScale, 'Color', colText, 'VerticalAlignment', 'top');
        hold(axF, 'off');

        %% CARD 2: STRUCTURAL INERTIA MATRIX A
        axA = app.AxEqMatrixA;
        app.prepFormulaCanvas(axA);

        fAList = [20.0, 18.0, 15.0];
        text(axA, 0.025, 0.950, F.aHeader, ...
            'Interpreter', 'latex', 'FontSize', 17.5 * fScale, 'Color', colHead, 'VerticalAlignment', 'top');
        plot(axA, [0.025, 0.975], [0.840, 0.840], 'Color', colLine, 'LineWidth', 1.0);
        text(axA, 0.035, 0.495, F.texA, ...
            'Interpreter', 'latex', 'FontSize', fAList(F.sh) * fScale, 'Color', colText, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        plot(axA, [0.025, 0.975], [0.145, 0.145], 'Color', colLine, 'LineWidth', 0.8);
        text(axA, 0.025, 0.072, F.aFoot, ...
            'Interpreter', 'latex', 'FontSize', 13.5 * fScale, 'Color', colSub, 'VerticalAlignment', 'middle');
        hold(axA, 'off');

        %% CARD 3: STRUCTURAL STIFFNESS E & STRUCTURAL DAMPING D
        axED = app.AxEqMatrixED;
        app.prepFormulaCanvas(axED);

        fEList = [20.0, 18.5, 17.0];
        text(axED, 0.025, 0.952, F.edHeader, ...
            'Interpreter', 'latex', 'FontSize', 17.5 * fScale, 'Color', colHead, 'VerticalAlignment', 'top');
        plot(axED, [0.025, 0.975], [0.858, 0.858], 'Color', colLine, 'LineWidth', 1.0);
        text(axED, 0.04, 0.580, F.texE, ...
            'Interpreter', 'latex', 'FontSize', fEList(F.sh) * fScale, 'Color', colText, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        plot(axED, [0.025, 0.975], [0.290, 0.290], 'Color', colLine, 'LineWidth', 0.9);

        if F.st == 1
            text(axED, 0.04, 0.145, F.texD1, ...
                'Interpreter', 'latex', 'FontSize', 16.0 * fScale, 'Color', colText, ...
                'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        else
            text(axED, 0.04, 0.220, F.texD1, ...
                'Interpreter', 'latex', 'FontSize', 15.5 * fScale, 'Color', colText, ...
                'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
            text(axED, 0.04, 0.095, F.texD2, ...
                'Interpreter', 'latex', 'FontSize', 16.0 * fScale, 'Color', colSub, ...
                'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        end
        hold(axED, 'off');

        %% CARD 4: AERODYNAMIC DAMPING MATRIX B
        axB = app.AxEqMatrixB;
        app.prepFormulaCanvas(axB);

        if F.ad == 1
            fB = 18.0;
        elseif F.sb == 1
            fBList = [18.5, 16.0, 14.0];
            fB     = fBList(F.sh);
        else
            fBList = [20.0, 18.5, 16.5];
            fB     = fBList(F.sh);
        end
        text(axB, 0.025, 0.950, F.bHeader, ...
            'Interpreter', 'latex', 'FontSize', 17.5 * fScale, 'Color', colHead, 'VerticalAlignment', 'top');
        plot(axB, [0.025, 0.975], [0.845, 0.845], 'Color', colLine, 'LineWidth', 1.0);
        text(axB, 0.03, 0.495, F.texB, ...
            'Interpreter', 'latex', 'FontSize', fB * fScale, 'Color', colText, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        plot(axB, [0.025, 0.975], [0.145, 0.145], 'Color', colLine, 'LineWidth', 0.8);
        text(axB, 0.025, 0.072, F.bFoot, ...
            'Interpreter', 'latex', 'FontSize', 13.5 * fScale, 'Color', colSub, 'VerticalAlignment', 'middle');
        hold(axB, 'off');

        %% CARD 5: AERODYNAMIC STIFFNESS MATRIX C_aero
        axC = app.AxEqMatrixC;
        app.prepFormulaCanvas(axC);

        fCList = [18.0, 15.2, 13.2];
        text(axC, 0.025, 0.952, F.cHeader, ...
            'Interpreter', 'latex', 'FontSize', 17.5 * fScale, 'Color', colHead, 'VerticalAlignment', 'top');
        plot(axC, [0.025, 0.975], [0.858, 0.858], 'Color', colLine, 'LineWidth', 1.0);
        text(axC, 0.025, 0.515, F.texC, ...
            'Interpreter', 'latex', 'FontSize', fCList(F.sh) * fScale, 'Color', colText, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        plot(axC, [0.025, 0.975], [0.175, 0.175], 'Color', colLine, 'LineWidth', 0.8);
        text(axC, 0.025, 0.116, F.cFoot1, ...
            'Interpreter', 'latex', 'FontSize', 13.2 * fScale, 'Color', colSub, 'VerticalAlignment', 'middle');
        text(axC, 0.025, 0.052, F.cFoot2, ...
            'Interpreter', 'latex', 'FontSize', 13.2 * fScale, 'Color', colSub, 'VerticalAlignment', 'middle');
        hold(axC, 'off');

        %% LIVE LATEX SOURCE CODE BOX BELOW THE CARDS
        latexLines        = app.buildReportLatexLines();
        app.lastLatexCode = strjoin(latexLines, newline);
        if ~isempty(app.EqLatexTextArea) && isvalid(app.EqLatexTextArea)
            app.EqLatexTextArea.Value = latexLines;
        end
    end

    function [fig, ax] = createA4PrintPage(~)
        % Create an exact ISO A4 Portrait (21.0 x 29.7 cm) off-screen figure & full-page axes
        fig = figure( ...
            'Visible', 'off', ...
            'Color', [1, 1, 1], ...
            'Units', 'centimeters', ...
            'Position', [1.0, 1.0, 21.0, 29.7], ...
            'PaperUnits', 'centimeters', ...
            'PaperSize', [21.0, 29.7], ...
            'PaperPositionMode', 'manual', ...
            'PaperPosition', [0.0, 0.0, 21.0, 29.7], ...
            'InvertHardcopy', 'off');
        ax = axes(fig, ...
            'Units', 'normalized', ...
            'Position', [0, 0, 1, 1], ...
            'XLim', [0, 1], ...
            'YLim', [0, 1], ...
            'XTick', [], ...
            'YTick', [], ...
            'Color', [1, 1, 1], ...
            'Visible', 'off');
        hold(ax, 'on');
        % Anchor exact A4 bounding box so exportgraphics preserves full 210x297 mm page margins
        patch(ax, [0, 1, 1, 0], [0, 0, 1, 1], [1, 1, 1], 'EdgeColor', 'none');
    end

    function autoFitPdfText(~, hList, maxRightList, maxHeightList)
        % Measure rendered LaTeX Extent and shrink font only if needed to prevent box overflow
        drawnow;
        anyChanged = false;
        for k = 1:numel(hList)
            h = hList(k);
            if isempty(h) || ~isvalid(h)
                continue;
            end
            try
                ext = h.Extent;
                if numel(ext) ~= 4 || ext(3) <= 0 || ext(4) <= 0
                    continue;
                end
                scale = 1.0;
                availW = maxRightList(k) - ext(1);
                if availW > 0 && ext(3) > availW
                    scale = min(scale, 0.97 * availW / ext(3));
                end
                if maxHeightList(k) > 0 && ext(4) > maxHeightList(k)
                    scale = min(scale, 0.96 * maxHeightList(k) / ext(4));
                end
                if scale < 0.995
                    h.FontSize = max(6.2, h.FontSize * scale);
                    anyChanged = true;
                end
            catch
            end
        end
        if anyChanged
            drawnow;
        end
    end

    function exportFormulasA4Pdf(app, pdfFile)
        % Export all 5 boxed sections into ONE clean 2-page ISO A4 vector PDF
        %   Page 1: Box 1 (Formulation) + Box 2 (Matrix A) + Box 3 (Matrices E & D)
        %   Page 2: Box 4 (Matrix B)    + Box 5 (Matrix C_aero)
        % Zero boxed sections are ever split across page breaks.
        F = app.getActiveFormulaStrings();

        colHead = [0.06, 0.22, 0.50];
        colSub  = [0.22, 0.34, 0.52];
        colText = [0.06, 0.06, 0.06];
        colLine = [0.85, 0.88, 0.93];
        colBox  = [0.76, 0.81, 0.89];

        if F.st == 1
            zTag = '0\%';
        else
            zTag = '1\%';
        end
        subLine = [F.stepLabel '~~$|$~~' F.dofStr '~~$|$~~Reg~' app.reg_str ...
            '~~$|$~~$\zeta = ' zTag '$~~$|$~~Fixed-planform mass $\mathbf{A}(s)$'];

        % Ensure fresh target file before writing Page 1 + Page 2
        if isfile(pdfFile)
            delete(pdfFile);
        end

        %% ============================================================
        %  PAGE 1 (A4 PORTRAIT): FORMULATION + MATRIX A + MATRICES E & D
        %% ============================================================
        [fig1, ax1] = app.createA4PrintPage();
        c1 = onCleanup(@() delete(fig1)); %#ok<NASGU>

        % Page 1 Header Banner
        text(ax1, 0.04, 0.974, ...
            '\textbf{Swept-Wing Aeroelasticity Model -- Formulas \& Closed-Form Matrices}', ...
            'Interpreter', 'latex', 'FontSize', 12.2, 'Color', colHead, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
        text(ax1, 0.96, 0.974, 'Page 1 / 2', ...
            'Interpreter', 'latex', 'FontSize', 9.2, 'Color', colSub, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
        text(ax1, 0.04, 0.951, subLine, ...
            'Interpreter', 'latex', 'FontSize', 8.8, 'Color', colSub, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
        plot(ax1, [0.04, 0.96], [0.935, 0.935], 'Color', colHead, 'LineWidth', 0.9);

        hFit1 = gobjects(0); maxR1 = []; maxH1 = [];

        % --- BOX 1: GOVERNING FORMULATION (y = 0.515 .. 0.924) ---
        rectangle(ax1, 'Position', [0.04, 0.515, 0.92, 0.409], ...
            'EdgeColor', colBox, 'LineWidth', 0.9, 'FaceColor', [1, 1, 1]);
        text(ax1, 0.055, 0.916, ...
            ['\textbf{1. Governing Aeroelastic Formulation}~~(' F.stepLabel ', ' F.dofStr ')'], ...
            'Interpreter', 'latex', 'FontSize', 10.6, 'Color', colHead, 'VerticalAlignment', 'top');
        plot(ax1, [0.055, 0.945], [0.893, 0.893], 'Color', colLine, 'LineWidth', 0.8);

        text(ax1, 0.055, 0.885, '\textbf{Coupled Equations of Motion \& First-Order State-Space Form}', ...
            'Interpreter', 'latex', 'FontSize', 9.2, 'Color', colHead, 'VerticalAlignment', 'top');
        hFit1(end+1) = text(ax1, 0.068, 0.864, F.eomTex, ...
            'Interpreter', 'latex', 'FontSize', 9.3, 'Color', colText, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.022;

        hFit1(end+1) = text(ax1, 0.068, 0.840, F.ceffTex, ...
            'Interpreter', 'latex', 'FontSize', 8.7, 'Color', colSub, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.020;

        hFit1(end+1) = text(ax1, 0.068, 0.816, F.ssTex, ...
            'Interpreter', 'latex', 'FontSize', 9.0, 'Color', colText, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.052;
        plot(ax1, [0.055, 0.945], [0.752, 0.752], 'Color', colLine, 'LineWidth', 0.6);

        text(ax1, 0.055, 0.744, '\textbf{Assumed Mode Shapes}~~($u = y_{0}/s_{0} \in [0,1]$, clamped root)', ...
            'Interpreter', 'latex', 'FontSize', 9.2, 'Color', colHead, 'VerticalAlignment', 'top');
        hFit1(end+1) = text(ax1, 0.068, 0.722, F.qTex, ...
            'Interpreter', 'latex', 'FontSize', 9.0, 'Color', colText, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.020;

        hFit1(end+1) = text(ax1, 0.068, 0.699, F.wtTex, ...
            'Interpreter', 'latex', 'FontSize', 9.0, 'Color', colText, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.020;
        plot(ax1, [0.055, 0.945], [0.675, 0.675], 'Color', colLine, 'LineWidth', 0.6);

        text(ax1, 0.055, 0.667, '\textbf{Swept-Wing Geometry, Mass \& Aerodynamics}', ...
            'Interpreter', 'latex', 'FontSize', 9.2, 'Color', colHead, 'VerticalAlignment', 'top');
        hFit1(end+1) = text(ax1, 0.068, 0.646, F.spanTex, ...
            'Interpreter', 'latex', 'FontSize', 8.8, 'Color', colText, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.024;

        hFit1(end+1) = text(ax1, 0.068, 0.620, F.liftTex, ...
            'Interpreter', 'latex', 'FontSize', 8.8, 'Color', colText, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.024;

        hFit1(end+1) = text(ax1, 0.068, 0.594, F.massTex, ...
            'Interpreter', 'latex', 'FontSize', 8.8, 'Color', colText, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.022;

        hFit1(end+1) = text(ax1, 0.068, 0.570, F.kinTex, ...
            'Interpreter', 'latex', 'FontSize', 8.5, 'Color', colSub, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.020;
        plot(ax1, [0.055, 0.945], [0.548, 0.548], 'Color', colLine, 'LineWidth', 0.6);

        hFit1(end+1) = text(ax1, 0.055, 0.540, ...
            ['\textbf{Stability:}~~' F.divTex '~~~~$|$~~~~' F.fluTex], ...
            'Interpreter', 'latex', 'FontSize', 8.3, 'Color', colText, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.022;

        % --- BOX 2: STRUCTURAL INERTIA MATRIX A (y = 0.272 .. 0.501) ---
        rectangle(ax1, 'Position', [0.04, 0.272, 0.92, 0.229], ...
            'EdgeColor', colBox, 'LineWidth', 0.9, 'FaceColor', [1, 1, 1]);
        hFit1(end+1) = text(ax1, 0.055, 0.493, ['\textbf{2.} ' F.aHeader], ...
            'Interpreter', 'latex', 'FontSize', 10.2, 'Color', colHead, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.020;
        plot(ax1, [0.055, 0.945], [0.470, 0.470], 'Color', colLine, 'LineWidth', 0.8);

        fAInit = [10.5, 9.5, 8.2];
        hFit1(end+1) = text(ax1, 0.062, 0.384, F.texA, ...
            'Interpreter', 'latex', 'FontSize', fAInit(F.sh), 'Color', colText, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.148;

        plot(ax1, [0.055, 0.945], [0.299, 0.299], 'Color', colLine, 'LineWidth', 0.6);
        hFit1(end+1) = text(ax1, 0.055, 0.285, F.aFoot, ...
            'Interpreter', 'latex', 'FontSize', 8.0, 'Color', colSub, 'VerticalAlignment', 'middle');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.018;

        % --- BOX 3: STRUCTURAL STIFFNESS E & DAMPING D (y = 0.032 .. 0.258) ---
        rectangle(ax1, 'Position', [0.04, 0.032, 0.92, 0.226], ...
            'EdgeColor', colBox, 'LineWidth', 0.9, 'FaceColor', [1, 1, 1]);
        hFit1(end+1) = text(ax1, 0.055, 0.250, ['\textbf{3.} ' F.edHeader], ...
            'Interpreter', 'latex', 'FontSize', 10.2, 'Color', colHead, 'VerticalAlignment', 'top');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.020;
        plot(ax1, [0.055, 0.945], [0.227, 0.227], 'Color', colLine, 'LineWidth', 0.8);

        fEInit = [10.5, 9.6, 8.6];
        hFit1(end+1) = text(ax1, 0.062, 0.161, F.texE, ...
            'Interpreter', 'latex', 'FontSize', fEInit(F.sh), 'Color', colText, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        maxR1(end+1) = 0.945; maxH1(end+1) = 0.114;

        plot(ax1, [0.055, 0.945], [0.096, 0.096], 'Color', colLine, 'LineWidth', 0.6);
        if F.st == 1
            hFit1(end+1) = text(ax1, 0.062, 0.064, F.texD1, ...
                'Interpreter', 'latex', 'FontSize', 9.0, 'Color', colText, 'VerticalAlignment', 'middle');
            maxR1(end+1) = 0.945; maxH1(end+1) = 0.024;
        else
            hFit1(end+1) = text(ax1, 0.062, 0.080, F.texD1, ...
                'Interpreter', 'latex', 'FontSize', 8.8, 'Color', colText, 'VerticalAlignment', 'middle');
            maxR1(end+1) = 0.945; maxH1(end+1) = 0.020;
            hFit1(end+1) = text(ax1, 0.062, 0.051, F.texD2, ...
                'Interpreter', 'latex', 'FontSize', 9.0, 'Color', colSub, 'VerticalAlignment', 'middle');
            maxR1(end+1) = 0.945; maxH1(end+1) = 0.028;
        end

        app.autoFitPdfText(hFit1, maxR1, maxH1);

        %% ============================================================
        %  PAGE 2 (A4 PORTRAIT): AERODYNAMIC MATRICES B & C_aero
        %% ============================================================
        [fig2, ax2] = app.createA4PrintPage();
        c2 = onCleanup(@() delete(fig2)); %#ok<NASGU>

        % Page 2 Header Banner
        text(ax2, 0.04, 0.974, ...
            '\textbf{Swept-Wing Aeroelasticity Model -- Aerodynamic System Matrices}', ...
            'Interpreter', 'latex', 'FontSize', 12.2, 'Color', colHead, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
        text(ax2, 0.96, 0.974, 'Page 2 / 2', ...
            'Interpreter', 'latex', 'FontSize', 9.2, 'Color', colSub, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
        text(ax2, 0.04, 0.951, subLine, ...
            'Interpreter', 'latex', 'FontSize', 8.8, 'Color', colSub, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
        plot(ax2, [0.04, 0.96], [0.935, 0.935], 'Color', colHead, 'LineWidth', 0.9);

        hFit2 = gobjects(0); maxR2 = []; maxH2 = [];

        % --- BOX 4: AERODYNAMIC DAMPING MATRIX B (y = 0.495 .. 0.924) ---
        rectangle(ax2, 'Position', [0.04, 0.495, 0.92, 0.429], ...
            'EdgeColor', colBox, 'LineWidth', 0.9, 'FaceColor', [1, 1, 1]);
        hFit2(end+1) = text(ax2, 0.055, 0.916, ['\textbf{4.} ' F.bHeader], ...
            'Interpreter', 'latex', 'FontSize', 10.2, 'Color', colHead, 'VerticalAlignment', 'top');
        maxR2(end+1) = 0.945; maxH2(end+1) = 0.020;
        plot(ax2, [0.055, 0.945], [0.893, 0.893], 'Color', colLine, 'LineWidth', 0.8);

        if F.ad == 1
            fBInit = 10.5;
        elseif F.sb == 1
            fBList = [10.6, 9.2, 7.8];
            fBInit = fBList(F.sh);
        else
            fBList = [11.0, 10.2, 9.2];
            fBInit = fBList(F.sh);
        end
        hFit2(end+1) = text(ax2, 0.058, 0.714, F.texB, ...
            'Interpreter', 'latex', 'FontSize', fBInit, 'Color', colText, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        maxR2(end+1) = 0.945; maxH2(end+1) = 0.315;

        plot(ax2, [0.055, 0.945], [0.532, 0.532], 'Color', colLine, 'LineWidth', 0.6);
        hFit2(end+1) = text(ax2, 0.055, 0.513, F.bFoot, ...
            'Interpreter', 'latex', 'FontSize', 8.2, 'Color', colSub, 'VerticalAlignment', 'middle');
        maxR2(end+1) = 0.945; maxH2(end+1) = 0.022;

        % --- BOX 5: AERODYNAMIC STIFFNESS MATRIX C_aero (y = 0.032 .. 0.478) ---
        rectangle(ax2, 'Position', [0.04, 0.032, 0.92, 0.446], ...
            'EdgeColor', colBox, 'LineWidth', 0.9, 'FaceColor', [1, 1, 1]);
        hFit2(end+1) = text(ax2, 0.055, 0.470, ['\textbf{5.} ' F.cHeader], ...
            'Interpreter', 'latex', 'FontSize', 10.2, 'Color', colHead, 'VerticalAlignment', 'top');
        maxR2(end+1) = 0.945; maxH2(end+1) = 0.020;
        plot(ax2, [0.055, 0.945], [0.447, 0.447], 'Color', colLine, 'LineWidth', 0.8);

        fCList = [10.4, 8.8, 7.5];
        hFit2(end+1) = text(ax2, 0.056, 0.273, F.texC, ...
            'Interpreter', 'latex', 'FontSize', fCList(F.sh), 'Color', colText, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
        maxR2(end+1) = 0.945; maxH2(end+1) = 0.305;

        plot(ax2, [0.055, 0.945], [0.095, 0.095], 'Color', colLine, 'LineWidth', 0.6);
        hFit2(end+1) = text(ax2, 0.055, 0.075, F.cFoot1, ...
            'Interpreter', 'latex', 'FontSize', 8.2, 'Color', colSub, 'VerticalAlignment', 'middle');
        maxR2(end+1) = 0.945; maxH2(end+1) = 0.020;

        hFit2(end+1) = text(ax2, 0.055, 0.050, F.cFoot2, ...
            'Interpreter', 'latex', 'FontSize', 8.2, 'Color', colSub, 'VerticalAlignment', 'middle');
        maxR2(end+1) = 0.945; maxH2(end+1) = 0.020;

        app.autoFitPdfText(hFit2, maxR2, maxH2);

        %% WRITE COMBINED 2-PAGE A4 VECTOR PDF
        try
            exportgraphics(fig1, pdfFile, 'ContentType', 'vector', ...
                'BackgroundColor', 'white', 'Append', false);
            exportgraphics(fig2, pdfFile, 'ContentType', 'vector', ...
                'BackgroundColor', 'white', 'Append', true);
        catch
            % Fallback for pre-R2020a MATLAB without exportgraphics Append
            [pDir, pBase, ~] = fileparts(pdfFile);
            p1 = fullfile(pDir, [pBase '_Page1.pdf']);
            p2 = fullfile(pDir, [pBase '_Page2.pdf']);
            print(fig1, p1, '-dpdf', '-painters');
            print(fig2, p2, '-dpdf', '-painters');
        end
    end

    function updatePlots(app, varargin)
        % Render Critical Speeds, V-f, and V-g tabs from cached arrays
        if isempty(app.Vel)
            return;
        end

        showLeg   = app.LegendCheckBox.Value;
        useColors = app.ColorModesButton.Value;
        ndof      = app.ndof;
        n_states  = app.n_states;

        %% TAB 1: CRITICAL SPEEDS VS SWEEP ANGLE
        axC = app.AxCrit;
        cla(axC, 'reset');
        hold(axC, 'on');
        hDiv = plot(axC, app.Lam_deg, app.Vdiv, '-bo', 'LineWidth', 1.6, 'MarkerSize', 6);
        hFlu = plot(axC, app.Lam_deg, app.Vflu, '-rs', 'LineWidth', 1.6, 'MarkerSize', 6);
        title(axC, 'Divergence and Flutter Speed vs Sweep Angle');
        xlabel(axC, 'Sweep angle \Lambda [deg]');
        ylabel(axC, 'Critical speed [m/s]');
        xlim(axC, [min(app.Lam_deg), max(app.Lam_deg)]);
        grid(axC, 'on');
        box(axC, 'on');
        if showLeg
            legend(axC, [hDiv, hFlu], {'Divergence speed', 'Flutter speed'}, 'Location', 'best');
        end
        hold(axC, 'off');

        %% TABS 2 & 3: V-f AND V-g FOR [-|Lambda|, 0, +|Lambda|]
        mode_colors = lines(ndof);
        mode_labels = arrayfun(@(imode) sprintf('Mode %d', imode), 1:ndof, 'UniformOutput', false);

        for p = 1:3
            lam_val  = app.plot_Lams(p);
            iL_match = find(app.Lam_deg == lam_val, 1);

            % --- TAB 2: Frequency vs Speed (V-f) ---
            axF = app.AxFreq(p);
            cla(axF, 'reset');
            hold(axF, 'on');

            h_freq = gobjects(ndof, 1);
            for imode = 1:ndof
                idx_pos = ndof + imode;
                idx_neg = ndof + 1 - imode;
                if useColors
                    cMode = mode_colors(imode, :);
                else
                    cMode = [0, 0, 0];
                end
                h_freq(imode) = plot(axF, app.Vel, app.freq_all(idx_pos, :, iL_match), ...
                    'Color', cMode, 'LineWidth', 1.2);
                plot(axF, app.Vel, app.freq_all(idx_neg, :, iL_match), ...
                    'Color', cMode, 'LineWidth', 1.2, 'HandleVisibility', 'off');
            end

            xlim(axF, [0, app.velend]);
            title(axF, sprintf('Frequency vs Speed (\\Lambda = %d^\\circ)', lam_val));
            xlabel(axF, 'Air Speed (m/s)');
            if p == 1
                ylabel(axF, 'Frequency (Hz)');
            else
                ylabel(axF, '');
            end
            grid(axF, 'on');
            box(axF, 'on');

            if showLeg
                if useColors
                    legend(axF, h_freq, mode_labels, 'Location', 'best');
                else
                    legend(axF, h_freq(1), {'Modal frequencies'}, 'Location', 'best');
                end
            end
            hold(axF, 'off');

            % --- TAB 3: Damping Ratio vs Speed (V-g) ---
            axD = app.AxDamp(p);
            cla(axD, 'reset');
            hold(axD, 'on');

            damp_data = app.damp_all(:, :, iL_match);
            jump_mask = [false(n_states, 1), abs(diff(damp_data, 1, 2)) > 50];
            damp_data(jump_mask) = NaN;

            h_damp_modes = gobjects(ndof, 1);
            for imode = 1:ndof
                idx_pos = ndof + imode;
                idx_neg = ndof + 1 - imode;
                if useColors
                    cMode = mode_colors(imode, :);
                else
                    cMode = [0, 0, 0];
                end
                h_damp_modes(imode) = plot(axD, app.Vel, damp_data(idx_pos, :), ...
                    'Color', cMode, 'LineWidth', 1.2);
                plot(axD, app.Vel, damp_data(idx_neg, :), ...
                    'Color', cMode, 'LineWidth', 1.2, 'HandleVisibility', 'off');
            end

            if useColors
                yline(axD, 0, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
                leg_handles = h_damp_modes(:).';
                leg_labels  = mode_labels;
            else
                yline(axD, 0, 'r', 'LineWidth', 1.2, 'HandleVisibility', 'off');
                leg_handles = h_damp_modes(1);
                leg_labels  = {'Modal damping'};
            end

            if ~isnan(app.Vflu(iL_match))
                h_fl = plot(axD, app.Vflu(iL_match), 0, 'bo', ...
                    'MarkerFaceColor', 'b', 'MarkerSize', 6);
                leg_handles(end+1) = h_fl; %#ok<AGROW>
                leg_labels{end+1}  = sprintf('Flutter: V_f = %.2f m/s', app.Vflu(iL_match)); %#ok<AGROW>
            end

            if ~isnan(app.Vdiv(iL_match))
                xline(axD, app.Vdiv(iL_match), '--m', 'LineWidth', 1.2, 'HandleVisibility', 'off');
                h_div = plot(axD, app.Vdiv(iL_match), -100, 'ms', ...
                    'MarkerFaceColor', 'm', 'MarkerSize', 6);
                leg_handles(end+1) = h_div; %#ok<AGROW>
                leg_labels{end+1}  = sprintf('Divergence: V_d = %.2f m/s', app.Vdiv(iL_match)); %#ok<AGROW>
            end

            xlim(axD, [0, app.velend]);
            ylim(axD, [-105, 105]);
            title(axD, sprintf('Damping Ratio vs Speed (\\Lambda = %d^\\circ)', lam_val));
            xlabel(axD, 'Air Speed (m/s)');
            if p == 1
                ylabel(axD, 'Damping Ratio (%)');
            else
                ylabel(axD, '');
            end
            grid(axD, 'on');
            box(axD, 'on');

            if showLeg
                legend(axD, leg_handles, leg_labels, 'Location', 'northwest');
            end
            hold(axD, 'off');
        end
        drawnow;
    end

    function savedDesc = exportPlotGraphics(app, targetHandle, baseName)
        % Export plots as 300 DPI PNG, plus vector SVG only when Plot SVG Export is ON
        exportgraphics(targetHandle, [baseName '.png'], ...
            'Resolution', 300, 'BackgroundColor', 'white');

        incSvg = ~isempty(app.IncludeSvgButton) && isvalid(app.IncludeSvgButton) ...
            && app.IncludeSvgButton.Value;
        if incSvg
            try
                exportgraphics(targetHandle, [baseName '.svg'], ...
                    'ContentType', 'vector', 'BackgroundColor', 'white');
                savedDesc = sprintf('%s.png and %s.svg', baseName, baseName);
            catch
                exportgraphics(targetHandle, [baseName '.pdf'], ...
                    'ContentType', 'vector', 'BackgroundColor', 'white');
                savedDesc = sprintf('%s.png and %s.pdf (SVG fallback)', baseName, baseName);
            end
        else
            savedDesc = sprintf('%s.png', baseName);
        end
    end

    function exportSinglePlot(app, targetHandle, baseName)
        % Export an individual plot (PNG, plus SVG only if toggled ON)
        try
            drawnow;
            savedDesc = app.exportPlotGraphics(targetHandle, baseName);
            uialert(app.UIFigure, ...
                sprintf('Saved %s in:\n%s', savedDesc, pwd), ...
                'Export Complete', 'Icon', 'success');
        catch ME
            uialert(app.UIFigure, ME.message, 'Export Error', 'Icon', 'error');
        end
    end

    function onExportFormulasPdfPushed(app, ~, ~)
        % Export all formulas and closed-form matrices as ONE 2-page A4 vector PDF
        try
            app.UIFigure.Pointer = 'watch';
            drawnow;
            pdfFile = 'Model_Formulas_and_Matrices.pdf';
            app.exportFormulasA4Pdf(pdfFile);
            app.UIFigure.Pointer = 'arrow';
            uialert(app.UIFigure, ...
                sprintf(['Saved unified 2-page A4 vector PDF (%s) with all 5 boxed ' ...
                         'sections intact in:\n%s'], pdfFile, pwd), ...
                'A4 PDF Export Complete', 'Icon', 'success');
        catch ME
            try
                app.UIFigure.Pointer = 'arrow';
            catch
            end
            uialert(app.UIFigure, ME.message, 'A4 PDF Export Error', 'Icon', 'error');
        end
    end

    function exportSingleSweepPlot(app, plotType, pIdx)
        lam_val = app.plot_Lams(pIdx);
        if lam_val < 0
            lamTag = sprintf('m%ddeg', abs(lam_val));
        elseif lam_val > 0
            lamTag = sprintf('p%ddeg', lam_val);
        else
            lamTag = '0deg';
        end

        if strcmp(plotType, 'freq')
            axHandle = app.AxFreq(pIdx);
            baseName = sprintf('Vf_Sweep_%s', lamTag);
        else
            axHandle = app.AxDamp(pIdx);
            baseName = sprintf('Vg_Sweep_%s', lamTag);
        end
        app.exportSinglePlot(axHandle, baseName);
    end

    function writeSummaryTxt(app, filename)
        fid = fopen(filename, 'w');
        if fid < 0
            error('Could not open %s for writing.', filename);
        end
        cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

        fprintf(fid, '# SWEPT-WING AEROELASTICITY (v5) WORKSPACE EXPORT\n\n');
        fprintf(fid, 'Registration Number : %s (d1=%d, d2=%d, d3=%d)\n', ...
            app.reg_str, app.d1, app.d2, app.d3);
        fprintf(fid, 'Wing Geometry       : s_ref = %.2f m, c = %.2f m, m = %.1f kg/m^2 (Fixed-s mass A)\n', ...
            app.s_ref, app.c, app.m);
        fprintf(fid, 'Elastic Axis & Stiff: xf = %.4f m, xA = %.4f m, EI = %.4e N*m^2, GJ = %.4e N*m^2\n', ...
            app.xf, app.xA, app.EI, app.GJ);
        fprintf(fid, 'Aero Damping Opt    : %d\n', app.AeroDampDropDown.Value);
        fprintf(fid, 'Lift-Curve Opt      : %d\n', app.LiftDropDown.Value);
        fprintf(fid, 'Struct Damping Opt  : %d\n', app.StructDropDown.Value);
        fprintf(fid, 'Span Constant Opt   : %d\n', app.SpanDropDown.Value);
        fprintf(fid, 'Sweep Terms in B    : %d\n', app.SweepBDropDown.Value);
        fprintf(fid, 'Mode Shape Opt      : %d (%d-DoF)\n\n', app.ShapeDropDown.Value, app.ndof);

        fprintf(fid, 'Lambda [deg] | V_div [m/s] | V_flutter [m/s]\n');
        fprintf(fid, '----------------------------------------------\n');
        for iL = 1:length(app.Lam_deg)
            fprintf(fid, '%12d | %11.2f | %15.2f\n', ...
                app.Lam_deg(iL), app.Vdiv(iL), app.Vflu(iL));
        end
    end

    function exportCurrentSet(app, suffix)
        % Export workspace txt + plot tabs (PNG [+ SVG if enabled]) + 2-page A4 PDF + .tex
        origTab = app.RightTabGroup.SelectedTab;

        app.writeSummaryTxt(['workspace_export' suffix '.txt']);

        app.RightTabGroup.SelectedTab = app.TabCritSpeeds;
        drawnow;
        app.exportPlotGraphics(app.AxCrit, ['Critical_Speeds_vs_Sweep_Angle' suffix]);

        app.RightTabGroup.SelectedTab = app.TabFreq;
        drawnow;
        app.exportPlotGraphics(app.TabFreqPlotsGrid, ['Vf_Sweep_Comparison' suffix]);

        app.RightTabGroup.SelectedTab = app.TabDamp;
        drawnow;
        app.exportPlotGraphics(app.TabDampPlotsGrid, ['Vg_Sweep_Comparison' suffix]);

        app.exportFormulasA4Pdf(['Model_Formulas_and_Matrices' suffix '.pdf']);
        app.writeLatexFile(['Model_Formulas_and_Matrices' suffix '.tex']);

        app.RightTabGroup.SelectedTab = origTab;
        drawnow;
    end

    function exportResults(app, ~, ~)
        try
            app.UIFigure.Pointer = 'watch';
            drawnow;
            app.exportCurrentSet('');
            app.UIFigure.Pointer = 'arrow';
            if app.IncludeSvgButton.Value
                plotFmt = '300 DPI PNG + vector SVG';
            else
                plotFmt = '300 DPI PNG only';
            end
            uialert(app.UIFigure, ...
                sprintf(['Exported workspace_export.txt, plots (%s), unified 2-page A4 ' ...
                         'Formulas & Matrices PDF, and .tex source to:\n%s'], plotFmt, pwd), ...
                'Export All Complete', 'Icon', 'success');
        catch ME
            try
                app.UIFigure.Pointer = 'arrow';
            catch
            end
            uialert(app.UIFigure, ME.message, 'Export Error', 'Icon', 'error');
        end
    end

    function exportAllSteps(app, ~, ~)
        % Run Steps 1..4 in sequence (all with z = 1%) and export with _Step1.._Step4
        dlg = [];
        try
            dlg = uiprogressdlg(app.UIFigure, ...
                'Title', 'Exporting All 4 Refinement Steps', ...
                'Message', 'Starting Step 1 of 4...', ...
                'Value', 0);
        catch
        end

        try
            for k = 1:4
                if ~isempty(dlg) && isvalid(dlg)
                    dlg.Value   = (k - 1) / 4;
                    dlg.Message = sprintf('Running & exporting Step %d of 4...', k);
                end
                app.applyRefinementStep(k, true);
                app.exportCurrentSet(sprintf('_Step%d', k));
            end
            if ~isempty(dlg) && isvalid(dlg)
                dlg.Value   = 1;
                dlg.Message = 'Done!';
                close(dlg);
            end
            if app.IncludeSvgButton.Value
                plotFmt = 'PNG + SVG';
            else
                plotFmt = 'PNG only';
            end
            uialert(app.UIFigure, ...
                sprintf(['Completed batch export for Steps 1-4 (_Step1.._Step4) ' ...
                         '(TXT + Plots [%s] + 2-page A4 Formulas/Matrices PDF + .tex) in:\n%s'], ...
                         plotFmt, pwd), ...
                'Batch Export Complete', 'Icon', 'success');
        catch ME
            if ~isempty(dlg) && isvalid(dlg)
                close(dlg);
            end
            uialert(app.UIFigure, ME.message, 'Batch Export Error', 'Icon', 'error');
        end
    end

end

%% COMPONENT INITIALIZATION
methods (Access = private)

    function createComponents(app)
        % Create main 1460x860 light-theme UIFigure (with pre-R2025a fallback)
        try
            app.UIFigure = uifigure('Visible', 'off', 'Theme', 'light');
        catch
            app.UIFigure = uifigure('Visible', 'off');
        end
        app.UIFigure.Position = [60, 50, 1460, 860];
        app.UIFigure.Name     = 'Swept-Wing Binary Aeroelasticity App (DynamicApp_Aeroelasticity)';

        % Main 2-column grid (360 px left panel, 1x right tab group)
        app.MainGrid = uigridlayout(app.UIFigure, [1, 2]);
        app.MainGrid.ColumnWidth   = {360, '1x'};
        app.MainGrid.Padding       = [8 8 8 8];
        app.MainGrid.ColumnSpacing = 8;

        %% LEFT PANEL: MODEL ASSUMPTIONS & RESULTS
        app.LeftPanel = uipanel(app.MainGrid, ...
            'Title', 'Model Assumptions & Results', ...
            'FontWeight', 'bold');
        app.LeftPanel.Layout.Row    = 1;
        app.LeftPanel.Layout.Column = 1;

        app.LeftGrid = uigridlayout(app.LeftPanel, [28, 1]);
        app.LeftGrid.Scrollable = 'on';
        app.LeftGrid.Padding    = [8 6 8 6];
        app.LeftGrid.RowSpacing = 3;
        app.LeftGrid.RowHeight  = { ...
            16, 24, 22, 16, ... % Student / registration controls
            16, 24, ...         % 1. Aero damping
            16, 24, ...         % 2. Lift-curve slope
            16, 24, ...         % 3. Structural damping
            16, 24, ...         % 4. Span held constant
            16, 24, ...         % 5. Sweep terms in B
            16, 24, ...         % 6. Assumed mode shapes
            26, ...             % Manual Refresh / Recalculate button
            16, 38, ...         % 7. |Lambda| slider
            26, ...             % Display options (Legend + Mode Colors)
            16, 52, 26, ...     % Model Refinement Progression
            10, 16, 30, ...     % Spacer + Export Controls header + Distinct SVG toggle strip
            28, ...             % Highlighted Export All button
            180};               % Live Summary Table

        % Student / Registration Number
        app.StudentLabel = uilabel(app.LeftGrid, ...
            'Text', 'Student / Registration Number:', 'FontWeight', 'bold');
        app.StudentDropDown = uidropdown(app.LeftGrid, ...
            'Items', { ...
                '2211346 (d1=6, d2=4, d3=3)', ...
                '2210267 (d1=7, d2=6, d3=2)', ...
                '2179511 (d1=1, d2=1, d3=5)', ...
                '2181163 (d1=3, d2=6, d3=1)', ...
                'Custom Registration Number...'}, ...
            'ItemsData', {'2211346', '2210267', '2179511', '2181163', 'Custom'}, ...
            'Value', '2211346', ...
            'ValueChangedFcn', @(src, evt) app.onStudentChanged(src, evt));

        app.CustomRegEdit = uieditfield(app.LeftGrid, 'text', ...
            'Value', '2211346', ...
            'Enable', 'off', ...
            'Placeholder', 'Enter registration number (>=3 digits)', ...
            'ValueChangedFcn', @(src, evt) app.onCustomRegChanged(src, evt));

        app.RegParamsLabel = uilabel(app.LeftGrid, ...
            'Text', '', 'FontSize', 10, 'FontColor', [0.25, 0.25, 0.25]);

        % 1. Aerodynamic Damping (Step 2 default: Unsteady Mthetadot = -1.2)
        app.AeroDampLabel = uilabel(app.LeftGrid, 'Text', '1. Aerodynamic Damping:');
        app.AeroDampDropDown = uidropdown(app.LeftGrid, ...
            'Items', {'None (B = 0)', 'Quasi-steady (Mthetadot = 0)', 'Unsteady (Mthetadot = -1.2)'}, ...
            'ItemsData', [1, 2, 3], ...
            'Value', 3, ...
            'ValueChangedFcn', @(src, evt) app.onAssumptionChanged(src, evt));

        % 2. Lift-Curve Slope (Step 2 default: 2D Theoretical 2*pi)
        app.LiftLabel = uilabel(app.LeftGrid, 'Text', '2. Lift-Curve Slope:');
        app.LiftDropDown = uidropdown(app.LeftGrid, ...
            'Items', {'2D Theoretical (2*pi)', '3D Finite Wing (a_w)'}, ...
            'ItemsData', [1, 2], ...
            'Value', 1, ...
            'ValueChangedFcn', @(src, evt) app.onAssumptionChanged(src, evt));

        % 3. Structural Damping (default across all Steps 1..4: Proportional z = 1%)
        app.StructLabel = uilabel(app.LeftGrid, 'Text', '3. Structural Damping:');
        app.StructDropDown = uidropdown(app.LeftGrid, ...
            'Items', {'None (z = 0%)', 'Proportional (z = 1%)'}, ...
            'ItemsData', [1, 2], ...
            'Value', 2, ...
            'ValueChangedFcn', @(src, evt) app.onAssumptionChanged(src, evt));

        % 4. Span Held Constant
        app.SpanLabel = uilabel(app.LeftGrid, 'Text', '4. Span Held Constant:');
        app.SpanDropDown = uidropdown(app.LeftGrid, ...
            'Items', {'Projected span (s = 7.5 m)', 'Structural span (s0 = 7.5 m)'}, ...
            'ItemsData', [1, 2], ...
            'Value', 1, ...
            'ValueChangedFcn', @(src, evt) app.onAssumptionChanged(src, evt));

        % 5. Sweep Terms in B
        app.SweepBLabel = uilabel(app.LeftGrid, 'Text', '5. Sweep Terms in Aero Damping B:');
        app.SweepBDropDown = uidropdown(app.LeftGrid, ...
            'Items', {'Yes (Consistent swept B)', 'No (Straight-wing B with s0)'}, ...
            'ItemsData', [1, 2], ...
            'Value', 1, ...
            'ValueChangedFcn', @(src, evt) app.onAssumptionChanged(src, evt));

        % 6. Assumed Mode Shapes (Step 2 default: 2-DoF u^2 bend, u twist)
        app.ShapeLabel = uilabel(app.LeftGrid, 'Text', '6. Assumed Mode Shapes:');
        app.ShapeDropDown = uidropdown(app.LeftGrid, ...
            'Items', { ...
                '2-DoF (u^2 bend, u twist)', ...
                '3-DoF (+u^3 bend, u twist)', ...
                '4-DoF (+u^3 bend, +u^2 twist)'}, ...
            'ItemsData', [1, 2, 3], ...
            'Value', 1, ...
            'ValueChangedFcn', @(src, evt) app.onAssumptionChanged(src, evt));

        % Manual Refresh / Recalculate Model Button
        app.RefreshButton = uibutton(app.LeftGrid, 'push', ...
            'Text', 'Refresh / Recalculate Model', ...
            'FontWeight', 'bold', ...
            'BackgroundColor', [0.89, 0.96, 0.91], ...
            'FontColor', [0.06, 0.35, 0.16], ...
            'ButtonPushedFcn', @(src, evt) app.onRefreshButtonPushed(src, evt));

        % 7. |Lambda| Slider for V-f / V-g plots
        app.LambdaSliderLabel = uilabel(app.LeftGrid, ...
            'Text', '7. V-f / V-g Sweep |Lambda|: 30 deg ([-30, 0, +30])');
        app.LambdaSlider = uislider(app.LeftGrid, ...
            'Limits', [5, 30], ...
            'Value', 30, ...
            'MajorTicks', 5:5:30, ...
            'MinorTicks', [], ...
            'ValueChangingFcn', @(src, evt) app.onLambdaSliderChanging(src, evt), ...
            'ValueChangedFcn', @(src, evt) app.onLambdaSliderChanged(src, evt));

        % Display Options Row
        app.DisplayOptionsGrid = uigridlayout(app.LeftGrid, [1, 2]);
        app.DisplayOptionsGrid.ColumnWidth   = {'1x', '1x'};
        app.DisplayOptionsGrid.Padding       = [0 0 0 0];
        app.DisplayOptionsGrid.ColumnSpacing = 6;

        app.LegendCheckBox = uicheckbox(app.DisplayOptionsGrid, ...
            'Text', 'Show Legends', 'Value', true, ...
            'ValueChangedFcn', @(src, evt) app.updatePlots(src, evt));

        app.ColorModesButton = uibutton(app.DisplayOptionsGrid, 'state', ...
            'Text', 'Mode Colors: ON', 'Value', true, ...
            'ValueChangedFcn', @(src, evt) app.onColorModesToggled(src, evt));

        % Model Refinement Progression Block (opens at Step 2; all steps keep z = 1%)
        app.StepHeaderLabel = uilabel(app.LeftGrid, ...
            'Text', 'Model Refinement Progression (Active: Step 2)', ...
            'FontWeight', 'bold');

        app.StepButtonsGrid = uigridlayout(app.LeftGrid, [2, 2]);
        app.StepButtonsGrid.ColumnWidth   = {'1x', '1x'};
        app.StepButtonsGrid.RowHeight     = {'1x', '1x'};
        app.StepButtonsGrid.Padding       = [0 0 0 0];
        app.StepButtonsGrid.RowSpacing    = 4;
        app.StepButtonsGrid.ColumnSpacing = 4;

        stepLabels = { ...
            'Step 1: 2-DoF QS', ...
            'Step 2: +Unsteady', ...
            'Step 3: +3-DoF u^3', ...
            'Step 4: +3D a_w'};
        app.StepButtons = gobjects(1, 4);
        for k = 1:4
            app.StepButtons(k) = uibutton(app.StepButtonsGrid, 'push', ...
                'Text', stepLabels{k}, ...
                'FontSize', 11, ...
                'ButtonPushedFcn', @(~, ~) app.onStepButtonPushed(k));
            app.StepButtons(k).Layout.Row    = ceil(k / 2);
            app.StepButtons(k).Layout.Column = mod(k - 1, 2) + 1;
        end

        app.StepActionsGrid = uigridlayout(app.LeftGrid, [1, 2]);
        app.StepActionsGrid.ColumnWidth   = {'1x', '1.3x'};
        app.StepActionsGrid.Padding       = [0 0 0 0];
        app.StepActionsGrid.ColumnSpacing = 4;

        app.NextStepButton = uibutton(app.StepActionsGrid, 'push', ...
            'Text', 'Next Step >', ...
            'FontWeight', 'bold', ...
            'ButtonPushedFcn', @(src, evt) app.onNextStepPushed(src, evt));

        app.ExportStepsButton = uibutton(app.StepActionsGrid, 'push', ...
            'Text', 'Export All 4 Steps', ...
            'ButtonPushedFcn', @(src, evt) app.exportAllSteps(src, evt));

        % Visual separation spacer between Model Refinement and Export Controls
        app.ExportSpacerLabel = uilabel(app.LeftGrid, 'Text', '');

        % Export Controls Header
        app.ExportSectionLabel = uilabel(app.LeftGrid, ...
            'Text', 'Export Settings & Actions:', ...
            'FontWeight', 'bold', ...
            'FontColor', [0.16, 0.24, 0.36]);

        % Distinctly styled Plot SVG Toggle container (separated from Step buttons)
        app.SvgToggleGrid = uigridlayout(app.LeftGrid, [1, 2]);
        app.SvgToggleGrid.ColumnWidth     = {'1x', 142};
        app.SvgToggleGrid.RowHeight       = {'1x'};
        app.SvgToggleGrid.Padding         = [8 3 4 3];
        app.SvgToggleGrid.ColumnSpacing   = 6;
        app.SvgToggleGrid.BackgroundColor = [0.95, 0.95, 0.97];

        app.SvgToggleLabel = uilabel(app.SvgToggleGrid, ...
            'Text', 'Vector SVG Plots:', ...
            'FontAngle', 'italic', ...
            'FontWeight', 'bold', ...
            'FontSize', 11, ...
            'FontColor', [0.24, 0.29, 0.36]);
        app.SvgToggleLabel.Layout.Column = 1;

        app.IncludeSvgButton = uibutton(app.SvgToggleGrid, 'state', ...
            'Text', 'OFF  |  PNG Only', ...
            'FontSize', 11, ...
            'FontWeight', 'bold', ...
            'BackgroundColor', [0.97, 0.92, 0.84], ...
            'FontColor', [0.46, 0.28, 0.05], ...
            'Value', false, ...
            'ValueChangedFcn', @(src, evt) app.onIncludeSvgToggled(src, evt));
        app.IncludeSvgButton.Layout.Column = 2;

        % Highlighted Primary Export All Button
        app.ExportButton = uibutton(app.LeftGrid, 'push', ...
            'Text', 'Export All (TXT + PNG + A4 PDF)', ...
            'FontWeight', 'bold', ...
            'BackgroundColor', [0.11, 0.36, 0.72], ...
            'FontColor', [1.00, 1.00, 1.00], ...
            'ButtonPushedFcn', @(src, evt) app.exportResults(src, evt));

        % Live Summary Table
        app.SummaryTable = uitable(app.LeftGrid);
        app.SummaryTable.ColumnName = {'Lambda [deg]', 'V_div [m/s]', 'V_flutter [m/s]'};
        app.SummaryTable.RowName    = {};

        %% RIGHT TAB GROUP
        app.RightTabGroup = uitabgroup(app.MainGrid);
        app.RightTabGroup.Layout.Row    = 1;
        app.RightTabGroup.Layout.Column = 2;

        % --- TAB 1: Critical Speeds vs Sweep + Single Export Button ---
        app.TabCritSpeeds = uitab(app.RightTabGroup, 'Title', 'Critical Speeds vs Sweep');
        app.TabCritGrid   = uigridlayout(app.TabCritSpeeds, [2, 1]);
        app.TabCritGrid.RowHeight  = {'1x', 30};
        app.TabCritGrid.RowSpacing = 6;

        app.AxCrit = uiaxes(app.TabCritGrid);
        app.AxCrit.Layout.Row    = 1;
        app.AxCrit.Layout.Column = 1;

        app.TabCritBtnGrid = uigridlayout(app.TabCritGrid, [1, 3]);
        app.TabCritBtnGrid.Layout.Row    = 2;
        app.TabCritBtnGrid.Layout.Column = 1;
        app.TabCritBtnGrid.ColumnWidth   = {'1x', 260, '1x'};
        app.TabCritBtnGrid.Padding       = [0 0 0 0];

        app.ExportCritBtn = uibutton(app.TabCritBtnGrid, 'push', ...
            'Text', 'Export Critical Speeds (PNG)', ...
            'ButtonPushedFcn', @(~, ~) app.exportSinglePlot(app.AxCrit, 'Critical_Speeds_vs_Sweep_Angle'));
        app.ExportCritBtn.Layout.Row    = 1;
        app.ExportCritBtn.Layout.Column = 2;

        % --- TAB 2: Frequency vs Speed (V-f) ---
        app.TabFreq          = uitab(app.RightTabGroup, 'Title', 'Frequency vs Speed (V-f)');
        app.TabFreqOuterGrid = uigridlayout(app.TabFreq, [2, 1]);
        app.TabFreqOuterGrid.RowHeight  = {'1x', 30};
        app.TabFreqOuterGrid.RowSpacing = 6;

        app.TabFreqPlotsGrid = uigridlayout(app.TabFreqOuterGrid, [1, 3]);
        app.TabFreqPlotsGrid.Layout.Row    = 1;
        app.TabFreqPlotsGrid.Layout.Column = 1;
        app.TabFreqPlotsGrid.Padding       = [0 0 0 0];

        app.TabFreqBtnsGrid = uigridlayout(app.TabFreqOuterGrid, [1, 3]);
        app.TabFreqBtnsGrid.Layout.Row    = 2;
        app.TabFreqBtnsGrid.Layout.Column = 1;
        app.TabFreqBtnsGrid.Padding       = [0 0 0 0];

        % --- TAB 3: Damping Ratio vs Speed (V-g) ---
        app.TabDamp          = uitab(app.RightTabGroup, 'Title', 'Damping Ratio vs Speed (V-g)');
        app.TabDampOuterGrid = uigridlayout(app.TabDamp, [2, 1]);
        app.TabDampOuterGrid.RowHeight  = {'1x', 30};
        app.TabDampOuterGrid.RowSpacing = 6;

        app.TabDampPlotsGrid = uigridlayout(app.TabDampOuterGrid, [1, 3]);
        app.TabDampPlotsGrid.Layout.Row    = 1;
        app.TabDampPlotsGrid.Layout.Column = 1;
        app.TabDampPlotsGrid.Padding       = [0 0 0 0];

        app.TabDampBtnsGrid = uigridlayout(app.TabDampOuterGrid, [1, 3]);
        app.TabDampBtnsGrid.Layout.Row    = 2;
        app.TabDampBtnsGrid.Layout.Column = 1;
        app.TabDampBtnsGrid.Padding       = [0 0 0 0];

        app.AxFreq         = gobjects(1, 3);
        app.ExportFreqBtns = gobjects(1, 3);
        app.AxDamp         = gobjects(1, 3);
        app.ExportDampBtns = gobjects(1, 3);

        for p = 1:3
            app.AxFreq(p) = uiaxes(app.TabFreqPlotsGrid);
            app.AxFreq(p).Layout.Row    = 1;
            app.AxFreq(p).Layout.Column = p;

            app.ExportFreqBtns(p) = uibutton(app.TabFreqBtnsGrid, 'push', ...
                'Text', sprintf('Export V-f (%d deg, PNG)', app.plot_Lams(p)), ...
                'ButtonPushedFcn', @(~, ~) app.exportSingleSweepPlot('freq', p));
            app.ExportFreqBtns(p).Layout.Row    = 1;
            app.ExportFreqBtns(p).Layout.Column = p;

            app.AxDamp(p) = uiaxes(app.TabDampPlotsGrid);
            app.AxDamp(p).Layout.Row    = 1;
            app.AxDamp(p).Layout.Column = p;

            app.ExportDampBtns(p) = uibutton(app.TabDampBtnsGrid, 'push', ...
                'Text', sprintf('Export V-g (%d deg, PNG)', app.plot_Lams(p)), ...
                'ButtonPushedFcn', @(~, ~) app.exportSingleSweepPlot('damp', p));
            app.ExportDampBtns(p).Layout.Row    = 1;
            app.ExportDampBtns(p).Layout.Column = p;
        end

        % --- TAB 4: Assumptions & Trade-offs (Multi-Line 6-Column Table) ---
        app.TabTradeoffs     = uitab(app.RightTabGroup, 'Title', 'Assumptions & Trade-offs');
        app.TabTradeoffsGrid = uigridlayout(app.TabTradeoffs, [4, 1]);
        app.TabTradeoffsGrid.RowHeight  = {68, 28, 30, '1x'};
        app.TabTradeoffsGrid.RowSpacing = 5;
        app.TabTradeoffsGrid.Padding    = [10 10 10 10];

        % Row 1: Dynamic Active-Model Summary Banner
        app.TradeoffsBanner = uitextarea(app.TabTradeoffsGrid, ...
            'Editable', 'off', ...
            'WordWrap', 'on', ...
            'FontWeight', 'bold', ...
            'FontSize', 12, ...
            'BackgroundColor', [0.94, 0.97, 1.00], ...
            'FontColor', [0.06, 0.22, 0.48]);
        app.TradeoffsBanner.Layout.Row    = 1;
        app.TradeoffsBanner.Layout.Column = 1;

        % Row 2: Compact Filter / Text-Size / Export Toolbar
        app.TradeoffsToolbarGrid = uigridlayout(app.TabTradeoffsGrid, [1, 6]);
        app.TradeoffsToolbarGrid.Layout.Row    = 2;
        app.TradeoffsToolbarGrid.Layout.Column = 1;
        app.TradeoffsToolbarGrid.ColumnWidth   = {48, 185, 68, 145, '1x', 175};
        app.TradeoffsToolbarGrid.Padding       = [0 0 0 0];
        app.TradeoffsToolbarGrid.ColumnSpacing = 8;

        app.TradeoffsFilterLabel = uilabel(app.TradeoffsToolbarGrid, ...
            'Text', 'Show:', 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
        app.TradeoffsFilterLabel.Layout.Column = 1;

        app.TradeoffsFilterDropDown = uidropdown(app.TradeoffsToolbarGrid, ...
            'Items', {'All Options (15)', 'Active Model Only (7)'}, ...
            'ItemsData', {'all', 'active'}, ...
            'Value', 'all', ...
            'ValueChangedFcn', @(src, evt) app.onTradeoffsViewChanged(src, evt));
        app.TradeoffsFilterDropDown.Layout.Column = 2;

        app.TradeoffsFontLabel = uilabel(app.TradeoffsToolbarGrid, ...
            'Text', 'Text Size:', 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
        app.TradeoffsFontLabel.Layout.Column = 3;

        app.TradeoffsFontDropDown = uidropdown(app.TradeoffsToolbarGrid, ...
            'Items', {'Compact (11 pt)', 'Standard (12 pt)', 'Large (13.5 pt)'}, ...
            'ItemsData', [11, 12, 13.5], ...
            'Value', 12, ...
            'ValueChangedFcn', @(src, evt) app.onTradeoffsViewChanged(src, evt));
        app.TradeoffsFontDropDown.Layout.Column = 4;

        app.ExportTradeoffsBtn = uibutton(app.TradeoffsToolbarGrid, 'push', ...
            'Text', 'Export Trade-offs (TXT)', ...
            'FontWeight', 'bold', ...
            'ButtonPushedFcn', @(src, evt) app.onExportTradeoffsTxtPushed(src, evt));
        app.ExportTradeoffsBtn.Layout.Column = 6;

        % Row 3: Sticky 6-Column Table Header Bar
        app.TradeoffsHeaderGrid = uigridlayout(app.TabTradeoffsGrid, [1, 6]);
        app.TradeoffsHeaderGrid.Layout.Row      = 3;
        app.TradeoffsHeaderGrid.Layout.Column   = 1;
        app.TradeoffsHeaderGrid.ColumnWidth     = {62, 122, 180, '1.45x', '1.15x', '1.15x'};
        app.TradeoffsHeaderGrid.RowHeight       = {'1x'};
        app.TradeoffsHeaderGrid.Padding         = [7, 4, 22, 4]; % Extra right pad aligns over scrollbar
        app.TradeoffsHeaderGrid.ColumnSpacing   = 8;
        app.TradeoffsHeaderGrid.BackgroundColor = [0.87, 0.91, 0.96];

        hdrNames  = {'Status', 'Category', 'Option', ...
                     'Effect on V_div / V_flu', 'Why Choose It', 'Why Not Choose It'};
        hdrAligns = {'center', 'left', 'left', 'left', 'left', 'left'};
        for hIdx = 1:6
            hLbl = uilabel(app.TradeoffsHeaderGrid, ...
                'Text', hdrNames{hIdx}, ...
                'FontWeight', 'bold', ...
                'FontSize', 12, ...
                'FontColor', [0.07, 0.19, 0.40], ...
                'HorizontalAlignment', hdrAligns{hIdx});
            hLbl.Layout.Column = hIdx;
        end

        % Row 4: Scrollable Multi-Line 6-Column Table Body
        app.TradeoffsBodyGrid = uigridlayout(app.TabTradeoffsGrid, [1, 1]);
        app.TradeoffsBodyGrid.Layout.Row      = 4;
        app.TradeoffsBodyGrid.Layout.Column   = 1;
        app.TradeoffsBodyGrid.Scrollable      = 'on';
        app.TradeoffsBodyGrid.ColumnWidth     = {'1x'};
        app.TradeoffsBodyGrid.Padding         = [1 1 1 1];
        app.TradeoffsBodyGrid.RowSpacing      = 1; % Crisp 1 px horizontal row dividers
        app.TradeoffsBodyGrid.BackgroundColor = [0.78, 0.82, 0.88];

        % --- TAB 5: Scrollable Formulas & Closed-Form Matrices (Unified A4 PDF + LaTeX Code) ---
        app.TabEquations     = uitab(app.RightTabGroup, 'Title', 'Formulas & Matrices');
        app.TabEquationsGrid = uigridlayout(app.TabEquations, [4, 1]);
        app.TabEquationsGrid.RowHeight  = {'1x', 32, 26, 175};
        app.TabEquationsGrid.RowSpacing = 6;
        app.TabEquationsGrid.Padding    = [8 8 8 8];

        % Row 1: Vertically & horizontally scrollable stack of 5 high-legibility LaTeX cards
        app.EqScrollGrid = uigridlayout(app.TabEquationsGrid, [5, 1]);
        app.EqScrollGrid.Layout.Row      = 1;
        app.EqScrollGrid.Layout.Column   = 1;
        app.EqScrollGrid.Scrollable      = 'on';
        app.EqScrollGrid.ColumnWidth     = {1120};
        app.EqScrollGrid.RowHeight       = {820, 380, 440, 390, 430};
        app.EqScrollGrid.Padding         = [6 6 6 6];
        app.EqScrollGrid.RowSpacing      = 12;
        app.EqScrollGrid.BackgroundColor = [0.95, 0.96, 0.98];

        app.AxEqFormulas = uiaxes(app.EqScrollGrid);
        app.AxEqFormulas.Layout.Row    = 1;
        app.AxEqFormulas.Layout.Column = 1;

        app.AxEqMatrixA = uiaxes(app.EqScrollGrid);
        app.AxEqMatrixA.Layout.Row    = 2;
        app.AxEqMatrixA.Layout.Column = 1;

        app.AxEqMatrixED = uiaxes(app.EqScrollGrid);
        app.AxEqMatrixED.Layout.Row    = 3;
        app.AxEqMatrixED.Layout.Column = 1;

        app.AxEqMatrixB = uiaxes(app.EqScrollGrid);
        app.AxEqMatrixB.Layout.Row    = 4;
        app.AxEqMatrixB.Layout.Column = 1;

        app.AxEqMatrixC = uiaxes(app.EqScrollGrid);
        app.AxEqMatrixC.Layout.Row    = 5;
        app.AxEqMatrixC.Layout.Column = 1;

        % Row 2: On-Screen Font Scale Selector + Single Unified A4 PDF Export Button
        app.EqBtnsGrid = uigridlayout(app.TabEquationsGrid, [1, 3]);
        app.EqBtnsGrid.Layout.Row      = 2;
        app.EqBtnsGrid.Layout.Column   = 1;
        app.EqBtnsGrid.ColumnWidth     = {155, '1x', 310};
        app.EqBtnsGrid.Padding         = [0 0 0 0];
        app.EqBtnsGrid.ColumnSpacing   = 8;

        app.EqFontDropDown = uidropdown(app.EqBtnsGrid, ...
            'Items', {'View Font: Standard', 'View Font: Large', 'View Font: Extra Large'}, ...
            'ItemsData', [0.85, 1.00, 1.18], ...
            'Value', 1.00, ...
            'ValueChangedFcn', @(src, evt) app.onEqFontScaleChanged(src, evt));
        app.EqFontDropDown.Layout.Column = 1;

        app.ExportFormulasPdfBtn = uibutton(app.EqBtnsGrid, 'push', ...
            'Text', 'Export Formulas & Matrices (A4 PDF)', ...
            'FontWeight', 'bold', ...
            'BackgroundColor', [0.85, 0.92, 1.00], ...
            'FontColor', [0.05, 0.25, 0.60], ...
            'ButtonPushedFcn', @(src, evt) app.onExportFormulasPdfPushed(src, evt));
        app.ExportFormulasPdfBtn.Layout.Column = 3;

        % Row 3: LaTeX Source Code Toolbar (Copy / Export .tex / Hide-Show)
        app.EqLatexHeaderGrid = uigridlayout(app.TabEquationsGrid, [1, 4]);
        app.EqLatexHeaderGrid.Layout.Row      = 3;
        app.EqLatexHeaderGrid.Layout.Column   = 1;
        app.EqLatexHeaderGrid.ColumnWidth     = {'1x', 110, 110, 100};
        app.EqLatexHeaderGrid.Padding         = [0 0 0 0];
        app.EqLatexHeaderGrid.ColumnSpacing   = 6;

        app.EqLatexLabel = uilabel(app.EqLatexHeaderGrid, ...
            'Text', 'LaTeX Source Code (updates live with active assumptions -- ready for Overleaf/Report):', ...
            'FontWeight', 'bold', 'FontSize', 11.5, 'FontColor', [0.06, 0.22, 0.50]);
        app.EqLatexLabel.Layout.Column = 1;

        app.CopyLatexBtn = uibutton(app.EqLatexHeaderGrid, 'push', ...
            'Text', 'Copy LaTeX', ...
            'FontWeight', 'bold', ...
            'BackgroundColor', [0.89, 0.94, 1.00], ...
            'FontColor', [0.06, 0.22, 0.52], ...
            'ButtonPushedFcn', @(src, evt) app.onCopyLatexPushed(src, evt));
        app.CopyLatexBtn.Layout.Column = 2;

        app.ExportTexBtn = uibutton(app.EqLatexHeaderGrid, 'push', ...
            'Text', 'Export .tex', ...
            'ButtonPushedFcn', @(src, evt) app.onExportTexPushed(src, evt));
        app.ExportTexBtn.Layout.Column = 3;

        app.ToggleLatexBtn = uibutton(app.EqLatexHeaderGrid, 'state', ...
            'Text', 'Hide LaTeX', ...
            'Value', true, ...
            'ValueChangedFcn', @(src, evt) app.onToggleLatexCodePushed(src, evt));
        app.ToggleLatexBtn.Layout.Column = 4;

        % Row 4: Live Read-Only Monospaced LaTeX Code Box
        app.EqLatexTextArea = uitextarea(app.TabEquationsGrid, ...
            'Editable', 'off', ...
            'WordWrap', 'off', ...
            'FontName', 'Courier New', ...
            'FontSize', 11, ...
            'BackgroundColor', [0.98, 0.99, 1.00]);
        app.EqLatexTextArea.Layout.Row    = 4;
        app.EqLatexTextArea.Layout.Column = 1;

        % Show figure once all UI components exist
        app.UIFigure.Visible = 'on';
    end

end

%% APP CREATION AND DELETION
methods (Access = public)

    function app = DynamicApp_Aeroelasticity
        % Construct app, initialize quadrature/catalog, and open at Step 2
        app.initGaussLegendre();
        app.initTradeoffCatalog();
        app.createComponents();
        registerApp(app, app.UIFigure);

        app.parseRegistrationNumber('2211346');
        app.updateExportButtonLabels();
        app.applyRefinementStep(2, false);
        app.runSimulation();

        if nargout == 0
            clear app
        end
    end

    function delete(app)
        % Delete UIFigure when app is deleted
        if ~isempty(app.UIFigure) && isvalid(app.UIFigure)
            delete(app.UIFigure);
        end
    end

end


end