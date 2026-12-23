%% SWEPT-WING BINARY AEROELASTIC MODEL (2/3/4-DoF: BENDING-TORSION COUPLED SYSTEM)
% Standalone computational script on which DynamicApp_Aeroelasticity.m is based.
% Extends the fixed-root wing to sweep angles Lambda = -30:5:30 deg,
% uses fixed planform mass A = m * s * A (constant semi-wing mass across sweep),
% supports 2-DoF, 3-DoF, and 4-DoF assumed shapes via 12-point Gauss-Legendre
% quadrature, includes smooth eigenvalue mode tracking (matchpairs), clean
% divergence breaks, consistent flutter/divergence criteria, plots critical
% speeds vs sweep (Figure 1) and V-f / V-g comparison (Figure 2), and exports
% workspace_export.txt plus PNG and SVG figures.

%% INITIALISE VARIABLES
clear
close all
clc

% GEOMETRY AND MASS DEFINITION
s_ref = 7.5;    % reference semi-span [m]
c     = 2;      % chord [m]
m     = 100;    % mass per unit area of wing [kg/m^2]

% CM AND EA POSITION (from highest registration number 2211346: d1, d2, d3)
d1  = 6;                         % last digit
d2  = 4;                         % second-last digit
d3  = 3;                         % third-last digit
xcm = 0.5 * c;                   % centre of mass position from L.E. [m]
xf  = (0.400 + 0.015 * d1) * c;  % elastic axis (EA) position from L.E. [m]
e   = xf / c - 0.25;             % dimensionless eccentricity [-]
xA  = e * c;                     % EA distance aft of AC [m]

% ASSIGNED BENDING AND TORSIONAL RIGIDITIES
GJ = (0.75 + 0.06 * d2) * 2.0e6; % torsional rigidity [N*m^2]
EI = (0.75 + 0.06 * d3) * 6.0e7; % bending rigidity [N*m^2]

% SPEED, SWEEP, AND DISPLAY SETTINGS
velstart     = 1;            % lowest velocity to consider [m/s]
velend       = 250;          % maximum velocity [m/s] (captures +20..+30 deg divergence)
velinc       = 0.1;          % velocity increment [m/s]
Lam_deg      = -30:5:30;     % sweep angle range [deg] (+ = back, - = forward)
plot_Lams    = [-30, 0, 30]; % [negative, zero, positive] sweep angles for Figure 2
show_legends = true;         % set false to hide legends on Figures 1 & 2

%% USER ASSUMPTION SELECTION
aero_damp_opt = input('Aero damping [1=None, 2=Quasi-steady, 3=Unsteady (Mthetadot=-1.2)]: ');
lift_opt      = input('Lift-curve slope [1=2D (2*pi), 2=3D finite wing (a_w)]: ');
struct_opt    = input('Structural damping [1=None (z=0), 2=Proportional (z=1%)]: ');
span_opt      = input('Span held constant [1=Projected span s=7.5m, 2=Structural span s0=7.5m]: ');
sweep_B_opt   = input('Sweep terms in aero damping B [1=Yes (consistent), 2=No (straight-wing B with s0)]: ');
shape_opt     = input('Assumed shapes [1=2-DoF (u^2, u), 2=3-DoF (+u^3 bend), 3=4-DoF (+u^3 bend, +u^2 twist)]: ');

% 1. Aerodynamic damping
switch aero_damp_opt
    case 1  % No aerodynamic damping
        aero_damp_on = 0;
        Mthetadot    = 0;
    case 2  % Quasi-steady aerodynamics
        aero_damp_on = 1;
        Mthetadot    = 0;
    case 3  % Simplified unsteady aerodynamics
        aero_damp_on = 1;
        Mthetadot    = -1.2;
    otherwise
        error('Invalid aerodynamic damping option. Choose 1, 2, or 3.');
end

% 2. Validate lift-curve slope option (evaluated inside sweep loop so AR = 2*s/c tracks span_opt)
a1 = 2 * pi;
if ~ismember(lift_opt, [1, 2])
    error('Invalid lift-curve slope option. Choose 1 or 2.');
end

% 3. Structural damping
switch struct_opt
    case 1  % No structural damping
        z1 = 0.0;
        z2 = 0.0;
    case 2  % Proportional structural damping (1%)
        z1 = 0.01;
        z2 = 0.01;
    otherwise
        error('Invalid structural damping option. Choose 1 or 2.');
end

% 4. Validate span and sweep-B options
if ~ismember(span_opt, [1, 2])
    error('Invalid span option. Choose 1 or 2.');
end
if ~ismember(sweep_B_opt, [1, 2])
    error('Invalid sweep-B option. Choose 1 or 2.');
end

% 5. Assumed mode shapes (DoF selection)
switch shape_opt
    case 1  % 2-DoF baseline (u^2 bend, u twist)
        nb = 1;
        nt = 1;
    case 2  % 3-DoF (+u^3 bend, u twist)
        nb = 2;
        nt = 1;
    case 3  % 4-DoF (+u^3 bend, +u^2 twist)
        nb = 2;
        nt = 2;
    otherwise
        error('Invalid shape option. Choose 1, 2, or 3.');
end
ndof     = nb + nt;
n_states = 2 * ndof;

% AERODYNAMIC VARIABLES
rho = 1.225; % air density [kg/m^3]

%% PREALLOCATE
Vel       = velstart:velinc:velend;
nV        = length(Vel);
nL        = length(Lam_deg);
nP        = length(plot_Lams);
Vdiv      = NaN(1, nL);
Vflu      = NaN(1, nL);
tol_damp  = 1e-6; % [%] round-off tolerance for flutter crossing
freq_plot = NaN(n_states, nV, nP);
damp_plot = NaN(n_states, nV, nP);

% 12-point Gauss-Legendre quadrature on u in [0, 1]
N_gl         = 12;
beta_gl      = 0.5 ./ sqrt(1 - (2 * (1:N_gl-1)).^(-2));
T_gl         = diag(beta_gl, 1) + diag(beta_gl, -1);
[V_gl, D_gl] = eig(T_gl);
u_gl         = (diag(D_gl) + 1).' / 2;   % 1 x N_gl
w_gl         = (V_gl(1, :).^2);          % 1 x N_gl (sum = 1)

%% SWEEP-ANGLE LOOP
for iL = 1:nL
    Lam = deg2rad(Lam_deg(iL));
    cL  = cos(Lam);
    sL  = sin(Lam);

    % Span scaling choice
    if span_opt == 1
        s  = s_ref;
        s0 = s / cL;
    else
        s0 = s_ref;
        s  = s0 * cL;
    end

    % Lift-curve slope: AR = 2*s/c follows projected span (shrinks with cos(Lam) if span_opt == 2)
    AR = 2 * s / c;
    if lift_opt == 1
        a = a1;
    else
        a = a1 / (1 + a1 / (pi * AR));
    end

    % MODE SHAPE BASIS FUNCTIONS AND DERIVATIVES ON u in [0, 1]
    pb  = (2 : nb+1).';   % bending powers: [2] or [2; 3]
    pt  = (1 : nt).';     % twist powers:   [1] or [1; 2]
    r   = xA * sL / s0;

    b   = u_gl .^ pb;
    db  = pb .* (u_gl .^ (pb - 1)) / s0;
    dbb = pb .* (pb - 1) .* (u_gl .^ (pb - 2)) / s0^2;
    t   = u_gl .^ pt;
    dt  = pt .* (u_gl .^ (pt - 1)) / s0;

    % STRUCTURAL INERTIA MATRIX A (ndof x ndof) - fixed planform mass using projected span s
    A = zeros(ndof);
    A(1:nb, 1:nb)           = c * (b .* w_gl) * b.';
    A(1:nb, nb+1:ndof)      = (c^2/2 - c*xf) * (b .* w_gl) * t.';
    A(nb+1:ndof, 1:nb)      = A(1:nb, nb+1:ndof).';
    A(nb+1:ndof, nb+1:ndof) = (c^3/3 - xf*c^2 + xf^2*c) * (t .* w_gl) * t.';
    A = m * s * A;

    % STRUCTURAL STIFFNESS MATRIX E (ndof x ndof)
    E = zeros(ndof);
    E(1:nb, 1:nb)           = EI * s0 * (dbb .* w_gl) * dbb.';
    E(nb+1:ndof, nb+1:ndof) = GJ * s0 * (dt .* w_gl)  * dt.';

    % PROPORTIONAL STRUCTURAL DAMPING D = alpha*A + beta*E (from first two wind-off modes)
    if z1 == 0 && z2 == 0
        alpha = 0;
        beta  = 0;
    else
        omega2 = sort(real(eig(A \ E)));
        w1     = sqrt(max(omega2(1), 0));
        w2     = sqrt(max(omega2(2), 0));
        alpha  = 2 * w1 * w2 * (-z2 * w1 + z1 * w2) / (w2^2 - w1^2);
        beta   = 2 * (z2 * w2 - z1 * w1) / (w2^2 - w1^2);
    end
    D = alpha * A + beta * E;

    % AERODYNAMIC STIFFNESS MATRIX C_aero (ndof x ndof)
    Hb     = (u_gl - r) .^ pb;
    Ht     = -xA * cL * ((u_gl - r) .^ pt);
    H      = [Hb; Ht];
    T      = [db * sL; t * cL];
    C_aero = 0.5 * c * a * cL * s0 * (H .* w_gl) * T.';

    % AERODYNAMIC DAMPING MATRIX B (ndof x ndof)
    if sweep_B_opt == 1
        G  = H;
        cf = cL;
    else
        G  = [b; -xA * t];
        cf = 1;
    end
    B = zeros(ndof);
    B(:, 1:nb)              = 0.5 * c * a * cf * s0 * (G .* w_gl) * b.';
    B(nb+1:ndof, nb+1:ndof) = (-c^3 * s0 * cf^3 * Mthetadot / 8) * (t .* w_gl) * t.';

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
            % Match current eigenvalues to previous step via linear assignment
            pairs        = matchpairs(abs(lambda - lambda_prev.'), 1e6);
            [~, inv_ord] = sort(pairs(:, 2));
            lambda       = lambda(pairs(inv_ord, 1));
        end
        lambda_prev = lambda;

        re        = real(lambda);
        im        = imag(lambda);
        omega_n   = sqrt(re.^2 + im.^2);
        damp_curr = -100 * re ./ omega_n;
        freq_curr = abs(im) / (2 * pi); % 0 Hz past divergence

        % Flutter detection: first oscillatory mode (f > 0.1 Hz) crossing 0%
        % damping from above, with round-off tolerance for undamped cases (B=0, z=0)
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

        % Store V-f and V-g curves for the 3 selected sweep angles
        [is_target, p_idx] = ismember(Lam_deg(iL), plot_Lams);
        if is_target
            freq_plot(:, iV, p_idx) = freq_curr;
            damp_plot(:, iV, p_idx) = damp_curr;
        end
    end

    % Flutter is accepted only below the static divergence speed
    if ~isnan(Vdiv(iL)) && ~isnan(Vflu(iL)) && Vflu(iL) >= Vdiv(iL)
        Vflu(iL) = NaN;
    end
end

%% PRINT SUMMARY TABLE
fprintf('\nLambda [deg] | V_div [m/s] | V_flutter [m/s]\n');
fprintf('----------------------------------------------\n');
for iL = 1:nL
    fprintf('%12d | %11.2f | %15.2f\n', Lam_deg(iL), Vdiv(iL), Vflu(iL));
end

%% FIGURE 1: CRITICAL SPEEDS VS SWEEP ANGLE
figure(1)
set(gcf, 'Name', 'Critical Speeds vs Sweep Angle', 'NumberTitle', 'off');
hDiv = plot(Lam_deg, Vdiv, '-bo', 'LineWidth', 1.5, 'MarkerSize', 6);
hold on
hFlu = plot(Lam_deg, Vflu, '-rs', 'LineWidth', 1.5, 'MarkerSize', 6);
title('Divergence and Flutter Speed vs Sweep Angle')
xlabel('Sweep angle \Lambda [deg]');
ylabel('Critical speed [m/s]');
xlim([min(Lam_deg), max(Lam_deg)]);
if show_legends
    legend([hDiv, hFlu], {'Divergence speed', 'Flutter speed'}, 'Location', 'best');
end
grid on
hold off

%% FIGURE 2: V-f AND V-g FOR NEGATIVE, ZERO, AND POSITIVE SWEEP
figure(2)
set(gcf, 'Name', 'Vf and Vg Sweep Comparison', 'NumberTitle', 'off', 'Position', [100, 100, 1400, 750]);

% One distinct color per physical mode pair (ordered from lowest to highest wind-off frequency)
mode_colors = lines(ndof);
mode_labels = arrayfun(@(imode) sprintf('Mode %d', imode), 1:ndof, 'UniformOutput', false);

for p = 1:nP
    lam_val  = plot_Lams(p);
    iL_match = find(Lam_deg == lam_val, 1);

    % TOP ROW: Frequency vs Speed
    subplot(2, nP, p);
    hold on
    h_freq = gobjects(ndof, 1);
    for imode = 1:ndof
        idx_pos = ndof + imode;       % +Im branch of physical mode imode
        idx_neg = ndof + 1 - imode;   % -Im conjugate branch (n_states + 1 - idx_pos)
        h_freq(imode) = plot(Vel, freq_plot(idx_pos, :, p), 'Color', mode_colors(imode, :), 'LineWidth', 1.1);
        plot(Vel, freq_plot(idx_neg, :, p), 'Color', mode_colors(imode, :), 'LineWidth', 1.1, 'HandleVisibility', 'off');
    end
    xlim([0 velend]);
    title(sprintf('Frequency vs Speed (\\Lambda = %d^\\circ)', lam_val));
    xlabel('Air Speed (m/s)');
    if p == 1
        ylabel('Frequency (Hz)');
    end
    if show_legends
        legend(h_freq, mode_labels, 'Location', 'best');
    end
    grid on
    hold off

    % BOTTOM ROW: Damping Ratio vs Speed
    subplot(2, nP, nP + p);
    hold on

    % Insert NaN break at the +100% -> -100% divergence jump so no vertical line is drawn
    damp_data = damp_plot(:, :, p);
    jump_mask = [false(n_states, 1), abs(diff(damp_data, 1, 2)) > 50];
    damp_data(jump_mask) = NaN;

    h_damp_modes = gobjects(ndof, 1);
    for imode = 1:ndof
        idx_pos = ndof + imode;       % +Im branch of physical mode imode
        idx_neg = ndof + 1 - imode;   % -Im conjugate branch (n_states + 1 - idx_pos)
        h_damp_modes(imode) = plot(Vel, damp_data(idx_pos, :), 'Color', mode_colors(imode, :), 'LineWidth', 1.1);
        plot(Vel, damp_data(idx_neg, :), 'Color', mode_colors(imode, :), 'LineWidth', 1.1, 'HandleVisibility', 'off');
    end

    yline(0, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xlim([0 velend]);
    ylim([-105 105]);
    title(sprintf('Damping Ratio vs Speed (\\Lambda = %d^\\circ)', lam_val));
    xlabel('Air Speed (m/s)');
    if p == 1
        ylabel('Damping Ratio (%)');
    end
    grid on

    leg_handles = h_damp_modes(:).';
    leg_labels  = mode_labels;

    if ~isnan(Vflu(iL_match))
        h_fl = plot(Vflu(iL_match), 0, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 6);
        leg_handles(end+1) = h_fl; %#ok<AGROW>
        leg_labels{end+1}  = sprintf('Flutter: V_f = %.2f m/s', Vflu(iL_match)); %#ok<AGROW>
    end

    if ~isnan(Vdiv(iL_match))
        xline(Vdiv(iL_match), '--m', 'LineWidth', 1.2, 'HandleVisibility', 'off');
        h_div = plot(Vdiv(iL_match), -100, 'ms', 'MarkerFaceColor', 'm', 'MarkerSize', 6);
        leg_handles(end+1) = h_div; %#ok<AGROW>
        leg_labels{end+1}  = sprintf('Divergence: V_d = %.2f m/s', Vdiv(iL_match)); %#ok<AGROW>
    end

    if show_legends
        legend(leg_handles, leg_labels, 'Location', 'northwest');
    end
    hold off
end

%% END EXPORTS
% Exporting variables outputs in txt
vars = whos;
fid = fopen('workspace_export.txt', 'w');
fprintf(fid, '# MATLAB WORKSPACE EXPORT\n\n');
bt3 = repmat('`', 1, 3);

for i = 1:length(vars)
    varName  = vars(i).name;
    varSize  = sprintf('%dx', vars(i).size);
    varSize  = varSize(1:end-1);
    varClass = vars(i).class;

    fprintf(fid, '## Variable: %s\n', varName);
    fprintf(fid, '- **Type:** %s | **Dimensions:** %s\n\n', varClass, varSize);

    if prod(vars(i).size) <= 5000
        varValue = evalc(['disp(' varName ')']);
        fprintf(fid, '%s\n%s%s\n\n', bt3, varValue, bt3);
    else
        fprintf(fid, '*[Variable too large for full output. First 10 rows:]*\n%s\n', bt3);
        varValue = evalc(['disp(' varName '(1:min(10,end), :))']);
        fprintf(fid, '%s%s\n\n', varValue, bt3);
    end
    fprintf(fid, '----------------------------------------\n\n');
end

fclose(fid);
disp('Export completed: workspace_export.txt');

% Export all open figures as high-resolution PNGs (300 DPI) and vector SVGs
figHandles = findall(groot, 'Type', 'figure');
for k = 1:length(figHandles)
    figName = figHandles(k).Name;
    if isempty(figName)
        figNum = figHandles(k).Number;
        if isempty(figNum)
            baseName = sprintf('figure_%d', k);
        else
            baseName = sprintf('figure_%d', figNum);
        end
    else
        baseName = strrep(figName, ' ', '_'); % replace spaces for clean filenames
    end
    exportgraphics(figHandles(k), [baseName '.png'], 'Resolution', 300);
    saveas(figHandles(k), [baseName '.svg'], 'svg');
end
disp('All open figures exported as PNG and SVG!');
