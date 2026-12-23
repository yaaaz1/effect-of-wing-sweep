%% SWEPT-WING 2-DOF BINARY MODEL
% Frequency, damping ratio, divergence and flutter vs speed
%
% Generalised coordinates:
% q1 = bending phi = (y0/s0)^2
% q2 = torsion
%
% Convention:
% s  = projected semi-span (fixed)
% s0 = s/cos(Lambda) (structural length)
%
% Divergence: first sign change of det(rho*V^2*C + E)
% Flutter: first speed where the damping of an oscillatory mode

clear; clc; close all

%% 1. System parameters

d1 = 6;             % Last digit
d2 = 4;             % Second-last digit
d3 = 3;             % Third-last digit

s = 7.5;            % Semi-span (projected) [m]
c = 2;              % Chord [m]
m = 100;            % Mass per unit area [kg/m^2]

xf = (0.400 + 0.015 * d1) * c;   % Elastic axis from leading edge
xA = xf - c/4;                   % Distance between aerodynamic centre and EA

EI0 = 6.0e7;
GJ0 = 2.0e6;

EI = (0.75 + 0.06 * d3) * EI0;   % Bending rigidity
GJ = (0.75 + 0.06 * d2) * GJ0;   % Torsional rigidity

a = 2 * pi;         % 2D lift curve slope
rho = 1.225;        % Air density [kg/m^3]
Mthetadot = -1.2;   % Unsteady aerodynamic damping term

damping_Y_N = 1;    % 1 = structural damping ON, 0 = OFF
z1 = 0.01;          % Structural damping ratio, mode 1
z2 = 0.01;          % Structural damping ratio, mode 2

%% 2. Speed range

velstart = 1;       % Lowest velocity [m/s]
velend = 250;       % Highest velocity [m/s]
velinc = 0.1;       % Velocity increment [m/s]

Vel = velstart : velinc : velend;
nV = numel(Vel);

%% 3. Sweep range

Lamstart = -30;     % Lowest sweep angle [deg]
Laminc = 5;         % Sweep increment [deg]
Lamend = 30;        % Highest sweep angle [deg]

Lam = Lamstart : Laminc : Lamend;
nL = numel(Lam);

nM = 4;             % Number of eigenvalues (2 DOF)

%% 4. Arrays

freq = NaN(nM, nV, nL);
damp = NaN(nM, nV, nL);
eigVal = complex(NaN(nM, nV, nL));
detK = NaN(nV, nL);

%% 5. Eigenvalue permutations for mode tracking

P = perms(1:nM);

%% 6. Main loop over sweep angle

for iL = 1 : nL

    Lambda = deg2rad(Lam(iL));

    cL = cos(Lambda);
    sL = sin(Lambda);

    s0 = s / cL;

    %% 6.1 Structural inertia matrix

    a11 = s * c / 5;
    a12 = s / 4 * (c^2 / 2 - c * xf);
    a21 = a12;
    a22 = s / 3 * (c^3 / 3 - c^2 * xf + xf^2 * c);

    A = m * [a11, a12;
             a21, a22];

    %% 6.2 Structural stiffness matrix

    E = [4 * EI / s0^3,  0;
         0,              GJ / s0];

    %% 6.3 Proportional structural damping

    alpha = 0;
    beta = 0;

    if damping_Y_N == 1

        omega2 = sort(eig(E, A));

        w1 = sqrt(omega2(1));
        w2 = sqrt(omega2(2));

        alpha = 2 * w1 * w2 * (z1 * w2 - z2 * w1) ...
                / (w2^2 - w1^2);

        beta = 2 * (z2 * w2 - z1 * w1) ...
               / (w2^2 - w1^2);

    end

    D = alpha * A + beta * E;

    %% 6.4 Aerodynamic damping matrix

    B = [(1/2) * c * a * s0 * cL * ...
        (1/5 - (xA * sL)/(2 * s0) ...
        + (xA^2 * sL^2)/(3 * s0^2)), 0;

        -(1/2) * c * a * xA * s0 * cL^2 * ...
        (1/4 - (xA * sL)/(3 * s0)), ...
        -(c^3 * s0 * cL^3 * Mthetadot)/24];

    %% 6.5 Aerodynamic stiffness matrix

    C = (1/2) * c * a * cL * [
        2 * sL * (1/4 - (2*xA*sL)/(3*s0) + (xA^2*sL^2)/(2*s0^2)), ...
        cL * (s0/4 - (2*xA*sL)/3 + (xA^2*sL^2)/(2*s0));
        
        -2*xA*cL*sL * (1/3 - (xA*sL)/(2*s0)), ...
        -xA*cL^2 * (s0/3 - (xA*sL)/2)];

    %% 6.6 Loop over airspeed

    for iV = 1 : nV

        V = Vel(iV);

        %% Divergence indicator

        detK(iV, iL) = det(rho * V^2 * C + E);

        %% State-space matrix (4x4)

        AS = [zeros(2), eye(2);
            -A \ (rho * V^2 * C + E), ...
            -A \ (rho * V * B + D)];

        %% Eigenvalue calculation

        lambdaRaw = eig(AS);

        %% Mode tracking using complex eigenvalue distance

        if iV == 1

            [~, idx] = sortrows( ...
                [imag(lambdaRaw), real(lambdaRaw)], [1 2]);

            lambda = lambdaRaw(idx);

        else

            lambdaPrev = eigVal(:, iV-1, iL);

            bestCost = Inf;
            lambda = lambdaRaw;

            for ip = 1 : size(P, 1)

                candidate = lambdaRaw(P(ip, :));
                candidate = candidate(:);

                cost = sum(abs(lambdaPrev - candidate));

                if cost < bestCost
                    bestCost = cost;
                    lambda = candidate;
                end

            end

        end

        eigVal(:, iV, iL) = lambda;

        %% Frequency and damping ratio

        freq(:, iV, iL) = abs(imag(lambda)) / (2 * pi);

        lambdaAbs = abs(lambda);

        zeta = NaN(nM, 1);

        valid = lambdaAbs > eps;

        zeta(valid) = -100 * real(lambda(valid)) ...
                      ./ lambdaAbs(valid);

        damp(:, iV, iL) = zeta;

    end

end

%% 7. Critical speeds

Vdiv = NaN(1, nL);
Vflu = NaN(1, nL);

for iL = 1 : nL

    %% 7.1 Divergence speed

    dk = detK(:, iL);

    id = find( ...
        (dk(1:end-1) > 0 & dk(2:end) <= 0) | ...
        (dk(1:end-1) < 0 & dk(2:end) >= 0), 1);

    if ~isempty(id)

        Vdiv(iL) = Vel(id) - ...
            dk(id) * (Vel(id+1) - Vel(id)) / ...
            (dk(id+1) - dk(id));

    end

    %% 7.2 Flutter speed

    Vf_candidates = [];

    for jj = 1 : nM

        f = freq(jj, :, iL);
        z = damp(jj, :, iL);

        k = find( ...
            z(1:end-1) > 0 & z(2:end) <= 0 & ...
            f(1:end-1) > 0.1 & f(2:end) > 0.1, 1);

        if ~isempty(k)

            Vf_candidate = Vel(k) - ...
                z(k) * (Vel(k+1) - Vel(k)) / ...
                (z(k+1) - z(k));

            Vf_candidates(end+1) = Vf_candidate;

        end

    end

    if ~isempty(Vf_candidates)

        Vf = min(Vf_candidates);

        if isnan(Vdiv(iL)) || Vf < Vdiv(iL)
            Vflu(iL) = Vf;
        end

    end

end

%% 8. Summary table

fprintf('\n%8s %14s %14s\n', ...
    'Lambda', 'V_div [m/s]', 'V_flu [m/s]');

for iL = 1 : nL

    fprintf('%8g %14.2f %14.2f\n', ...
        Lam(iL), Vdiv(iL), Vflu(iL));

end

fprintf(['\nNaN = critical speed not identified within the ' ...
         'considered velocity range, or flutter occurs above divergence.\n']);

%% 9. Plot settings

plot_Lams  = [-30, 0, 30];     % Sweep angles shown in V-f / V-g
mode_colors = lines(2);        % One colour per mode (conjugate pairs)
mode_labels = {'Mode 1', 'Mode 2'};

%% PLOT 1: Frequency vs Speed (V-f)

figure('Color', 'w', 'Name', 'Frequency vs Speed (V-f)');
tiledlayout(1, 3, 'TileSpacing', 'compact');

for p = 1:3

    iL_match = find(Lam == plot_Lams(p), 1);

    ax = nexttile;
    hold(ax, 'on');

    h_freq = gobjects(2, 1);
    for imode = 1:2

        % Rows 3 and 4 hold the positive-imaginary eigenvalues
        % (sorted by imag at V = 1)
        row = 2 + imode;

        h_freq(imode) = plot(ax, Vel, freq(row, :, iL_match), ...
            'Color', mode_colors(imode, :), 'LineWidth', 1.2);
    end

    xlim(ax, [0, velend]);
    title(ax, sprintf('Frequency vs Speed (\\Lambda = %d^\\circ)', plot_Lams(p)));
    xlabel(ax, 'Air Speed (m/s)');
    if p == 1
        ylabel(ax, 'Frequency (Hz)');
    end
    grid(ax, 'on');
    box(ax, 'on');
    legend(ax, h_freq, mode_labels, 'Location', 'best');
    hold(ax, 'off');

end

%% PLOT 2: Damping Ratio vs Speed (V-g)

figure('Color', 'w', 'Name', 'Damping Ratio vs Speed (V-g)');
tiledlayout(1, 3, 'TileSpacing', 'compact');

for p = 1:3

    iL_match = find(Lam == plot_Lams(p), 1);

    ax = nexttile;
    hold(ax, 'on');

    % Remove round-off jumps (same masking as the app)
    damp_data = damp(:, :, iL_match);
    jump_mask = [false(nM, 1), abs(diff(damp_data, 1, 2)) > 50];
    damp_data(jump_mask) = NaN;

    h_damp = gobjects(2, 1);
    for imode = 1:2

        row = 2 + imode;

        h_damp(imode) = plot(ax, Vel, damp_data(row, :), ...
            'Color', mode_colors(imode, :), 'LineWidth', 1.2);
    end

    yline(ax, 0, '--k', 'LineWidth', 1.2, 'HandleVisibility', 'off');

    leg_handles = h_damp(:).';
    leg_labels  = mode_labels;

    % Flutter marker (blue dot on the zero line)
    if ~isnan(Vflu(iL_match))
        h_fl = plot(ax, Vflu(iL_match), 0, 'bo', ...
            'MarkerFaceColor', 'b', 'MarkerSize', 6);
        leg_handles(end+1) = h_fl;
        leg_labels{end+1}  = sprintf('Flutter: V_f = %.2f m/s', Vflu(iL_match));
    end

    % Divergence marker (magenta vertical line)
    if ~isnan(Vdiv(iL_match))
        xline(ax, Vdiv(iL_match), '--m', 'LineWidth', 1.2, 'HandleVisibility', 'off');
        h_div = plot(ax, Vdiv(iL_match), -100, 'ms', ...
            'MarkerFaceColor', 'm', 'MarkerSize', 6);
        leg_handles(end+1) = h_div;
        leg_labels{end+1}  = sprintf('Divergence: V_d = %.2f m/s', Vdiv(iL_match));
    end

    xlim(ax, [0, velend]);
    ylim(ax, [-105, 105]);
    title(ax, sprintf('Damping Ratio vs Speed (\\Lambda = %d^\\circ)', plot_Lams(p)));
    xlabel(ax, 'Air Speed (m/s)');
    if p == 1
        ylabel(ax, 'Damping Ratio (%)');
    end
    grid(ax, 'on');
    box(ax, 'on');
    legend(ax, leg_handles, leg_labels, 'Location', 'northwest');
    hold(ax, 'off');

end

%% PLOT 3: Critical Speeds vs Sweep Angle

figure('Color', 'w', 'Name', 'Critical Speeds vs Sweep');
hold on;
grid on;
box on;

hDiv = plot(Lam, Vdiv, '-bo', 'LineWidth', 1.6, 'MarkerSize', 6);
hFlu = plot(Lam, Vflu, '-rs', 'LineWidth', 1.6, 'MarkerSize', 6);

title('Divergence and Flutter Speed vs Sweep Angle');
xlabel('Sweep angle \Lambda [deg]');
ylabel('Critical speed [m/s]');
xlim([min(Lam), max(Lam)]);
legend([hDiv, hFlu], {'Divergence speed', 'Flutter speed'}, 'Location', 'best');

hold off;