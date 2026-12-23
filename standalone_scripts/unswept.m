%% STRAIGHT-WING 2-DOF BINARY MODEL
% Frequency and damping ratio vs speed
%
% Generalised coordinates:
% q1 = bending phi = (y0/s0)^2
% q2 = torsion
%
% Straight wing: all terms use the semi-span s
%
% ASSUMPTION: unsteady aerodynamic damping only through
% Mthetadot = -1.2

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

nM = 4;             % Number of eigenvalues (2 DOF)

%% 3. Arrays
freq = NaN(nM, nV);
damp = NaN(nM, nV);
eigVal = complex(NaN(nM, nV));

%% 4. Eigenvalue permutations for mode tracking
P = perms(1:nM);

%% 5. Structural matrices
%% 5.1 Structural inertia matrix

a11 = s * c / 5;
a12 = s / 4 * (c^2 / 2 - c * xf);
a21 = a12;
a22 = s / 3 * (c^3 / 3 - c^2 * xf + xf^2 * c);

A = m * [a11, a12;
    a21, a22];

%% 5.2 Structural stiffness matrix

E = [4 * EI / s^3,  0;
    0,              GJ / s];

%% 5.3 Proportional structural damping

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

%% 5.4 Aerodynamic damping matrix

B = [(1/10) * c * a * s, 0;

    -(1/8) * c * a * xA * s, ...
    -(c^3 * s * Mthetadot)/24];

%% 6.5 Aerodynamic stiffness matrix

C = [0, c * a * s / 8;
    0, -c * a * xA * s / 6];

%% 6. Loop over airspeed

for iV = 1 : nV

    V = Vel(iV);

    %% 6.3 State-space matrix (4x4)

    AS = [zeros(2), eye(2);
        -A \ (rho * V^2 * C + E), ...
        -A \ (rho * V * B + D)];

    %% 6.4 Eigenvalue calculation

    lambdaRaw = eig(AS);

    %% 6.5 Mode tracking using complex eigenvalue distance

    if iV == 1

        [~, idx] = sortrows( ...
            [imag(lambdaRaw), real(lambdaRaw)], [1 2]);

        lambda = lambdaRaw(idx);

    else

        lambdaPrev = eigVal(:, iV-1);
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

    eigVal(:, iV) = lambda;

    %% 6.6 Frequency and damping ratio

    freq(:, iV) = abs(imag(lambda)) / (2 * pi);

    lambdaAbs = abs(lambda);
    zeta = NaN(nM, 1);

    valid = lambdaAbs > eps;

    zeta(valid) = -100 * real(lambda(valid)) ...
                  ./ lambdaAbs(valid);

    damp(:, iV) = zeta;

end

%% 7. Plot settings

mode_colors = lines(2);
mode_labels = {'Mode 1', 'Mode 2'};

%% PLOT 1: Frequency vs Speed (V-f)

figure('Color', 'w', 'Name', 'Frequency vs Speed (Straight Wing)');

hold on;

h_freq = gobjects(2, 1);

for imode = 1 : 2

    % Rows 3 and 4 hold the positive-imaginary eigenvalues
    row = 2 + imode;

    h_freq(imode) = plot(Vel, freq(row, :), ...
        'Color', mode_colors(imode, :), ...
        'LineWidth', 1.2);

end

xlim([0, velend]);

title('Frequency vs Speed - Straight Wing');
xlabel('Air Speed (m/s)');
ylabel('Frequency (Hz)');

grid on;
box on;

legend(h_freq, mode_labels, 'Location', 'best');

hold off;


%% PLOT 2: Damping Ratio vs Speed (V-g)

figure('Color', 'w', 'Name', 'Damping Ratio vs Speed (Straight Wing)');

hold on;

% Remove round-off jumps between consecutive speeds
damp_data = damp;

jump_mask = [false(nM, 1), ...
             abs(diff(damp_data, 1, 2)) > 50];

damp_data(jump_mask) = NaN;

h_damp = gobjects(2, 1);

for imode = 1 : 2

    row = 2 + imode;

    h_damp(imode) = plot(Vel, damp_data(row, :), ...
        'Color', mode_colors(imode, :), ...
        'LineWidth', 1.2);

end

yline(0, '--k', 'LineWidth', 1.2, ...
    'HandleVisibility', 'off');

xlim([0, velend]);
ylim([-105, 105]);

title('Damping Ratio vs Speed - Straight Wing');
xlabel('Air Speed (m/s)');
ylabel('Damping Ratio (%)');

grid on;
box on;

legend(h_damp, mode_labels, 'Location', 'northwest');

hold off;