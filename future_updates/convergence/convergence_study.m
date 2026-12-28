%% SWEPT-WING CONVERGENCE STUDY: BENDING AND TORSION COORDINATES
% Divergence and flutter speeds for a sequence of models with different
% numbers of bending (nb) and torsion (nt) generalised coordinates.
%
% Generalised coordinates, with u = y0/s0 (0 at the root, 1 at the tip):
% bending shapes: u^2, u^3, ... up to u^(nb+1)
%   nb = 1 -> u^2 only
%   nb = 2 -> u^2 and u^3
%   nb = 3 -> u^2, u^3 and u^4
%   nb = 4 -> u^2, u^3, u^4 and u^5
% torsion shapes: u, u^2, ... up to u^nt
%   nt = 1 -> u only
%   nt = 2 -> u and u^2
%   nt = 3 -> u, u^2 and u^3
%   nt = 4 -> u, u^2, u^3 and u^4
%
% Degrees of freedom (DOF) = nb + nt. Models in the default sequence:
%   (nb, nt) = (2, 1) -> 3-DOF
%   (nb, nt) = (2, 2) -> 4-DOF
%   (nb, nt) = (2, 3) -> 5-DOF
%   (nb, nt) = (3, 3) -> 6-DOF
%   (nb, nt) = (3, 4) -> 7-DOF
%   (nb, nt) = (4, 4) -> 8-DOF
% The 2-DOF baseline is (nb, nt) = (1, 1).
%
% Convention:
% s  = projected semi-span (fixed)
% s0 = s/cos(Lambda) (structural length)
%
% Each step of the model sequence changes one coordinate count only, so
% each difference isolates one effect.
%
% Method: Gauss-Legendre quadrature, Rayleigh damping, mode tracking with matchpairs.
% Output: convergence_results.csv (all results) and convergence_diffs.csv (changes between models).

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

tol_damp = 1e-6;    % [%] round-off tolerance for flutter crossing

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

%% 4. Model sequence

% Columns: [nb nt]. Each step changes one count only.
models = [1 1;      % 2-DOF (1 bending, 1 torsion), baseline
          2 1;      % 3-DOF (2 bending, 1 torsion)
          2 2;      % 4-DOF (2 bending, 2 torsion)
          2 3;      % 5-DOF (2 bending, 3 torsion)
          3 3;      % 6-DOF (3 bending, 3 torsion)
          3 4;      % 7-DOF (3 bending, 4 torsion)
          4 4];     % 8-DOF (4 bending, 4 torsion)
nModels = size(models, 1);

%% 5. Gauss-Legendre quadrature on u in [0, 1]
% Integrals over the span are replaced by weighted sums at N_gl points.
% The points (nodes) and weights are computed with the Golub-Welsch method:
% the nodes are the eigenvalues of a symmetric tridiagonal matrix, and the
% weights are the squared first components of its eigenvectors.

N_gl = 12;          % Number of quadrature points

% Off-diagonal entries of the Jacobi matrix for Legendre polynomials on [-1, 1]
beta_gl = 0.5 ./ sqrt(1 - (2 * (1:N_gl-1)).^(-2));

% Symmetric tridiagonal Jacobi matrix
T_gl = diag(beta_gl, 1) + diag(beta_gl, -1);

% Eigenvalues D_gl are the nodes on [-1, 1]; eigenvectors V_gl give the weights
[V_gl, D_gl] = eig(T_gl);

% Map nodes from [-1, 1] to [0, 1]
u_gl = (diag(D_gl) + 1).' / 2;      % 1 x N_gl

% Weights for [-1, 1] are V(1,:)^2 and they sum to 1, which is also the
% sum needed on [0, 1], so no rescaling is applied
w_gl = (V_gl(1, :).^2);             % 1 x N_gl (sum = 1)

%% 6. Arrays

Vdiv = NaN(nModels, nL);
Vflu = NaN(nModels, nL);

%% 7. Main loop over models and sweep angle

for iM = 1 : nModels

    nb = models(iM, 1);
    nt = models(iM, 2);
    ndof = nb + nt;
    n_states = 2 * ndof;

    pb = (2 : nb+1).';          % bending powers
    pt = (1 : nt).';            % torsion powers

    for iL = 1 : nL

        Lambda = deg2rad(Lam(iL));
        cL = cos(Lambda);
        sL = sin(Lambda);

        s0 = s / cL;
        r = xA * sL / s0;

        % Shape functions and derivatives on u in [0, 1]
        b   = u_gl .^ pb;                                    % nb x N
        db  = pb .* (u_gl .^ (pb - 1)) / s0;                 % nb x N
        dbb = pb .* (pb - 1) .* (u_gl .^ (pb - 2)) / s0^2;   % nb x N
        t   = u_gl .^ pt;                                    % nt x N
        dt  = pt .* (u_gl .^ (pt - 1)) / s0;                 % nt x N

        %% 7.1 Structural inertia matrix
        A = zeros(ndof);
        A(1:nb, 1:nb)           = c * (b .* w_gl) * b.';
        A(1:nb, nb+1:ndof)      = (c^2/2 - c*xf) * (b .* w_gl) * t.';
        A(nb+1:ndof, 1:nb)      = A(1:nb, nb+1:ndof).';
        A(nb+1:ndof, nb+1:ndof) = (c^3/3 - xf*c^2 + xf^2*c) * (t .* w_gl) * t.';
        A = m * s * A;

        %% 7.2 Structural stiffness matrix
        E = zeros(ndof);
        E(1:nb, 1:nb)           = EI * s0 * (dbb .* w_gl) * dbb.';
        E(nb+1:ndof, nb+1:ndof) = GJ * s0 * (dt .* w_gl) * dt.';

        %% 7.3 Proportional structural damping (Rayleigh)
        alpha = 0;
        beta = 0;
        if damping_Y_N == 1
            omega2 = sort(real(eig(E, A)));
            w1 = sqrt(max(omega2(1), 0));
            w2 = sqrt(max(omega2(2), 0));
            alpha = 2 * w1 * w2 * (-z2 * w1 + z1 * w2) / (w2^2 - w1^2);
            beta  = 2 * (z2 * w2 - z1 * w1) / (w2^2 - w1^2);
        end
        D = alpha * A + beta * E;

        %% 7.4 Aerodynamic stiffness matrix C
        H = [(u_gl - r) .^ pb; -xA * cL * (u_gl - r) .^ pt];   % ndof x N
        T = [db * sL; t * cL];                                 % ndof x N
        C = 0.5 * c * a * cL * s0 * (H .* w_gl) * T.';

        %% 7.5 Aerodynamic damping matrix B (sweep terms included)
        B = zeros(ndof);
        B(:, 1:nb)              = 0.5 * c * a * cL * s0 * (H .* w_gl) * b.';
        B(nb+1:ndof, nb+1:ndof) = (-c^3 * s0 * cL^3 * Mthetadot / 8) * (t .* w_gl) * t.';

        %% 7.6 Loop over airspeed
        detE = det(E);
        det_prev = NaN;
        damp_prev = NaN(n_states, 1);
        lambda_prev = [];
        vd = NaN;
        vf = NaN;

        for iV = 1 : nV

            V = Vel(iV);
            K = rho * V^2 * C + E;
            Cd = rho * V * B + D;

            % Static divergence: first sign change of det(K)/det(E)
            det_curr = det(K) / detE;
            if iV > 1 && isnan(vd) && det_prev > 0 && det_curr <= 0
                vd = Vel(iV-1) - det_prev * (V - Vel(iV-1)) / (det_curr - det_prev);
            end
            det_prev = det_curr;

            % First-order state-space eigenvalues with mode tracking
            Mat = [zeros(ndof), eye(ndof); -(A \ K), -(A \ Cd)];
            lambda = eig(Mat);
            if iV == 1
                [~, order] = sortrows([imag(lambda), real(lambda)]);
                lambda = lambda(order);
            else
                pairs = matchpairs(abs(lambda - lambda_prev.'), 1e6);
                [~, inv_ord] = sort(pairs(:, 2));
                lambda = lambda(pairs(inv_ord, 1));
            end
            lambda_prev = lambda;

            re = real(lambda);
            im = imag(lambda);
            damp = -100 * re ./ sqrt(re.^2 + im.^2);
            freq = abs(im) / (2 * pi);

            % Flutter: first oscillatory mode (f > 0.1 Hz) crossing zero damping
            if iV > 1 && isnan(vf)
                idx = find(freq > 0.1 & damp < -tol_damp & damp_prev >= -tol_damp, 1);
                if ~isempty(idx)
                    dA = damp_prev(idx);
                    dB = damp(idx);
                    vf = Vel(iV-1) - dA * (V - Vel(iV-1)) / (dB - dA);
                end
            end
            damp_prev = damp;

        end

        % Flutter is accepted only below the static divergence speed
        if ~isnan(vd) && ~isnan(vf) && vf >= vd
            vf = NaN;
        end

        Vdiv(iM, iL) = vd;
        Vflu(iM, iL) = vf;

    end

end

%% 8. Relative change between successive models

dVd = NaN(nModels - 1, nL);
dVf = NaN(nModels - 1, nL);
for iM = 1 : nModels - 1
    dVd(iM, :) = 100 * abs(Vdiv(iM+1, :) - Vdiv(iM, :)) ./ Vdiv(iM, :);
    dVf(iM, :) = 100 * abs(Vflu(iM+1, :) - Vflu(iM, :)) ./ Vflu(iM, :);
end

%% 9. Summary

% Convergence table: largest change over all sweep angles, step by step
fprintf('\nConvergence table: largest change between successive models\n');
fprintf('%-14s %-10s %-10s %-16s %-16s\n', 'Step', 'DOF from', 'DOF to', 'max dVdiv [%]', 'max dVflu [%]');
for iM = 1 : nModels - 1
    stepLabel = sprintf('(%d,%d)->(%d,%d)', models(iM,1), models(iM,2), models(iM+1,1), models(iM+1,2));
    fprintf('%-14s %-10d %-10d %-16.2f %-16.2f\n', stepLabel, ...
        sum(models(iM, :)), sum(models(iM+1, :)), ...
        max(dVd(iM, :), [], 'omitnan'), max(dVf(iM, :), [], 'omitnan'));
end

%% 10. Export CSV files

fid = fopen('convergence_results.csv', 'w');
fprintf(fid, 'nb,nt,Lambda_deg,Vdiv_mps,Vflu_mps\n');
for iM = 1 : nModels
    for iL = 1 : nL
        fprintf(fid, '%d,%d,%d,%s,%s\n', models(iM,1), models(iM,2), Lam(iL), ...
            num2str_or_empty(Vdiv(iM, iL), '%.2f'), num2str_or_empty(Vflu(iM, iL), '%.2f'));
    end
end
fclose(fid);

fid = fopen('convergence_diffs.csv', 'w');
fprintf(fid, 'from,to,Lambda_deg,dVdiv_pct,dVflu_pct\n');
for iM = 1 : nModels - 1
    for iL = 1 : nL
        fprintf(fid, '%d-%d,%d-%d,%d,%s,%s\n', models(iM,1), models(iM,2), ...
            models(iM+1,1), models(iM+1,2), Lam(iL), ...
            num2str_or_empty(dVd(iM, iL), '%.2f'), num2str_or_empty(dVf(iM, iL), '%.2f'));
    end
end
fclose(fid);

fprintf('\nWritten: convergence_results.csv and convergence_diffs.csv\n');

%% 11. Plots

% One curve per model in the sequence
% Colour and label by number of degrees of freedom (parameter of the plots)
dofsM = sum(models, 2);
dofList = unique(dofsM);
cmapDof = parula(numel(dofList));
[~, dofIdx] = ismember(dofsM, dofList);
colors = cmapDof(dofIdx, :);
legLabels = cell(nModels, 1);
for iM = 1 : nModels
    legLabels{iM} = sprintf('%d-DOF', dofsM(iM));
end

% Figure 1: critical speeds vs sweep angle
figure(1)
set(gcf, 'Name', 'Critical speeds vs number of coordinates', 'NumberTitle', 'off');

subplot(1, 2, 1); hold on; grid on
for iM = 1 : nModels
    plot(Lam, Vdiv(iM, :), '-o', 'Color', colors(iM, :), 'MarkerSize', 4);
end
title('Divergence speed V_D');
xlabel('Sweep angle \Lambda [deg]');
ylabel('Speed [m/s]');
legend(legLabels, 'Location', 'best');
hold off

subplot(1, 2, 2); hold on; grid on
for iM = 1 : nModels
    plot(Lam, Vflu(iM, :), '-o', 'Color', colors(iM, :), 'MarkerSize', 4);
end
title('Flutter speed V_F');
xlabel('Sweep angle \Lambda [deg]');
ylabel('Speed [m/s]');
hold off

%% LOCAL FUNCTION

function str = num2str_or_empty(value, fmt)
% Empty string for NaN, formatted number otherwise (keeps CSV columns clean)
if isnan(value)
    str = '';
else
    str = sprintf(fmt, value);
end
end