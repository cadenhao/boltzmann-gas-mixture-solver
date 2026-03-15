function [velocityL, velocityH, temperatureL, temperatureH, t] = ...
    solver_asym(fL_init, fH_init, params)
% SOLVER_ASYM  Time evolution solver using the AE method, tracking
%   macroscopic quantities (velocity, temperature) over time.
%
%   This solver is designed for long-time simulations where the epochal
%   relaxation phenomenon is observed.  It records macroscopic moments at
%   each time step rather than storing the full distribution functions.
%
%   Inputs:
%       fL_init, fH_init - Nv x Nv initial distributions.
%       params            - Parameter struct from parameters().
%
%   Outputs:
%       velocityL, velocityH       - Mean velocity histories (timesteps x 1).
%       temperatureL, temperatureH - Temperature histories (timesteps x 1).
%       t                          - Final time reached.
%
%   Note: velocityH is stored as epsilon * uH1, reflecting the disparate
%   mass scaling (Remark 1 in the paper).

fL = fL_init;
fH = fH_init;

epsilon   = params.epsilon;
dt        = params.dt;
timesteps = params.timesteps;
v         = params.v;
v1        = params.v1;
v2        = params.v2;

fprintf('AE evolution | eps = %.1e, Nv = %d, dt = %.1e | Progress: %3d%%', ...
    epsilon, params.Nv, dt, 0);

velocityL    = zeros(timesteps, 1);
velocityH    = zeros(timesteps, 1);
temperatureL = zeros(timesteps, 1);
temperatureH = zeros(timesteps, 1);

t = 0;
for step = 1:timesteps
    % --- Compute macroscopic moments ---
    nL  = trapz(v, trapz(v, fL, 1), 2);
    nH  = trapz(v, trapz(v, fH, 1), 2);
    uL1 = trapz(v, trapz(v, v1 .* fL, 1), 2) / nL;
    uL2 = trapz(v, trapz(v, v2 .* fL, 1), 2) / nL;
    uH1 = trapz(v, trapz(v, v1 .* fH, 1), 2) / nH;
    uH2 = trapz(v, trapz(v, v2 .* fH, 1), 2) / nH;
    TL  = trapz(v, trapz(v, ((uL1-v1).^2 + (uL2-v2).^2) .* fL, 1), 2) / (2*nL);
    TH  = trapz(v, trapz(v, ((uH1-v1).^2 + (uH2-v2).^2) .* fH, 1), 2) / (2*nH);

    velocityL(step)    = uL1;
    velocityH(step)    = epsilon * uH1;
    temperatureL(step) = TL;
    temperatureH(step) = TH;

    % --- Time-stepping ---
    try
        [QLH_asym, QHL_asym] = asymptotic_operators(fL, fH, params);
        QLL = Boltzmann(fL, fL, params);
        QHH = Boltzmann(fH, fH, params);

        fL = fL + dt * (QLL + QLH_asym);
        fH = fH + epsilon * dt * (QHH + QHL_asym);
    catch
        warning('Solution diverged at step %d. Returning current state.', step);
        return;
    end

    t = t + dt;
    fprintf('\b\b\b\b%3.0f%%', step / timesteps * 100);
end
fprintf('\n');
end


% =========================================================================
%  Asymptotic inter-particle collision operators
% =========================================================================

function [QLH_asym, QHL_asym] = asymptotic_operators(fL, fH, params)

epsilon  = params.epsilon;
fL_polar = cart2polar(fL, params);
prefactor = sqrt(1 + epsilon^2);

QLH0 = prefactor * QLH0_operator(fL_polar, fH, params);
QLH1 = prefactor * QLH1_operator(fL, fL_polar, fH, params);
QLH2 = prefactor * QLH2_operator(fL, fL_polar, fH, params);

QHL0 = prefactor * QHL0_operator(fH, fL, params);
QHL1 = prefactor * QHL1_operator(fH, fL, params);

QLH_asym = QLH0 + epsilon * QLH1 + epsilon^2 * QLH2;
QHL_asym = QHL0 + epsilon * QHL1;
end


function QLH0 = QLH0_operator(fL_polar, fH, params)
Nv    = params.Nv;
sigma = params.sigma;
BLH   = params.BLH;
v     = params.v;

nH = trapz(v, trapz(v, fH, 1), 2);
QLH0_polar = BLH * nH .* (trapz(sigma, fL_polar, 2) - 2*pi * fL_polar);
QLH0 = polar2cart(QLH0_polar, params);
QLH0(Nv/2+1, Nv/2+1) = 0;
end


function QLH1 = QLH1_operator(fL, fL_polar, fH, params)
Nv    = params.Nv;
r     = params.r;
sigma = params.sigma;
BLH   = params.BLH;
v     = params.v;
v1    = params.v1;
v2    = params.v2;
dv    = params.dv;
dr    = params.dr;

nH  = trapz(v, trapz(v, fH, 1), 2);
uH1 = trapz(v, trapz(v, v1 .* fH, 1), 2);
uH2 = trapz(v, trapz(v, v2 .* fH, 1), 2);

DrfL = gradient(fL_polar.', dr).';
[Dv2fL, Dv1fL] = gradient(fL, dv);

A1 = trapz(sigma, cos(sigma.') .* DrfL, 2);
A2 = trapz(sigma, cos(sigma.') .* fL_polar, 2);
A3 = trapz(sigma, DrfL, 2);
A4 = trapz(sigma, sin(sigma.') .* DrfL, 2);
A5 = trapz(sigma, sin(sigma.') .* fL_polar, 2);

QLH1_polar = BLH * nH .* ( ...
    uH1 .* (A1 + A2./r - cos(sigma.') .* A3) + ...
    uH2 .* (A4 - A5./r - sin(sigma.') .* A3));

QLH1 = polar2cart(QLH1_polar, params);
QLH1(Nv/2+1, Nv/2+1) = 2*pi * BLH * nH * ...
    (uH1 * Dv1fL(Nv/2+1, Nv/2+1) + uH2 * Dv2fL(Nv/2+1, Nv/2+1));
end


function QLH2 = QLH2_operator(fL, fL_polar, fH, params)
Nv    = params.Nv;
r     = params.r;
sigma = params.sigma;
BLH   = params.BLH;
v     = params.v;
v1    = params.v1;
v2    = params.v2;
dr    = params.dr;

nH  = trapz(v, trapz(v, fH, 1), 2);
uH1 = trapz(v, trapz(v, v1 .* fH, 1), 2);
uH2 = trapz(v, trapz(v, v2 .* fH, 1), 2);
TH  = trapz(v, trapz(v, ((uH1-v1).^2 + (uH2-v2).^2) .* fH, 1), 2) / (2*nH);

P11 = trapz(v, trapz(v, v1.^2   .* fH, 1), 2);
P12 = trapz(v, trapz(v, v1.*v2  .* fH, 1), 2);
P22 = trapz(v, trapz(v, v2.^2   .* fH, 1), 2);

DrfL  = gradient(fL_polar.', dr).';
DrrfL = gradient(DrfL.', dr).';

cs = cos(sigma.');
sn = sin(sigma.');

A1  = trapz(sigma, fL_polar, 2);
A2  = trapz(sigma, cs .* fL_polar, 2);
A3  = trapz(sigma, sn .* fL_polar, 2);
A4  = trapz(sigma, DrfL, 2);
A5  = trapz(sigma, cs .* DrfL, 2);
A6  = trapz(sigma, sn .* DrfL, 2);
A7  = trapz(sigma, DrrfL, 2);
A8  = trapz(sigma, cs.^2 .* DrrfL, 2);
A9  = trapz(sigma, (2*cs.^2 - sn.^2) .* DrfL, 2);
A10 = trapz(sigma, cs .* DrrfL, 2) + A5./r - A2./r.^2;
A11 = trapz(sigma, cs .* sn .* DrrfL, 2);
A12 = trapz(sigma, cs .* sn .* DrfL, 2);
A13 = trapz(sigma, cs .* sn .* fL_polar, 2);
A14 = trapz(sigma, sn .* DrrfL, 2) - A6./r + A3./r.^2;
A15 = trapz(sigma, sn.^2 .* DrrfL, 2);
A16 = trapz(sigma, (2*sn.^2 - cs.^2) .* DrfL, 2);

QLH2_polar = ...
      2*nH.*A1 - cs.*A2 - sn.*A3 ...
    + nH.*r.*A4 ...
    + (0.5*nH*(uH1^2+uH2^2) + nH*TH) .* A4./r ...
    - nH.*r.*(cs.*A5 + sn.*A6) ...
    + 0.5*P11.*(cs.^2.*(A7-A4./r) + A8 + A9./r - 2*cs.*A10) ...
    + P12.*(cs.*sn.*(A7-A4./r) + A11 + 3*A12./r + 2*A13./r.^2 + sn.*A10 + cs.*A14) ...
    + 0.5*P22.*(sn.^2.*(A7-A4./r) + A15 + A16./r - 2*sn.*A14);

QLH2_polar = QLH2_polar * BLH;
QLH2 = polar2cart(QLH2_polar, params);
QLH2(Nv/2+1, Nv/2+1) = 4*pi * BLH * nH * fL(Nv/2+1, Nv/2+1);
end


function QHL0 = QHL0_operator(fH, fL, params)
BHL = params.BHL;
dv  = params.dv;
v   = params.v;
v1  = params.v1;
v2  = params.v2;

[Dv2fH, Dv1fH] = gradient(fH, dv);
nL  = trapz(v, trapz(v, fL, 1), 2);
uL1 = trapz(v, trapz(v, v1 .* fL, 1), 2);
uL2 = trapz(v, trapz(v, v2 .* fL, 1), 2);

QHL0 = -2*pi * BHL * nL .* (uL1 .* Dv1fH + uL2 .* Dv2fH);
end


function QHL1 = QHL1_operator(fH, fL, params)
BHL = params.BHL;
dv  = params.dv;
v   = params.v;
v1  = params.v1;
v2  = params.v2;

[D2fH, D1fH]  = gradient(fH, dv);
[D12fH, D11fH] = gradient(D1fH, dv);
[D22fH]        = gradient(D2fH, dv);
laplacian_fH = D11fH + D22fH;

nL  = trapz(v, trapz(v, fL, 1), 2);
uL1 = trapz(v, trapz(v, v1 .* fL, 1), 2);
uL2 = trapz(v, trapz(v, v2 .* fL, 1), 2);
TL  = trapz(v, trapz(v, ((uL1-v1).^2 + (uL2-v2).^2) .* fL, 1), 2) / (2*nL);

S11 = trapz(v, trapz(v, v1.^2  .* fL, 1), 2);
S12 = trapz(v, trapz(v, v1.*v2 .* fL, 1), 2);
S22 = trapz(v, trapz(v, v2.^2  .* fL, 1), 2);

QHL1 = 2*pi*BHL * ((v1.*D1fH + v2.*D2fH).*nL + 2*fH.*nL) ...
     + pi*BHL * laplacian_fH .* (0.5*nL*(uL1^2+uL2^2) + nL*TL) ...
     + pi*BHL * (D11fH.*S11 + 2*D12fH.*S12 + D22fH.*S22);
end
