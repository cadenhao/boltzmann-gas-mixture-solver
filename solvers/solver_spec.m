function [velocityL, velocityH, temperatureL, temperatureH, t] = ...
    solver_spec(fL_init, fH_init, params)
% SOLVER_SPEC  Time evolution solver using the Fourier spectral (SP) method,
%   tracking macroscopic quantities (velocity, temperature) over time.
%
%   This solver is designed for long-time simulations where the epochal
%   relaxation phenomenon is observed.  It records macroscopic moments at
%   each time step rather than storing the full distribution functions.
%   GPU acceleration is used for the spectral collision operators.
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
Nv        = params.Nv;
v         = params.v;
v1        = params.v1;
v2        = params.v2;

fprintf('SP evolution | eps = %.1e, Nv = %d, dt = %.1e | Progress: %3d%%', ...
    epsilon, Nv, dt, 0);

velocityL    = zeros(timesteps, 1);
velocityH    = zeros(timesteps, 1);
temperatureL = zeros(timesteps, 1);
temperatureH = zeros(timesteps, 1);

t = 0;

try
    g = gpuDevice;
    reset(g);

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
        [QLH_spec, QHL_spec] = spectral_operators_gpu(fL, fH, params);
        QLL = Boltzmann_gpu(fL, fL, params);
        QHH = Boltzmann_gpu(fH, fH, params);

        fL = fL + dt * (QLL + QLH_spec);
        fH = fH + epsilon * dt * (QHH + QHL_spec);

        if any(isnan(fL(:))) || any(isnan(fH(:)))
            warning('Solution diverged at step %d. Returning current state.', step);
            return;
        end

        t = t + dt;
        fprintf('\b\b\b\b%3.0f%%', step / timesteps * 100);
    end
catch ME
    fprintf('\nGPU error: %s\n', ME.message);
end
fprintf('\n');

g = gpuDevice;
reset(g);
end


% =========================================================================
%  Spectral inter-particle collision operators (GPU)
% =========================================================================

function [QLH_spec, QHL_spec] = spectral_operators_gpu(fL, fH, params)

Mv      = params.M2v;
Rv      = params.R2v;
Nv      = params.Nv;
epsilon = params.epsilon;
l1      = params.l1;
l2      = params.l2;
BLH     = params.BLH;
BHL     = params.BHL;
v1      = params.v1;
v2      = params.v2;
Lv      = params.Lv;

theta   = pi/Mv : 2*pi/Mv : 2*pi - pi/Mv;
w_theta = 2*pi / Mv;

[rho, w_rho] = legendrepts(Nv, 0, Rv);

divisor = Rv .* sqrt(l1.^2 + l2.^2);
bessel_int = zeros(Nv, Nv);
bessel_int(divisor == 0) = 0.5;
nz = (divisor ~= 0);
bessel_int(nz) = besselj(1, divisor(nz)) ./ divisor(nz);

fL_gpu  = gpuArray(fL);
fH_gpu  = gpuArray(fH);
v1_gpu  = gpuArray(v1);
v2_gpu  = gpuArray(v2);
l1_gpu  = gpuArray(l1);
l2_gpu  = gpuArray(l2);
rho_gpu = gpuArray(rho);
bessel_int_gpu  = gpuArray(bessel_int);
sqrt_l1_l2_gpu  = sqrt(l1_gpu.^2 + l2_gpu.^2);

% Custom Fourier transform of fH (accounts for epsilon scaling)
FfH_gpu = gpuArray.zeros(Nv, Nv);
for k1 = -Nv/2 : Nv/2-1
    for k2 = -Nv/2 : Nv/2-1
        FfH_gpu(k1+Nv/2+1, k2+Nv/2+1) = sum( ...
            fH_gpu .* exp(-1i * pi/Lv * (k1*(epsilon*v1_gpu + Lv) ...
                                        + k2*(epsilon*v2_gpu + Lv))), [1,2]);
    end
end
FfH_gpu = fftshift(FfH_gpu);

prefac = sqrt(1 + epsilon^2);
GLH_minus_gpu = 4*pi^2 * Rv^2 * BLH * prefac * bessel_int_gpu;
GHL_minus_gpu = 4*pi^2 * Rv^2 * BHL * prefac / epsilon * bessel_int_gpu;

QLH_gain_gpu = gpuArray.zeros(Nv, Nv);
QHL_gain_gpu = gpuArray.zeros(Nv, Nv);

for ti = 1:numel(theta)
    cos_t = cos(theta(ti));
    sin_t = sin(theta(ti));
    proj = l1_gpu * cos_t + l2_gpu * sin_t;

    for ri = 1:numel(rho_gpu)
        rho_val = rho_gpu(ri);
        weight  = w_rho(ri) * w_theta * rho_val;

        alphaLH  = exp( 1i * rho_val/(1+epsilon^2) .* proj);
        alphaLH_ = exp(-1i * rho_val*epsilon^2/(1+epsilon^2) .* proj);

        QLH_gain_gpu = QLH_gain_gpu + weight .* ...
            besselj(0, rho_val/(1+epsilon^2) .* sqrt_l1_l2_gpu) .* ...
            fft2(ifft2(alphaLH .* fft2(fL_gpu)) .* ifft2(alphaLH_ .* FfH_gpu));

        alphaHL  = exp( 1i * rho_val*epsilon^2/(1+epsilon^2) .* proj);
        alphaHL_ = exp(-1i * rho_val/(1+epsilon^2) .* proj);

        QHL_gain_gpu = QHL_gain_gpu + ...
            2*pi*BHL*prefac/epsilon * weight .* ...
            besselj(0, rho_val*epsilon^2/(1+epsilon^2) .* sqrt_l1_l2_gpu) .* ...
            fft2(ifft2(alphaHL .* FfH_gpu) .* ifft2(alphaHL_ .* fft2(fL_gpu)));
    end
end

QLH_gain_gpu = 2*pi * BLH * prefac .* ifft2(QLH_gain_gpu);
QLH_loss_gpu = fL_gpu .* ifft2(FfH_gpu .* GLH_minus_gpu);
QLH_spec = gather(real(QLH_gain_gpu - QLH_loss_gpu));

QHL_loss_gpu = fft2(ifft2(FfH_gpu) .* ifft2(fft2(fL_gpu) .* GHL_minus_gpu));
QHL_freq_gpu = QHL_gain_gpu - QHL_loss_gpu;

QHL_ift_gpu = gpuArray.zeros(Nv, Nv);
for iv1 = -Nv/2 : Nv/2-1
    for iv2 = -Nv/2 : Nv/2-1
        QHL_ift_gpu(iv1+Nv/2+1, iv2+Nv/2+1) = ...
            epsilon^2 / Nv^2 * sum(QHL_freq_gpu .* exp(1i * ( ...
                l1_gpu .* (epsilon * 2*Lv/Nv * iv1 + Lv) + ...
                l2_gpu .* (epsilon * 2*Lv/Nv * iv2 + Lv))), [1,2]);
    end
end
QHL_spec = gather(real(QHL_ift_gpu));
end
