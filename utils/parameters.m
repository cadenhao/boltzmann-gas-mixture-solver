function params = parameters(epsilon, Nv, dt, t_final)
% PARAMETERS  Initialize all model and discretization parameters.
%
%   params = parameters(epsilon, Nv, dt, t_final) returns a struct
%   containing physical constants, velocity grids (Cartesian, Fourier,
%   polar), and time-stepping parameters for the Boltzmann mixture solver.
%
%   Inputs:
%       epsilon - Square root of the mass ratio, sqrt(mL/mH).
%       Nv      - Number of velocity grid points per dimension.
%       dt      - Time step size.
%       t_final - Final simulation time.
%
%   Output:
%       params  - Struct with all discretization and model parameters.

% === Physical parameters ===
params.Nv      = Nv;
params.epsilon = epsilon;

params.mH = 1;
params.mL = epsilon^2 * params.mH;

params.nL = 1;
params.nH = 1;

% Collision kernel prefactors (Maxwell molecules)
params.lambdaLL = 1;
params.lambdaHH = 1;
params.lambdaLH = 1/2;
params.lambdaHL = 1/2;

params.BLL = 1/(4*pi) * params.lambdaLL;
params.BHH = 1/(4*pi) * params.lambdaHH;
params.BLH = 1/(4*pi) * params.lambdaLH;
params.BHL = 1/(4*pi) * params.lambdaHL;

% === Temporal discretization ===
params.dt        = dt;
params.t_start   = 0;
params.t_final   = t_final;
params.timesteps = ceil((params.t_final - params.t_start) / params.dt);
params.time      = params.dt .* (params.t_start : params.timesteps-1).';

% === Velocity discretization (Fourier spectral method) ===

% Mouhot-Pareschi spectral parameters (for intra-particle operators)
params.S1  = 7;
params.lambda = 2 / (1 + 3*sqrt(2));
params.Lv1 = params.S1 / params.lambda;
params.R1v = 2 * params.S1;
params.M1v = 14;

% Jaiswal-Alexeenko-Hu spectral parameters (for inter-particle operators)
params.S2  = 7;
params.Lv2 = (sqrt(2) + 3 + 2*epsilon) / 2 * params.S2;
params.R2v = (1 + epsilon) * params.S2;
params.M2v = 32;

% Velocity grid: [-Lv, Lv]^2 with Nv points per dimension
params.Lv = max([params.Lv1, params.Lv2]);
params.dv = 2 * params.Lv / Nv;
params.v  = params.dv * (-Nv/2 : Nv/2-1).';
[params.v1, params.v2] = ndgrid(params.dv * (-Nv/2 : Nv/2-1));

% Fourier frequency variables
params.k = pi / params.Lv * [0:Nv/2-1, -Nv/2:-1].';
[params.l1, params.l2] = ndgrid(pi / params.Lv * [0:Nv/2-1, -Nv/2:-1]);

% === Polar discretization (for AE method angular integrals) ===
params.rmax   = sqrt(2) * params.Lv;
params.Nr     = Nv / 2;
params.dr     = params.rmax / params.Nr;
params.r      = (params.dr/2 : params.dr : params.rmax - params.dr/2).';

params.Nsigma = Nv;
params.dsigma = 2*pi / params.Nsigma;
params.sigma  = linspace(0, 2*pi, params.Nsigma+1);
params.sigma  = params.sigma(1:end-1).';

[params.r_grid, params.sigma_grid] = ndgrid(params.r, params.sigma);

% Polar coordinates of each Cartesian grid point (for polar2cart)
params.radii = sqrt(params.v1.^2 + params.v2.^2);

params.angles = zeros(Nv, Nv);
velocity_ratio = params.v2 ./ params.v1;
valid = ~isnan(velocity_ratio);
params.angles(valid)       = atan(velocity_ratio(valid));
params.angles(Nv/2+1, Nv/2+1) = 0;

% Shift angles into [0, 2*pi) accounting for quadrant
params.angles = params.angles ...
    + [pi*ones(Nv/2, Nv); [2*pi*ones(Nv/2, Nv/2), zeros(Nv/2, Nv/2)]];

end
