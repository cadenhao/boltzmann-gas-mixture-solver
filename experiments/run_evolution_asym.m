% RUN_EVOLUTION_ASYM  Long-time evolution study using the AE method.
%
%   Tracks macroscopic quantities (velocity and temperature) over time
%   to observe the epochal relaxation phenomenon.

clear; clc; close all;
setup_paths;

% === Configuration ===
eps_values = [0.1, 0.2];
Nv         = 480;
dt         = 0.5;
t_final    = 50;

results_asym = {};

for idx = 1:numel(eps_values)
    epsilon = eps_values(idx);
    params  = parameters(epsilon, Nv, dt, t_final);
    [fL_init, fH_init] = initial_conditions(params);

    [velocityL, velocityH, temperatureL, temperatureH, endtime] = ...
        solver_asym(fL_init, fH_init, params);

    result.velocityL    = velocityL;
    result.velocityH    = velocityH;
    result.temperatureL = temperatureL;
    result.temperatureH = temperatureH;
    result.dt       = dt;
    result.Nv       = Nv;
    result.epsilon  = epsilon;
    result.endtime  = endtime;
    result.method   = 'asym';

    results_asym{end+1} = result; %#ok<SAGROW>

    fprintf('  -> eps = %.2e done.\n', epsilon);
    save('results_evol_asym.mat', 'results_asym');
end

save('results_evol_asym.mat', 'results_asym');
fprintf('AE evolution study complete. Results saved to results_evol_asym.mat.\n');
