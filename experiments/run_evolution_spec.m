% RUN_EVOLUTION_SPEC  Long-time evolution study using the SP method.
%
%   Tracks macroscopic quantities (velocity and temperature) over time
%   to observe the epochal relaxation phenomenon.  Serves as a reference
%   solution against which the AE method results are compared.

clear; clc; close all;
setup_paths;

% === Configuration ===
eps_values = [0.1, 0.2];
Nv         = 800;
dt         = 0.5;
t_final    = 50;

results_spec = {};

for idx = 1:numel(eps_values)
    epsilon = eps_values(idx);
    params  = parameters(epsilon, Nv, dt, t_final);
    [fL_init, fH_init] = initial_conditions(params);

    [velocityL, velocityH, temperatureL, temperatureH, endtime] = ...
        solver_spec(fL_init, fH_init, params);

    result.velocityL    = velocityL;
    result.velocityH    = velocityH;
    result.temperatureL = temperatureL;
    result.temperatureH = temperatureH;
    result.dt       = dt;
    result.Nv       = Nv;
    result.epsilon  = epsilon;
    result.endtime  = endtime;
    result.method   = 'spec';

    results_spec{end+1} = result; %#ok<SAGROW>

    fprintf('  -> eps = %.2e done.\n', epsilon);
    save('results_evol_spec.mat', 'results_spec');
end

save('results_evol_spec.mat', 'results_spec');
fprintf('SP evolution study complete. Results saved to results_evol_spec.mat.\n');
