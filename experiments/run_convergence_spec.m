% RUN_CONVERGENCE_SPEC  Convergence study for the Fourier Spectral (SP) method.
%
%   Runs the SP method across a grid of (epsilon, Nv) values and saves
%   the final distribution functions and operator values for post-processing.
%   The Nv grids vary per epsilon to handle the increasing velocity domain.
%   Results are saved incrementally to results_spec.mat.

clear; clc; close all;
setup_paths;

% === Parametric study configuration ===
eps_values    = [1, 0.5, 0.2, 0.1];
Nv_per_eps    = {
    [10, 20, 40, 80, 160],
    [20, 40, 80, 160, 320],
    [50, 100, 200, 400, 800],
    [50, 100, 200, 400, 800]
};
dt      = 0.01;
t_final = 0.5;

% Flatten parameter combinations
case_combo = {};
for i = 1:length(eps_values)
    for j = 1:length(Nv_per_eps{i})
        case_combo{end+1} = [eps_values(i), Nv_per_eps{i}(j)]; %#ok<SAGROW>
    end
end

num_cases = length(case_combo);
results   = cell(1, num_cases);

% === Run all cases ===
for idx = 1:num_cases
    epsilon = case_combo{idx}(1);
    Nv      = case_combo{idx}(2);

    params = parameters(epsilon, Nv, dt, t_final);
    [fL_init, fH_init] = initial_conditions(params);

    [fL, fH, t, QLH_spec, QHL_spec, elapsed] = ...
        spectral_method(fL_init, fH_init, params);

    result.fL       = fL;
    result.fH       = fH;
    result.QLH_spec = QLH_spec;
    result.QHL_spec = QHL_spec;
    result.endtime  = t;
    result.elapsedtime = elapsed;
    result.Nv       = Nv;
    result.epsilon  = epsilon;
    result.method   = 'spectral';
    result.dt       = dt;

    results{idx} = result;

    fprintf('  -> eps = %.2e, Nv = %d done in %.1f s.\n', epsilon, Nv, elapsed);
    save('results_spec.mat', 'results');
end

save('results_spec.mat', 'results');
fprintf('SP convergence study complete. Results saved to results_spec.mat.\n');
