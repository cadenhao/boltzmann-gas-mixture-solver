% RUN_CONVERGENCE_ASYM  Convergence study for the Asymptotic-Expansion (AE) method.
%
%   Runs the AE method across a grid of (epsilon, Nv) values and saves
%   the final distribution functions and operator values for post-processing.
%   Results are saved incrementally to results_asym.mat.

clear; clc; close all;
setup_paths;

% === Parametric study configuration ===
eps_values = [0.2, 0.1, 0.03, 0.01];
Nv_values  = [30, 60, 120, 240, 480];
t_final    = 0.5;
dt         = 0.01;

num_cases = numel(eps_values) * numel(Nv_values);
results   = cell(1, num_cases);

% === Run all cases ===
for idx = 1:num_cases
    [i_eps, i_Nv] = ind2sub([numel(eps_values), numel(Nv_values)], idx);
    epsilon = eps_values(i_eps);
    Nv      = Nv_values(i_Nv);

    params = parameters(epsilon, Nv, dt, t_final);
    [fL_init, fH_init] = initial_conditions(params);

    tic;
    [fL, fH, t, QLH_asym, QHL_asym, QLH0, QLH1, QLH2, QHL0, QHL1] = ...
        asymptotic_operator_method(fL_init, fH_init, params);
    elapsed = toc;

    result.fL      = fL;
    result.fH      = fH;
    result.QLH0    = QLH0;
    result.QLH1    = QLH1;
    result.QLH2    = QLH2;
    result.QHL0    = QHL0;
    result.QHL1    = QHL1;
    result.endtime = t;
    result.elapsedtime = elapsed;
    result.Nv      = Nv;
    result.epsilon = epsilon;
    result.method  = 'AO';
    result.dt      = dt;

    results{idx} = result;

    fprintf('  -> eps = %.2e, Nv = %d done in %.1f s.\n', epsilon, Nv, elapsed);
    save('results_asym.mat', 'results');
end

save('results_asym.mat', 'results');
fprintf('AE convergence study complete. Results saved to results_asym.mat.\n');
