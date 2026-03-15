% POSTPROCESS_SPEC  Post-process SP convergence study results.
%
%   Loads results_spec.mat, computes conservation law residuals and
%   grid-convergence errors, prints summary tables, and generates
%   convergence plots.

close all;
setup_paths;
load('results_spec.mat');

% === Parametric grid ===
eps_spec = [1, 0.5, 0.2, 0.1];
Nv_spec  = {
    [10, 20, 40, 80, 160],
    [20, 40, 80, 160, 320],
    [50, 100, 200, 400, 800],
    [50, 100, 200, 400, 800]
};

n_eps  = length(eps_spec);
n_Nv   = 5;

% --- Unpack results onto the parametric grid ---
fL_bundle   = cell(n_eps, n_Nv);
fH_bundle   = cell(n_eps, n_Nv);
QLH_bundle  = cell(n_eps, n_Nv);
QHL_bundle  = cell(n_eps, n_Nv);
gpu_time    = zeros(n_eps, n_Nv);
dt_bundle   = zeros(n_eps, n_Nv);
tf_bundle   = zeros(n_eps, n_Nv);

for i_eps = 1:n_eps
    for i_Nv = 1:n_Nv
        epsilon = eps_spec(i_eps);
        Nv = Nv_spec{i_eps}(i_Nv);
        for idx = 1:length(results)
            r = results{idx};
            if r.epsilon == epsilon && r.Nv == Nv && strcmp(r.method, 'spectral')
                fL_bundle{i_eps, i_Nv}  = r.fL;
                fH_bundle{i_eps, i_Nv}  = r.fH;
                QLH_bundle{i_eps, i_Nv} = r.QLH_spec;
                QHL_bundle{i_eps, i_Nv} = r.QHL_spec;
                gpu_time(i_eps, i_Nv)   = r.elapsedtime;
                dt_bundle(i_eps, i_Nv)  = r.dt;
                tf_bundle(i_eps, i_Nv)  = r.endtime;
            end
        end
    end
end

% =====================================================================
%  1. GPU Time Table
% =====================================================================
fprintf('\n--- GPU Times (SP Method) ---\n');
fprintf('%-10s %-8s %-14s\n', 'epsilon', 'Nv', 'Time (s)');
fprintf('-----------------------------------\n');
for i_eps = 1:n_eps
    for i_Nv = 1:n_Nv
        fprintf('%-10.0e %-8d %-14.3f\n', ...
            eps_spec(i_eps), Nv_spec{i_eps}(i_Nv), gpu_time(i_eps, i_Nv));
    end
end

% =====================================================================
%  2. Conservation Law Residuals
% =====================================================================
mass_LH  = zeros(n_eps, n_Nv);
mass_HL  = zeros(n_eps, n_Nv);
momentum = zeros(n_eps, n_Nv);
energy   = zeros(n_eps, n_Nv);

for i_eps = 1:n_eps
    for i_Nv = 1:n_Nv
        p = parameters(eps_spec(i_eps), Nv_spec{i_eps}(i_Nv), ...
                        dt_bundle(i_eps,i_Nv), tf_bundle(i_eps,i_Nv));
        v = p.v; v1 = p.v1; v2 = p.v2;
        QLH = QLH_bundle{i_eps, i_Nv};
        QHL = QHL_bundle{i_eps, i_Nv};

        I = @(f) trapz(v, trapz(v, f, 1), 2);

        mass_LH(i_eps, i_Nv)  = I(QLH);
        mass_HL(i_eps, i_Nv)  = I(QHL);
        momentum(i_eps, i_Nv) = I(v1 .* (QLH + QHL));
        energy(i_eps, i_Nv)   = I((v1.^2+v2.^2) .* (QLH + p.epsilon*QHL));
    end
end

fprintf('\n--- Conservation Residuals (SP Method, finest 3 grids) ---\n');
labels = {'Mass_LH', 'Mass_HL', 'Momentum', 'Energy'};
arrays = {mass_LH, mass_HL, momentum, energy};
for q = 1:length(labels)
    fprintf('%-12s', labels{q});
    for i_eps = 1:n_eps
        for i_Nv = n_Nv-2:n_Nv
            fprintf('\t%.1e', arrays{q}(i_eps, i_Nv));
        end
    end
    fprintf('\n');
end

% =====================================================================
%  3. Grid Convergence Errors
% =====================================================================
conv_L1_L = zeros(n_eps, n_Nv-1);  conv_L2_L = zeros(n_eps, n_Nv-1);
conv_L1_H = zeros(n_eps, n_Nv-1);  conv_L2_H = zeros(n_eps, n_Nv-1);

for i_eps = 1:n_eps
    for i_Nv = 2:n_Nv
        eps_val = eps_spec(i_eps);
        dt_val  = dt_bundle(i_eps, i_Nv);
        tf_val  = tf_bundle(i_eps, i_Nv);

        conv_L1_L(i_eps, i_Nv-1) = relative_error( ...
            fL_bundle{i_eps,i_Nv}, fL_bundle{i_eps,i_Nv-1}, 'L1', eps_val, dt_val, tf_val);
        conv_L2_L(i_eps, i_Nv-1) = relative_error( ...
            fL_bundle{i_eps,i_Nv}, fL_bundle{i_eps,i_Nv-1}, 'L2', eps_val, dt_val, tf_val);
        conv_L1_H(i_eps, i_Nv-1) = relative_error( ...
            fH_bundle{i_eps,i_Nv}, fH_bundle{i_eps,i_Nv-1}, 'L1', eps_val, dt_val, tf_val);
        conv_L2_H(i_eps, i_Nv-1) = relative_error( ...
            fH_bundle{i_eps,i_Nv}, fH_bundle{i_eps,i_Nv-1}, 'L2', eps_val, dt_val, tf_val);
    end
end

create_convergence_plots('Spectral', ...
    conv_L1_L, conv_L1_H, conv_L2_L, conv_L2_H, Nv_spec, eps_spec);

close all;
