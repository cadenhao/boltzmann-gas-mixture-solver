% POSTPROCESS_ASYM  Post-process AE convergence study results.
%
%   Loads results_asym.mat, computes conservation law residuals and
%   grid-convergence errors, prints summary tables, and generates
%   convergence plots.

close all;
setup_paths;
load('results_asym.mat');

% === Parametric grid ===
eps_asym = [0.2, 0.1, 3e-2, 1e-2];
Nv_asym  = [30, 60, 120, 240, 480];

n_eps = length(eps_asym);
n_Nv  = length(Nv_asym);

% --- Unpack results onto the parametric grid ---
fL_bundle   = cell(n_eps, n_Nv);
fH_bundle   = cell(n_eps, n_Nv);
QLH0_bundle = cell(n_eps, n_Nv);
QLH1_bundle = cell(n_eps, n_Nv);
QLH2_bundle = cell(n_eps, n_Nv);
QHL0_bundle = cell(n_eps, n_Nv);
QHL1_bundle = cell(n_eps, n_Nv);
cpu_time    = zeros(n_eps, n_Nv);
dt_bundle   = zeros(n_eps, n_Nv);
tf_bundle   = zeros(n_eps, n_Nv);

for i_eps = 1:n_eps
    for i_Nv = 1:n_Nv
        for idx = 1:length(results)
            r = results{idx};
            if r.epsilon == eps_asym(i_eps) && r.Nv == Nv_asym(i_Nv) ...
                    && strcmp(r.method, 'AO') && r.dt == 0.01
                fL_bundle{i_eps, i_Nv}   = r.fL;
                fH_bundle{i_eps, i_Nv}   = r.fH;
                QLH0_bundle{i_eps, i_Nv} = r.QLH0;
                QLH1_bundle{i_eps, i_Nv} = r.QLH1;
                QLH2_bundle{i_eps, i_Nv} = r.QLH2;
                QHL0_bundle{i_eps, i_Nv} = r.QHL0;
                QHL1_bundle{i_eps, i_Nv} = r.QHL1;
                cpu_time(i_eps, i_Nv)    = r.elapsedtime;
                dt_bundle(i_eps, i_Nv)   = r.dt;
                tf_bundle(i_eps, i_Nv)   = r.endtime;
            end
        end
    end
end

% =====================================================================
%  1. CPU Time Table
% =====================================================================
fprintf('\n--- CPU Times (AE Method) ---\n');
fprintf('%-10s %-8s %-14s\n', 'epsilon', 'Nv', 'CPU Time (s)');
fprintf('-----------------------------------\n');
for i_eps = 1:n_eps
    for i_Nv = 1:n_Nv
        fprintf('%-10.0e %-8d %-14.3f\n', ...
            eps_asym(i_eps), Nv_asym(i_Nv), cpu_time(i_eps, i_Nv));
    end
end

% =====================================================================
%  2. Conservation Law Residuals
% =====================================================================
mass_LH0 = zeros(n_eps, n_Nv);  mass_LH1 = zeros(n_eps, n_Nv);
mass_LH2 = zeros(n_eps, n_Nv);  mass_HL0 = zeros(n_eps, n_Nv);
mass_HL1 = zeros(n_eps, n_Nv);
mom_0    = zeros(n_eps, n_Nv);   mom_1    = zeros(n_eps, n_Nv);
en_0     = zeros(n_eps, n_Nv);   en_1     = zeros(n_eps, n_Nv);
en_2     = zeros(n_eps, n_Nv);

for i_eps = 1:n_eps
    for i_Nv = 1:n_Nv
        p = parameters(eps_asym(i_eps), Nv_asym(i_Nv), ...
                        dt_bundle(i_eps,i_Nv), tf_bundle(i_eps,i_Nv));
        v = p.v; v1 = p.v1; v2 = p.v2;
        Q0L = QLH0_bundle{i_eps,i_Nv}; Q1L = QLH1_bundle{i_eps,i_Nv};
        Q2L = QLH2_bundle{i_eps,i_Nv}; Q0H = QHL0_bundle{i_eps,i_Nv};
        Q1H = QHL1_bundle{i_eps,i_Nv};

        I = @(f) trapz(v, trapz(v, f, 1), 2);

        mass_LH0(i_eps,i_Nv) = I(Q0L);
        mass_LH1(i_eps,i_Nv) = I(Q1L);
        mass_LH2(i_eps,i_Nv) = I(Q2L);
        mass_HL0(i_eps,i_Nv) = I(Q0H);
        mass_HL1(i_eps,i_Nv) = I(Q1H);
        mom_0(i_eps,i_Nv)    = I(v1.*(Q0L + Q0H));
        mom_1(i_eps,i_Nv)    = I(v1.*(Q1L + Q1H));
        en_0(i_eps,i_Nv)     = I((v1.^2+v2.^2).*Q0L);
        en_1(i_eps,i_Nv)     = I((v1.^2+v2.^2).*(Q1L+Q0H));
        en_2(i_eps,i_Nv)     = I((v1.^2+v2.^2).*(Q2L+Q1H));
    end
end

fprintf('\n--- Conservation Residuals (AE Method, finest 3 grids) ---\n');
labels = {'Mass_LH0','Mass_LH1','Mass_LH2','Mass_HL0','Mass_HL1', ...
           'Momentum_0','Momentum_1','Energy_0','Energy_1','Energy_2'};
arrays = {mass_LH0, mass_LH1, mass_LH2, mass_HL0, mass_HL1, ...
           mom_0, mom_1, en_0, en_1, en_2};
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
        eps_val = eps_asym(i_eps);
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

create_convergence_plots('Asymptotic Operator', ...
    conv_L1_L, conv_L1_H, conv_L2_L, conv_L2_H, Nv_asym, eps_asym);

close all;
