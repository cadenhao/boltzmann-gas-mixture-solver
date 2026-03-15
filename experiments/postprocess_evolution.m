% POSTPROCESS_EVOLUTION  Plot velocity and temperature evolution for both
%   the AE and SP methods side-by-side.
%
%   Loads results_evol_asym.mat and results_evol_spec.mat and generates
%   comparison figures showing the epochal relaxation of macroscopic
%   quantities.

close all;
setup_paths;
load('results_evol_asym.mat');
load('results_evol_spec.mat');

% === Configuration ===
eps_values = [0.1, 0.2];
t_final    = 10;
dt         = 0.5;

% --- Unpack results ---
velL_asym  = {};  velH_asym  = {};
tempL_asym = {};  tempH_asym = {};
tend_asym  = {};

velL_spec  = {};  velH_spec  = {};
tempL_spec = {};  tempH_spec = {};
tend_spec  = {};

for i = 1:numel(eps_values)
    for idx = 1:length(results_asym)
        r = results_asym{idx};
        if r.epsilon == eps_values(i)
            velL_asym{i}  = r.velocityL;    velH_asym{i}  = r.velocityH;
            tempL_asym{i} = r.temperatureL; tempH_asym{i} = r.temperatureH;
            tend_asym{i}  = r.endtime;
        end
    end
    for idx = 1:length(results_spec)
        r = results_spec{idx};
        if r.epsilon == eps_values(i)
            velL_spec{i}  = r.velocityL;    velH_spec{i}  = r.velocityH;
            tempL_spec{i} = r.temperatureL; tempH_spec{i} = r.temperatureH;
            tend_spec{i}  = r.endtime;
        end
    end
end

% === Plotting style ===
spec_style = '-';   spec_lw = 2.2;
asym_style = '--';  asym_lw = 2.2;

color_L_ref  = '#19AAB3';
color_H_ref  = '#CC6674';
color_L_asym = '#134D90';
color_H_asym = '#B51515';

% === Generate figures ===
timesteps = t_final / dt;
time = dt * (0:timesteps-1);

for i = 1:numel(eps_values)
    n_asym = min(timesteps, floor((tend_asym{i} - 1) / dt));
    n_spec = min(timesteps, floor((tend_spec{i} - 1) / dt));

    if tend_asym{i} >= t_final, n_asym = timesteps; end
    if tend_spec{i} >= t_final, n_spec = timesteps; end

    fig = figure('Position', [100, 100, 800, 300]);

    % --- Velocity subplot ---
    subplot(1, 2, 1);
    plot(time(1:n_spec), velL_spec{i}(1:n_spec), spec_style, ...
         'LineWidth', spec_lw, 'Color', color_L_ref); hold on;
    plot(time(1:n_spec), velH_spec{i}(1:n_spec), spec_style, ...
         'LineWidth', spec_lw, 'Color', color_H_ref);
    plot(time(1:n_asym), velL_asym{i}(1:n_asym), asym_style, ...
         'LineWidth', asym_lw, 'Color', color_L_asym);
    plot(time(1:n_asym), velH_asym{i}(1:n_asym), asym_style, ...
         'LineWidth', asym_lw, 'Color', color_H_asym);
    ylabel('$U_1$', 'Interpreter', 'latex', 'FontSize', 15);
    xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);
    grid on;
    legend({'\textbf{SP} $(L)$', '\textbf{SP} $(H)$', ...
            '\textbf{AE} $(L)$', '\textbf{AE} $(H)$'}, ...
        'Interpreter', 'latex', 'FontSize', 12, 'Location', 'best');

    % --- Temperature subplot ---
    subplot(1, 2, 2);
    plot(time(1:n_spec), tempL_spec{i}(1:n_spec), spec_style, ...
         'LineWidth', spec_lw, 'Color', color_L_ref); hold on;
    plot(time(1:n_spec), tempH_spec{i}(1:n_spec), spec_style, ...
         'LineWidth', spec_lw, 'Color', color_H_ref);
    plot(time(1:n_asym), tempL_asym{i}(1:n_asym), asym_style, ...
         'LineWidth', asym_lw, 'Color', color_L_asym);
    plot(time(1:n_asym), tempH_asym{i}(1:n_asym), asym_style, ...
         'LineWidth', asym_lw, 'Color', color_H_asym);
    ylabel('$T$', 'Interpreter', 'latex', 'FontSize', 15);
    xlabel('$t$', 'Interpreter', 'latex', 'FontSize', 15);
    grid on;
    legend({'\textbf{SP} $(L)$', '\textbf{SP} $(H)$', ...
            '\textbf{AE} $(L)$', '\textbf{AE} $(H)$'}, ...
        'Interpreter', 'latex', 'FontSize', 12, 'Location', 'best');
end
