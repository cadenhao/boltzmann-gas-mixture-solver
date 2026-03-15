function create_convergence_plots(method_name, ...
    conv_err_L_1, conv_err_H_1, conv_err_L_2, conv_err_H_2, ...
    Nv_vals, eps_vals)
% CREATE_CONVERGENCE_PLOTS  Generate log-log convergence plots with
%   annotated convergence rates for each epsilon value.
%
%   Inputs:
%       method_name   - 'Asymptotic Operator' or 'Spectral'.
%       conv_err_*    - n_eps x (n_Nv-1) error arrays (L1/L2, light/heavy).
%       Nv_vals       - Vector (AE) or cell array (SP) of Nv values.
%       eps_vals      - Vector of epsilon values.

color_L = '#134D90';
color_H = '#B51515';

for i_eps = 1:numel(eps_vals)
    epsilon = eps_vals(i_eps);

    if strcmp(method_name, 'Asymptotic Operator')
        Nv = Nv_vals;
    else
        Nv = Nv_vals{i_eps};
    end

    figure('Position', [100, 100, 400, 300]);

    loglog(Nv(2:end), conv_err_L_2(i_eps, :), '-o', ...
        'Color', color_L, 'LineWidth', 2); hold on;
    loglog(Nv(2:end), conv_err_H_2(i_eps, :), '-s', ...
        'Color', color_H, 'LineWidth', 2);

    % Annotate convergence rates for fL
    annotate_rates(conv_err_L_2(i_eps, :), Nv(2:end), color_L, 0.8);

    % Annotate convergence rates for fH
    annotate_rates(conv_err_H_2(i_eps, :), Nv(2:end), color_H, 1.2);

    ylabel('$\log (e_{N_v} (f))$', 'Interpreter', 'latex', 'FontSize', 15);
    xlabel('$N_v$', 'Interpreter', 'latex', 'FontSize', 15);
    grid on;
    legend({'$f^L$', '$f^H$'}, 'Interpreter', 'latex', ...
        'FontSize', 12, 'Location', 'southwest');

    ax = gca;
    x_vals = Nv(2:end);
    ticks  = round(linspace(1, length(x_vals), 4));
    set(ax, 'XTick', x_vals(ticks));

    % Save figure
    if ~exist('figures', 'dir'), mkdir('figures'); end

    if strcmp(method_name, 'Asymptotic Operator')
        prefix = 'AE';
    else
        prefix = 'SP';
    end
    eps_str = sprintf('%.0e', epsilon);
    eps_str = strrep(eps_str, '-0', '-');
    filename = fullfile('figures', [prefix '_' eps_str '.eps']);
    print(gcf, filename, '-depsc', '-painters');
end
end


function annotate_rates(errors, Nv, color, y_scale)
% Place convergence rate text annotations between consecutive data points.
for i = 1:length(errors)-1
    rate = -log(errors(i+1) / errors(i)) / log(Nv(i+1) / Nv(i));
    x_pos = sqrt(Nv(i) * Nv(i+1));
    y_pos = sqrt(errors(i) * errors(i+1)) * y_scale;
    text(x_pos, y_pos, sprintf('%.1f', rate), 'Color', color, ...
        'FontSize', 9, 'HorizontalAlignment', 'center');
end
end
