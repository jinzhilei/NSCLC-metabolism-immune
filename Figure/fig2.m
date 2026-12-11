function fig2()
%FIG2  PRCC bar chart and scatter panels for the tumour output.
%
%   Reads ONLY:
%       Figure/fig2/data/prcc_bars.dat
%       Figure/fig2/data/prcc_scatter.dat
%
%   Sorting and linear trend lines are precomputed by
%   2. Model_sensitivity/export_prcc_data.m.
%   Output: Figure/picture/fig2.png

figDir = fileparts(mfilename('fullpath'));
addpath(figDir);
cfg = config_paths();

dataDir = fullfile(cfg.figureRoot, 'fig2', 'data');

B = read_dat(fullfile(dataDir, 'prcc_bars.dat'));
prcc_sorted  = B(:, 3);
param_sorted = B(:, 2);
nParams      = numel(prcc_sorted);

S = read_dat(fullfile(dataDir, 'prcc_scatter.dat'));

word_size = 10;
output_label = 'Tumor cells';

%% TeX labels in the original parameter order (parameter_basis fields)
tex_labels = {
    '$$K_{I_2}$$', '$$K_{T_hI_{10}}$$', '$$K_{T_cI_{10}}$$', '$$K_{I_{12}}$$', ...
    '$$K_{T_hT_{\beta}}$$', '$$K_{T_cT_{\beta}}$$', '$$K_C$$', '$$K_{T_{\beta}}$$', ...
    '$$K_{T_rI_{\gamma}}$$', '$$K_{PL}$$', ...
    '$$\beta_O$$', '$$\beta_Q$$', '$$C_M$$', '$$\rho_{QO}$$', '$$\rho_{OQ}$$', ...
    '$$\eta_O$$', '$$\eta_Q$$', '$$G_{min}$$', '$$E^{*}$$', ...
    '$$\lambda_{DC}$$', '$$D_0$$', '$$d_D$$', '$$T_{N4}$$', '$$K_D$$', '$$\kappa_{T_h}$$', ...
    '$$\beta_{T_hI_2}$$', '$$K_{T_hG}$$', '$$d_{T_h}$$', '$$\kappa_{T_r}$$', ...
    '$$K_{T_rE}$$', '$$d_{T_r}$$', '$$T_{N8}$$', ...
    '$$\kappa_{T_c}$$', '$$\beta_{T_cI_2}$$', '$$K_{T_cG}$$', '$$K_{T_cE}$$', '$$d_{T_c}$$', ...
    '$$\theta_G$$', '$$\theta_E$$', '$$\mu_O$$', '$$\mu_G$$', '$$\mu_{T_h}$$', ...
    '$$\mu_{T_c}$$', '$$\alpha_G$$', '$$\alpha_E$$', '$$K_G$$', '$$K_{G_1}$$', ...
    '$$K_{C_1}$$', '$$\mu_E$$', '$$\mu_{T_r}$$', '$$K_E$$', '$$d_G$$', '$$d_E$$', ...
    '$$\alpha_{PL}$$', '$$\rho_P$$', '$$\rho_L$$', '$$\varepsilon$$', ...
    '$$\delta_{I_2T_h}$$', '$$\delta_{I_{10}T_r}$$', '$$\delta_{I_{10}C}$$', ...
    '$$\delta_{I_{12}D}$$', '$$\delta_{T_{\beta}C}$$', '$$\delta_{T_{\beta}T_r}$$', ...
    '$$\delta_{I_{\gamma}T_h}$$', '$$\delta_{I_{\gamma}T_c}$$', ...
    '$$d_{I_2}$$', '$$d_{I_{10}}$$', '$$d_{I_{12}}$$', '$$d_{T_{\beta}}$$', '$$d_{I_{\gamma}}$$'
    }';

if numel(tex_labels) ~= nParams
    error('fig2:labelMismatch', ...
        'tex_labels has %d entries but PRCC has %d parameters.', ...
        numel(tex_labels), nParams);
end

picture_width  = 40;
% The original 100 cm height was clamped to ~30 cm by the screen; 30 cm
% preserves the original panel aspect in headless export.
picture_height = 30;
line_width     = 3;
marker_size    = 50;

pos_color = [0.20 0.48 0.58];
neg_color = [0.82 0.39 0.28];

figure('Color', 'w');
y_min = min(S(:, 4));
y_max = max(S(:, 4));

%% Left: sorted PRCC bar chart
subplot(1, 3, 1);
bar_colors = repmat(pos_color, nParams, 1);
bar_colors(prcc_sorted < 0, :) = ...
    repmat(neg_color, sum(prcc_sorted < 0), 1);

hb = barh(prcc_sorted, 'FaceColor', 'flat');
hb.CData = bar_colors;
xline(0, 'k-', 'LineWidth', 0.5);

yticks(1:nParams);
title(output_label);
box on; grid on;
ax_bar = gca;
ax_bar.TickLabelInterpreter = 'latex';
ax_bar.YTickLabel = tex_labels(param_sorted);
ax_bar.LineWidth  = 1;
ax_bar.FontSize   = 9;
ax_bar.FontName   = 'Arial';
set(ax_bar, 'YDir', 'reverse');
xlabel('Partial rank correlation coefficient');
set(gca, 'FontName', 'Arial', 'FontSize', word_size);

%% Right: scatter panels for the first four and last four ranked parameters
pos_list  = [2 3 5 6 8 9 11 12];
which_idx = [1 2 3 4 nParams-3 nParams-2 nParams-1 nParams];

for k = 1:8
    rows = S(S(:, 1) == k, :);
    idx  = rows(1, 2);

    subplot(4, 3, pos_list(k));
    scatter(rows(:, 3), rows(:, 4), marker_size, '.', ...
        'MarkerEdgeColor', bar_colors(which_idx(k), :));
    hold on
    plot(rows(:, 3), rows(:, 5), ...
        'Color', bar_colors(which_idx(k), :), 'LineWidth', line_width);
box on; grid on;
    xlabel(tex_labels{idx}, 'Interpreter', 'latex');
    xlim([min(rows(:, 3)), max(rows(:, 3))]);
    ylim([y_min, y_max]);
    set(gca, 'FontName', 'Arial', 'FontSize', word_size);
end

%% Save figure
set(gcf, 'Units', 'centimeters', ...
    'Position', [1, 1, picture_width, picture_height]);
print('-dpng', '-r600', fullfile(figDir, 'picture/fig2.png'));

end
