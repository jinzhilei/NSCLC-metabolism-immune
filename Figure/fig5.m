function fig5()
%FIG5  High- vs low-glucose mechanism analysis and knockout validation.
%
%   Reads ONLY:
%       Figure/fig5/data/panel_bands.dat
%       Figure/fig5/data/panel_markers.dat
%       Figure/fig5/data/endpoint_bars.dat
%
%   Trajectory aggregation and mean +/- SD statistics are precomputed by
%   4. G/export_g_data.m.
%   Output: Figure/picture/fig5.png

figDir = fileparts(mfilename('fullpath'));
addpath(figDir);
cfg = config_paths();

dataDir = fullfile(cfg.figureRoot, 'fig5', 'data');

B = read_dat(fullfile(dataDir, 'panel_bands.dat'));
M = read_dat(fullfile(dataDir, 'panel_markers.dat'));
E = read_dat(fullfile(dataDir, 'endpoint_bars.dat'));

word_size = 15;

%% ---------------------- Colours ----------------------
color  = Color_RdYlBu(100);
colors = {color(10,:), color(30,:), color(70,:), color(80,:), color(100,:)};

%% ---------------------- Figure ----------------------
figure('Color','w','Units','centimeters','Position',[2 2 30 20]);
tiledlayout(3, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

% ---------------- Panel A: Tumour Burden ----------------
ax1 = nexttile(1); hold(ax1, 'on'); box(ax1, 'on'); grid(ax1, 'on');
[t1, m1, s1] = band(B, 1, 1);
[t2, m2, s2] = band(B, 2, 1);
h1 = plot_band(t1, m1, s1, colors{1});
h2 = plot_band(t2, m2, s2, colors{2});

[md, mm] = marker(M, 1, 1);
plot(md, mm, 'h', 'Color', colors{1}, 'MarkerFaceColor', colors{1}, ...
    'MarkerSize', 15, 'LineStyle', 'none');
[md, mm] = marker(M, 2, 1);
plot(md, mm, 'd', 'Color', colors{2}, 'MarkerFaceColor', colors{2}, ...
    'MarkerSize', 10, 'LineStyle', 'none');

xline(15, 'k--', 'Treatment Starts', 'LabelVerticalAlignment', 'middle', 'FontSize', 8);
title('Tumour Burden'); ylabel('Cells');
legend([h1, h2], {'High G', 'Low G'}, 'Location', 'northwest');
set(ax1, 'FontName', 'Arial', 'FontSize', word_size, 'XLim', [0 35]);

% ---------------- Panel B: Effector T Cells ----------------
ax2 = nexttile(2); hold(ax2, 'on'); box(ax2, 'on'); grid(ax2, 'on');
[t1, m1, s1] = band(B, 1, 2);
[t2, m2, s2] = band(B, 2, 2);
plot_band(t1, m1, s1, colors{1});
plot_band(t2, m2, s2, colors{2});

[md, mm] = marker(M, 1, 2);
plot(md, mm, 'h', 'Color', colors{1}, 'MarkerFaceColor', colors{1}, ...
    'MarkerSize', 15, 'LineStyle', 'none');
[md, mm] = marker(M, 2, 2);
plot(md, mm, 'd', 'Color', colors{2}, 'MarkerFaceColor', colors{2}, ...
    'MarkerSize', 10, 'LineStyle', 'none');

title('Effector T Cells (T_h + T_c)'); ylabel('Cells');
xline(15, 'k--');
set(ax2, 'FontName', 'Arial', 'FontSize', word_size, 'XLim', [0 35]);

% ---------------- Panel C: O Phenotype ----------------
ax3 = nexttile(3); hold(ax3, 'on'); box(ax3, 'on'); grid(ax3, 'on');
[t1, m1, s1] = band(B, 1, 3);
[t2, m2, s2] = band(B, 2, 3);
plot_band(t1, m1, s1, colors{1});
plot_band(t2, m2, s2, colors{2});

[md, mm] = marker(M, 1, 3);
plot(md, mm, 'h', 'Color', colors{1}, 'MarkerFaceColor', colors{1}, ...
    'MarkerSize', 15, 'LineStyle', 'none');
[md, mm] = marker(M, 2, 3);
plot(md, mm, 'd', 'Color', colors{2}, 'MarkerFaceColor', colors{2}, ...
    'MarkerSize', 10, 'LineStyle', 'none');

title('Oxidative (O) Phenotype'); ylabel('Cells'); xlabel('Time (day)');
xline(15, 'k--');
set(ax3, 'FontName', 'Arial', 'FontSize', word_size, 'XLim', [0 35]);

% ---------------- Panel D: Q Phenotype ----------------
ax4 = nexttile(4); hold(ax4, 'on'); box(ax4, 'on'); grid(ax4, 'on');
[t1, m1, s1] = band(B, 1, 4);
[t2, m2, s2] = band(B, 2, 4);
plot_band(t1, m1, s1, colors{1});
plot_band(t2, m2, s2, colors{2});

[md, mm] = marker(M, 1, 4);
plot(md, mm, 'h', 'Color', colors{1}, 'MarkerFaceColor', colors{1}, ...
    'MarkerSize', 15, 'LineStyle', 'none');
[md, mm] = marker(M, 2, 4);
plot(md, mm, 'd', 'Color', colors{2}, 'MarkerFaceColor', colors{2}, ...
    'MarkerSize', 10, 'LineStyle', 'none');

title('Glycolytic (Q) Phenotype'); ylabel('Cells'); xlabel('Time (day)');
xline(15, 'k--');
set(ax4, 'FontName', 'Arial', 'FontSize', word_size, 'XLim', [0 35]);

% ---------------- Panel E: Knockout Validation ----------------
ax5 = nexttile([1 2]); hold(ax5, 'on'); box(ax5, 'on'); grid(ax5, 'on');

means = E(:, 2).';
errs  = E(:, 3).';

b = bar(ax5, means, 'FaceColor', 'flat', 'EdgeColor', 'k', ...
    'LineWidth', 1.2, 'BarWidth', 0.6);
b.CData = [colors{1}; colors{2}; colors{3}; colors{4}; colors{5}];
errorbar(ax5, 1:5, means, errs, 'k.', 'LineWidth', 1.2, 'CapSize', 8);

set(ax5, 'XTick', 1:5, 'XTickLabel', ...
    {'High G', 'Low G', 'LowG + NoImmuneG', 'LowG + NoQ2O', 'LowG + NoO-Lac'}, ...
    'XTickLabelRotation', 15, 'FontName', 'Arial', 'FontSize', word_size);
ylabel(ax5, 'Day-35 Tumour Burden (cells)');
title(ax5, 'Mechanistic Validation of Low-G Driven Tumour Escape');
ylim(ax5, [0, max(means)*1.5]);

% ---------------------- Save ----------------------

print('-dpng', '-r600', fullfile(figDir, 'picture/fig5.png'));

end

% =========================================================================
function [t, m, s] = band(B, scenario_id, variable_id)
rows = B(B(:, 1) == scenario_id & B(:, 2) == variable_id, :);
t = rows(:, 3);
m = rows(:, 4);
s = rows(:, 5);
end

% =========================================================================
function [day, m] = marker(M, scenario_id, variable_id)
rows = M(M(:, 1) == scenario_id & M(:, 2) == variable_id, :);
day = rows(:, 3);
m   = rows(:, 4);
end

% =========================================================================
function h = plot_band(t, m, s, color)
%PLOT_BAND  Mean curve with a mean +/- SD band (statistics precomputed).
fill([t; flipud(t)], [m + s; flipud(m - s)], color, 'FaceAlpha', 0.2, ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
h = plot(t, m, 'Color', color, 'LineWidth', 2.5);
end
