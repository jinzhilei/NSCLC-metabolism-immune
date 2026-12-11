function fig6()
%FIG6  Treatment-timing and dose-response maps for the virtual cohort.
%
%   Reads ONLY:
%       Figure/fig6/data/drug_timing_grid.dat
%       Figure/fig6/data/dose_response_grid.dat
%
%   The long tables are reshaped and transposed back to the 7x7 and 21x21
%   grids (format conversion only).  SOC normalization, HSA synergy and all
%   relative values are precomputed by
%   5. Drug/1. Time/export_timing_data.m and
%   5. Drug/2. A/export_dose_data.m.
%   Output: Figure/picture/fig6.png

figDir = fileparts(mfilename('fullpath'));
addpath(figDir);
cfg = config_paths();

dataDir = fullfile(cfg.figureRoot, 'fig6', 'data');
G = read_dat(fullfile(dataDir, 'drug_timing_grid.dat'));

n = 7;
Tumor_1 = reshape(G(:, 3), n, n).';
O_1     = reshape(G(:, 4), n, n).';
Q_1     = reshape(G(:, 5), n, n).';

font_size = 14;
fig_width = 60;
fig_height = 18;

cmin = -0.3;
cmax = 1.3;

xvalues = 9:2:21;
yvalues = 9:2:21;

figure(1);
clf;

subplot(2, 4, 2);
pcolor(xvalues, yvalues, Tumor_1);
shading interp;
hold on;
[c, h] = contour(xvalues, yvalues, Tumor_1, [0 0], 'k-', 'LineWidth', 2);
clabel(c, h, 'LabelSpacing', 300, 'FontSize', font_size, 'Color', 'k');
colormap(Color_RdYlBu(256));
cb = colorbar;
cb.Ticks = [0 0.5 1];
xticks(9:2:21);
yticks(9:2:21);
clim([cmin, cmax]);
xlabel('First pembrolizumab dose (day)');
ylabel('First oxamate dose (day)');
title('Tumor');
set(gca, 'FontName', 'Arial', 'FontSize', font_size);

subplot(2, 4, 3);
pcolor(xvalues, yvalues, O_1);
shading interp;
hold on;
[c, h] = contour(xvalues, yvalues, O_1, [0 0], 'k-', 'LineWidth', 2);
clabel(c, h, 'LabelSpacing', 300, 'FontSize', font_size, 'Color', 'k');
colormap(Color_RdYlBu(256));
cb = colorbar;
cb.Ticks = [0 0.5 1];
xticks(9:2:21);
yticks(9:2:21);
clim([cmin, cmax]);
ylabel('First oxamate dose (day)');
xlabel('First pembrolizumab dose (day)');
title('O');
set(gca, 'FontName', 'Arial', 'FontSize', font_size);

subplot(2, 4, 4);
pcolor(xvalues, yvalues, Q_1);
shading interp;
hold on;
[c, h] = contour(xvalues, yvalues, Q_1, [0 0], 'k-', 'LineWidth', 2);
clabel(c, h, 'LabelSpacing', 300, 'FontSize', font_size, 'Color', 'k');
colormap(Color_RdYlBu(256));
cb = colorbar;
cb.Ticks = [0 0.5 1];
xticks(9:2:21);
yticks(9:2:21);
clim([cmin, cmax]);
xlabel('First pembrolizumab dose (day)');
title('Q');
set(gca, 'FontName', 'Arial', 'FontSize', font_size);

figDir = fileparts(mfilename('fullpath'));
addpath(figDir);
cfg = config_paths();

dataDir = fullfile(cfg.figureRoot, 'fig6', 'data');
G = read_dat(fullfile(dataDir, 'dose_response_grid.dat'));

n = 21;
Tumor_soc = reshape(G(:, 3), n, n).';
O_soc     = reshape(G(:, 4), n, n).';
Q_soc     = reshape(G(:, 5), n, n).';
S_hsa     = reshape(G(:, 6), n, n).';

xvalues = (0:0.1:2) * 200;
yvalues = (0:0.1:2) * 6000;

% HSA synergy
subplot(2,4,5)
contourf(xvalues, yvalues, S_hsa, 15, 'LineColor', 'none');
colormap(Color_RdYlBu(256)); colorbar;
clim([0, max(S_hsa(:))]);  ylabel('Oxamate (\mug)');
title('HSA');
xlabel('Pembrolizumab (\mug)');
set(gca, 'FontName', 'Arial', 'FontSize', font_size);

% Tumour
subplot(2, 4, 6);
pcolor(xvalues, yvalues, Tumor_soc); shading interp;
hold on; contour(xvalues, yvalues, Tumor_soc, [0 0], 'b:', 'LineWidth', 1);
colormap(Color_RdYlBu(256)); colorbar;
clim([-2, 3]); title('R_{cr} (Tumor)');
xlabel('Pembrolizumab (\mug)');
set(gca, 'FontName', 'Arial', 'FontSize', font_size);

% O phenotype
subplot(2, 4, 7);
pcolor(xvalues, yvalues, O_soc); shading interp;
hold on; contour(xvalues, yvalues, O_soc, [0 0], 'b:', 'LineWidth', 1);
colormap(Color_RdYlBu(256)); colorbar;
clim([-2, 3]);
xlabel('Pembrolizumab (\mug)');
ylabel('Oxamate (\mug)');title('R_{cr} (O)');
set(gca, 'FontName', 'Arial', 'FontSize', font_size);

% Q phenotype
subplot(2, 4, 8);
pcolor(xvalues, yvalues, Q_soc); shading interp;
hold on; contour(xvalues, yvalues, Q_soc, [0 0], 'b:', 'LineWidth', 1);
colormap(Color_RdYlBu(256)); colorbar;
clim([-2, 3]);
xlabel('Pembrolizumab (\mug)');title('R_{cr} (Q)');
set(gca, 'FontName', 'Arial', 'FontSize', font_size);


set(gcf, 'Units', 'centimeters', ...
    'Position', [2, 2, fig_width, fig_height]);

print('-dpng', '-r600', fullfile(figDir, 'picture/fig6.png'));

end
