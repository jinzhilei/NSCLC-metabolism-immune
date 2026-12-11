function fig3()
%FIG3  O/Q tumour phenotypes, Q share of burden, and relative survival.
%
%   Reads ONLY:
%       Figure/fig3/data/phenotype_OQ.dat
%       Figure/fig3/data/relative_survival.dat
%
%   Ratios and relative-survival curves are precomputed by
%   1. basic/src/export_fit_data.m; they are not recalculated here.
%   Output: Figure/picture/fig3.png

figDir = fileparts(mfilename('fullpath'));
addpath(figDir);
cfg = config_paths();

dataDir = fullfile(cfg.figureRoot, 'fig3', 'data');

P = read_dat(fullfile(dataDir, 'phenotype_OQ.dat'));
t       = P(:, 1).';
O       = P(:, 2:5).';
Q       = P(:, 6:9).';
Q_ratio = P(:, 10:13).';

R = read_dat(fullfile(dataDir, 'relative_survival.dat'));
O_rel = R(:, 2:4).';
Q_rel = R(:, 5:7).';

picture_width = 22;
picture_hight = 16;
colors = Color_RdYlBu(4);

T_names = {'Control', 'Oxamate', 'Pembrolizumab', 'Combination'};

% 2x2 layout
figure(1);
clf;

%% ---------------- Panel A: absolute O count ----------------
subplot(2,2,1)
for i = 1:4
    plot(t, O(i,:), '-', 'Color', colors(i,:), 'LineWidth', 3);
    hold on;
end
box on;grid on;
xlim([0,35]);
ylim([0,3e8]);
ylimits = ylim;
patch([15 28 28 15], [ylimits(1) ylimits(1) ylimits(2) ylimits(2)], ...
    'k', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
xlabel('Time (day)');
ylabel('O (cell)');
legend(T_names, 'Location', 'northwest', 'Box', 'off');
set(gca,'FontName', 'Arial', 'FontSize', 16);

%% ---------------- Panel B: absolute Q count ----------------
subplot(2,2,2)
for i = 1:4
    plot(t, Q(i,:), '-', 'Color', colors(i,:), 'LineWidth', 3);
    hold on;
end
box on;grid on;
xlim([0,35]);
ylimits = ylim;
patch([15 28 28 15], [ylimits(1) ylimits(1) ylimits(2) ylimits(2)], ...
    'k', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
xlabel('Time (day)');
ylabel('Q (cell)');
set(gca,'FontName', 'Arial', 'FontSize', 16);

%% ---------------- Panel C: Q/(O+Q) ratio (zoom) ----------------
subplot(2,2,3)
for i = 1:4
    plot(t, Q_ratio(i,:), '-', 'Color', colors(i,:), 'LineWidth', 3);
    hold on;
end
box on;grid on;
xlim([0,35]);
ylimits = ylim;
patch([15 28 28 15], [ylimits(1) ylimits(1) ylimits(2) ylimits(2)], ...
    'k', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
xlabel( 'Time (day)');
ylabel( 'Q/(O+Q)');
set(gca,'FontName', 'Arial', 'FontSize', 16);

%% ---------------- Panel D: relative survival (O vs Q) ----------------
subplot(2,2,4)

% O phenotype (solid lines)
for i = 1:3
    plot(t, O_rel(i,:), '-', 'Color', colors(i+1,:), 'LineWidth', 3);
    hold on
end
% Q phenotype (dashed lines)
for i = 1:3
    plot(t, Q_rel(i,:), '--', 'Color', colors(i+1,:), 'LineWidth', 3);
    hold on
end
box on;grid on;
yline(1, 'k:', 'LineWidth', 1.5);
xlim([0,35]);
ylim([0 1.2]);
ylimits = ylim;
patch([15 28 28 15], [ylimits(1) ylimits(1) ylimits(2) ylimits(2)], ...
    'k', 'FaceAlpha', 0.1, 'EdgeColor', 'none');
xlabel('Time (day)');
ylabel('Relative survival');

% Legend for Panel D
leg_lines = [plot(nan, nan, 'k-', 'LineWidth', 3), ...
    plot(nan, nan, 'k--', 'LineWidth', 2)];
legend(leg_lines, {'O', 'Q'}, ...
    'Location', 'southwest', 'Box', 'off', 'FontSize', 9);

set(gca,'FontName', 'Arial', 'FontSize', 16);
set(gcf,'unit','centimeters','position',[1 1 picture_width picture_hight]);
print('-dpng', '-r600', fullfile(figDir, 'picture/fig3.png'));

end
