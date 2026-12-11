function fig1()
%FIG1  Dosing schedule and fitted tumour-growth curves (four treatment arms).
%
%   Reads ONLY:
%       Figure/fig1/data/fit_trajectories.dat
%       Figure/fig1/data/fit_stats.dat
%       Figure/fig1/data/dosing_schedule.dat
%       Figure/shared/data/observed_tumor.dat
%
%   No model integration, fitting or dose calculation is performed here.
%   Output: Figure/picture/fig1.png

figDir = fileparts(mfilename('fullpath'));
addpath(figDir);
cfg = config_paths();

dataDir   = fullfile(cfg.figureRoot, 'fig1', 'data');
sharedDir = cfg.sharedData;

T = read_dat(fullfile(dataDir, 'fit_trajectories.dat'));
t = T(:, 1).';
V = T(:, 2:5).';

S = read_dat(fullfile(dataDir, 'fit_stats.dat'));
R2 = S(:, 2).';

D = read_dat(fullfile(dataDir, 'dosing_schedule.dat'));
A_t = D(:, 2).';
B_t = D(:, 3).';

O = read_dat(fullfile(sharedDir, 'observed_tumor.dat'));
day  = O(:, 1).';
data = O(:, 2:5).';

nArm = size(V, 1);

%% --- Style --------------------------------------------------------------
word_size = 16;
SizePoint = 50;
colors    = Color_RdYlBu(4);
armNames  = {'Control', 'Oxamate', 'Pembrolizumab', 'Combination'};

%% --- Figure -------------------------------------------------------------
figure(1); clf;
% Dosing schedule
subplot(2, 2, 3);
yyaxis left;
plot(t, A_t, 'Color', colors(1,:), 'LineWidth', 2);
ylabel('Oxamate (\mug)', 'Color', colors(1,:));
yyaxis right;
plot(t, B_t, 'Color', colors(4,:), 'LineWidth', 2);
ylabel('Pembrolizumab (\mug)', 'Color', colors(4,:));
grid on; box on;
xlim([0, 35]);
ax = gca;
ax.YAxis(1).Color = colors(1,:);
ax.YAxis(2).Color = colors(4,:);
set(ax, 'FontName', 'Arial', 'FontSize', word_size);

% Growth curves
subplot('Position', [0.55, 0.15, 0.30, 0.76]);
hold on;

h         = gobjects(1, 2*nArm);
legLabels = cell(1, 2*nArm);
for k = 1:nArm
    h(2*k-1) = plot(t, V(k,:), '-', ...
        'Color', colors(k,:), 'LineWidth', 1.8);
    legLabels{2*k-1} = sprintf('Model (%s)', armNames{k});

    h(2*k) = scatter(day, data(k,:), SizePoint, colors(k,:), ...
        'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
    legLabels{2*k} = sprintf('Data (%s)', armNames{k});

    text(2.5, 750 - 120*k, sprintf('R^2=%.3f', R2(k)), ...
        'Color', colors(k,:), 'FontSize', word_size);
end

box on; grid on;
xlim([0, 35]);
ylim([0, 1.08 * max([data(:); V(:)])]);
xlabel('Time (day)');
ylabel('Tumor volume (mm^3)');
legend(h, legLabels, 'Location', 'northwest', ...
    'FontSize', word_size-3, 'Box', 'off');
set(gca, 'FontName', 'Arial', 'FontSize', word_size);

set(gcf, 'Units', 'centimeters', 'Position', [2 2 42 12]);
print('-dpng', '-r600', fullfile(figDir, 'picture/fig1.png'));

end
