function fig7()
%FIG7  ROC curves and AUC summary for the eight day-22 biomarkers.
%
%   Reads ONLY:
%       Figure/fig7/data/auc_panels.dat
%       Figure/fig7/data/roc_full.dat
%       Figure/fig7/data/roc_bootstrap.dat
%       Figure/fig7/data/auc_box.dat
%       Figure/fig7/data/auc_jitter.dat
%
%   All ROC/AUC/bootstrap calculations are precomputed by
%   6. AUC/export_auc_data.m.
%   Output: Figure/picture/fig7.png

figDir = fileparts(mfilename('fullpath'));
addpath(figDir);
cfg = config_paths();

dataDir = fullfile(cfg.figureRoot, 'fig7', 'data');

P = read_dat(fullfile(dataDir, 'auc_panels.dat'));
F = read_dat(fullfile(dataDir, 'roc_full.dat'));
B = read_dat(fullfile(dataDir, 'roc_bootstrap.dat'));
X = read_dat(fullfile(dataDir, 'auc_box.dat'));
J = read_dat(fullfile(dataDir, 'auc_jitter.dat'));

param_index = P(:, 2).';
AUC         = P(:, 3).';

names = {'\(T_h\)','\(T_r\)','\(T_c\)','\(G\)','\(E\)', ...
         '\(T_h/T_r\)','\(T_r/T_c\)','\(T_h/T_c\)'};

%% --- Blue-to-red palette (coolwarm-style, eight anchor colours) ---
original = [165,   0,  38;
            215,  48,  39;
            244, 109,  67;
            218, 142,   0;
            171, 217, 233;
            116, 173, 209;
             69, 117, 180;
             49,  54, 149] / 255;

color_box = original;
softness = 0.4;
color_point = original * (1 - softness) + softness * 1;
color_p = original * 0.95;

size_line = 1.2;
size_tot  = 3;
word_size = 18;
point_size = 13;

S_sorted = reshape(X(:, 3), 10, 8);

figure('Color','w', 'Position', [100, 100, 1200, 900]);

%% --- ROC panels, already ordered by descending AUC ---
for k = 1:8
    idx = param_index(k);
    subplot(3, 4, k);

    bootRows = B(B(:, 1) == k, :);
    for i = 1:10
        rows = bootRows(bootRows(:, 2) == i, :);
        if isempty(rows)
            continue;
        end
        plot(rows(:, 3), rows(:, 4), ':', ...
            'LineWidth', size_line, 'Color', color_box(k,:));
        hold on;
    end

    fullRows = F(F(:, 1) == k, :);
    plot(fullRows(:, 2), fullRows(:, 3), '-', ...
        'LineWidth', size_tot, 'Color', color_p(k,:));
    hold on;
    plot([0 1], [0 1], '--', 'Color', [0.8, 0.8, 0.8], ...
        'LineWidth', size_tot-1.5);

    text(0.45, 0.15, ['AUC =', num2str(AUC(k), '%.2f')], ...
        'FontSize', word_size-2);
    xlabel('1-Specificity');
    if k == 1 || k == 5
        ylabel('Sensitivity');
    end
    grid on;
    title(names{idx}, 'Interpreter', 'latex', 'FontSize', word_size+1);
    set(gca, 'FontSize', word_size, 'FontName', 'Arial');
end

%% --- Bottom panel: ordered box plot ---
subplot(3, 1, 3);

boxplot(S_sorted, 'Colors', 'k', 'Symbol', '');
hBox = findobj(gca, 'Tag', 'Box');

% Order the handles by the x centre so hBox(i) is the i-th box from left
xCenters = zeros(numel(hBox), 1);
for i = 1:numel(hBox)
    xd = get(hBox(i), 'XData');
    xCenters(i) = mean(xd);
end
[~, order] = sort(xCenters);
hBox = hBox(order);

% Colour by position: first box blue, last box red
for i = 1:numel(hBox)
    set(hBox(i), 'Color', color_point(i,:), 'LineWidth', 1.5);
    xd = get(hBox(i), 'XData');
    yd = get(hBox(i), 'YData');
    patch(xd, yd, color_point(i,:), 'FaceAlpha', 0.8, 'EdgeColor', 'none');
end
hold on;

% Median line, coloured from blue to red with the panel position
meanVals = AUC;
xPos = 1:8;
for i = 1:length(meanVals)
    plot(xPos(i), meanVals(i), 'o', 'MarkerSize', 10, ...
        'MarkerFaceColor', color_point(i,:), 'MarkerEdgeColor', 'k', ...
        'LineWidth', 1);
end
plot(xPos, meanVals, '-', 'LineWidth', 2, ...
    'MarkerSize', 8, 'Color', [0.3, 0.3, 0.3]);

% Jittered points, coloured from blue to red with the panel position
x = 0.775 + J(:, 2).';
for i = 1:8
    plot(x + (i-1), S_sorted(:,i), '.', ...
        'Color', color_p(i,:), 'MarkerSize', point_size);
end
grid on;

xticks(1:8);
ax = gca;
ax.TickLabelInterpreter = 'latex';
ax.XTickLabel = names(param_index);
ylabel('AUC');
ax.LineWidth = 1;
ax.FontSize = word_size;
ax.FontName = 'Arial';
ylim([0.3, 1]);
yline(0.5, '--', 'Color', [0.65 0.65 0.65], 'LineWidth', 1.2);
set(gca, 'FontSize', word_size, 'FontName', 'Arial');

%% --- Save ---
print('-dpng', '-r600', fullfile(figDir, 'picture/fig7.png'));

end
