function fig4()
%FIG4  Virtual-population parameter densities and tumour trajectories.
%
%   Reads ONLY:
%       Figure/fig4/data/density_diagonal.dat
%       Figure/fig4/data/pair_density.dat
%       Figure/fig4/data/population_summary.dat
%       Figure/fig4/data/inset_stats.dat
%       Figure/shared/data/observed_tumor.dat
%
%   Kernel densities, population mean/SD and the inset R^2 are precomputed by
%   3. VP/export_vp_data.m.  The only operation here is reshaping the long
%   pair-density table back to the 50x50 grid used by pcolor.
%   Output: Figure/picture/fig4.png

figDir = fileparts(mfilename('fullpath'));
addpath(figDir);
cfg = config_paths();

dataDir   = fullfile(cfg.figureRoot, 'fig4', 'data');
sharedDir = cfg.sharedData;

D = read_dat(fullfile(dataDir, 'density_diagonal.dat'));
P = read_dat(fullfile(dataDir, 'pair_density.dat'));
S = read_dat(fullfile(dataDir, 'population_summary.dat'));
r2 = read_dat(fullfile(dataDir, 'inset_stats.dat'));

O = read_dat(fullfile(sharedDir, 'observed_tumor.dat'));
day  = O(:, 1);
data = O(:, 5);
ci_lower = O(:, 6);
ci_upper = O(:, 7);

n_params = 6;
n_grid   = 50;

word_size = 11;
w = 45;
% The original figure was displayed at ~30 cm height (the 100 cm request was
% clamped by the screen).  Keeping 30 cm preserves the original panel aspect
% when exported headlessly.
h = 30;
param_names = {'\beta_O', '\beta_Q', '\rho_{OQ}', '\rho_{QO}', ...
               'K_A', '\alpha_{PB}'};

cmap = Color_RdYlBu(256);

figure(1);
clf;
for i = 1:n_params
    for j = 1:n_params
        subplot(n_params, n_params, (i-1)*n_params + j);

        if i == j
            rows = D(D(:, 1) == i, :);
            x = rows(:, 2);
            y = rows(:, 3);

            plot(x, y, 'Color', cmap(50,:), 'LineWidth', 2);
            fill(x, y, cmap(20,:), 'EdgeColor', 'none');
            xlim([min(x), max(x)]);
            set(gca,'FontSize',word_size,'FontName','Arial');
            set(gca, 'XTick', []);
            set(gca, 'YTick', []);
            grid on;
            box on;

        elseif i > j
            rows = P(P(:, 1) == i & P(:, 2) == j, :);
            XI   = reshape(rows(:, 3), n_grid, n_grid);
            YI   = reshape(rows(:, 4), n_grid, n_grid);
            pdf  = reshape(rows(:, 5), n_grid, n_grid);

            pcolor(XI, YI, pdf);
            shading interp;

            if i == n_params
                xlabel(param_names{j}, 'FontSize',word_size);
            else
                set(gca, 'XTick', []);
            end
            if j == 1
                ylabel(param_names{i}, 'FontSize', word_size);
            else
                set(gca, 'YTick', []);
            end
            set(gca,'FontSize',word_size,'FontName','Arial');
        else
            axis off;
        end
    end
end

cb = colorbar;
colormap(cmap);
cmin = 0;
cmax = 1;
set(findall(gcf,'Type','axes'),'CLim',[cmin cmax]);

%% Inset plot (top right)
axes('Position', [0.6, 0.55, 0.32, 0.36]);
mean_data = S(:, 2);
std_data  = S(:, 3);
x = S(:, 1);

orange_color = cmap(20,:);
h_fill = fill([x; flipud(x)], ...
     [mean_data + std_data; flipud(mean_data - std_data)], ...
     orange_color, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
hold on;

h_curve = plot(x, mean_data, '-', 'Color', orange_color, 'LineWidth', 2);

plot(day, data, 'o', 'Color', orange_color, ...
    'MarkerFaceColor', orange_color, 'MarkerSize', 7);

i31 = find(day == 31, 1);
if isempty(i31)
    error('fig4:missingDay31', 'observed_tumor.dat has no day-31 row.');
end
h_err = errorbar(31, data(i31), data(i31) - ci_lower(i31), ...
    ci_upper(i31) - data(i31), ...
    'o', 'Color', orange_color, 'MarkerFaceColor', orange_color, ...
    'MarkerSize', 7, 'LineWidth', 2, 'CapSize', 6);

grid on;
xlim([0, 35]);
ylim([0, 250]);
set(gca, 'FontSize', 12, 'LineWidth', 1, 'Layer', 'top');

legend([h_fill, h_curve, h_err], ...
    {'Mean ± SD', 'Model average', 'Experimental data'}, ...
    'Location', 'northwest', 'Box', 'off', 'FontSize', 11);

text(2, 100, strcat('R^2=', num2str(r2)), ...
    'Color', orange_color, 'FontSize', 14, 'FontWeight', 'bold');

set(cb, 'Position', [0.92, 0.1, 0.01, 0.07]);
set(gcf,'unit','centimeters','position',[2 2 w h]);
print('-dpng', '-r600', fullfile(figDir, 'picture/fig4.png'));

end
