function export_vp_data()
%EXPORT_VP_DATA  Write the data consumed by Figure/fig4.m.
%
%   Called at the end of 3. VP/solve.m after select/select_par/Classification/
%   summarize_vp have finished.  The 2-D kernel densities, the population
%   mean/SD and the inset R^2 are computed here, not in the plotting script.
%
%   Outputs (Figure/fig4/data/)
%       density_diagonal.dat       param_index, x, density
%       pair_density.dat           i_param, j_param, x, y, pdf_norm
%       population_summary.dat     day, tumor_mean, tumor_sd
%       inset_stats.dat            r2_observed_vs_model_mean
%       vp_selected_parameters.dat beta_O, beta_Q, rho_OQ, rho_QO, K_A, alpha_PB

vpDir   = fileparts(mfilename('fullpath'));
rootDir = fileparts(vpDir);
figRoot = fullfile(rootDir, 'Figure');

addpath(figRoot);
cleanupPath = onCleanup(@() rmpath(figRoot));

dataDir = fullfile(vpDir, 'data');

D = load(fullfile(dataDir, 'parameter.mat'), 'density_bands');
density_bands = D.density_bands;
n_rows   = size(density_bands, 1);
n_params = n_rows / 2;
if mod(n_rows, 2) ~= 0
    error('export_vp_data:badDensity', ...
        'density_bands must have an even number of rows.');
end

I = load(fullfile(dataDir, 'Number_VP_patients.mat'), 'SampleLabel');
selected_idx = I.SampleLabel(:);

P = load(fullfile(dataDir, 'VP_model_parameter.mat'), 'samples');
samples = P.samples;
selected_parameters = samples(selected_idx, :);

%% Diagonal densities
rows = zeros(0, 3);
for i = 1:n_params
    rows = [rows; ...
        i * ones(size(density_bands, 2), 1), ...
        density_bands(2*i - 1, :).', ...
        density_bands(2*i, :).']; %#ok<AGROW>
end
write_dat(fullfile(figRoot, 'fig4', 'data', 'density_diagonal.dat'), ...
    {'param_index', 'x', 'density'}, rows);

%% Lower-triangle 2-D kernel densities
n_grid = 50;
rows = zeros(0, 5);
for i = 2:n_params
    for j = 1:i-1
        x_data = selected_parameters(:, j);
        y_data = selected_parameters(:, i);

        x_range = linspace(min(x_data), max(x_data), n_grid);
        y_range = linspace(min(y_data), max(y_data), n_grid);
        [XI, YI] = meshgrid(x_range, y_range);

        pdf_values = ksdensity([x_data, y_data], [XI(:), YI(:)]);
        pdf_values = pdf_values / max(pdf_values);

        rows = [rows; ...
            i * ones(n_grid^2, 1), ...
            j * ones(n_grid^2, 1), ...
            XI(:), YI(:), pdf_values(:)]; %#ok<AGROW>
    end
end
write_dat(fullfile(figRoot, 'fig4', 'data', 'pair_density.dat'), ...
    {'i_param', 'j_param', 'x', 'y', 'pdf_norm'}, rows);

%% Population tumor summary and inset R^2
T = load(fullfile(dataDir, 'tumor.mat'), 'tumor');
C = T.tumor;
n_time = size(C, 1);
day    = (0:n_time - 1).';
mean_data = mean(C, 2);
std_data  = std(C, 0, 2);

write_dat(fullfile(figRoot, 'fig4', 'data', 'population_summary.dat'), ...
    {'day', 'tumor_mean', 'tumor_sd'}, [day, mean_data, std_data]);

% Observed arm-4 data used by the inset (same values as 1. basic).
fitFile = fullfile(rootDir, '1. basic', 'data', 'experiment_data.mat');
if exist(fitFile, 'file')
    E = load(fitFile, 'data', 'day');
    obs_day  = E.day(:);
    obs_data = E.data(4, :).';
else
    obs_day  = [8:4:28, 31].';
    obs_data = [32.23, 48.64, 69.85, 87.24, 119.13, 160.49, 185.00].';
end
sim = mean_data(obs_day + 1);
r2  = 1 - sum((obs_data - sim).^2) / sum((obs_data - mean(obs_data)).^2);

write_dat(fullfile(figRoot, 'fig4', 'data', 'inset_stats.dat'), ...
    {'r2_observed_vs_model_mean'}, r2);

%% Selected parameter values (input of the 2-D densities; kept for audit)
write_dat(fullfile(figRoot, 'fig4', 'data', 'vp_selected_parameters.dat'), ...
    {'beta_O', 'beta_Q', 'rho_OQ', 'rho_QO', 'K_A', 'alpha_PB'}, ...
    selected_parameters);

end
