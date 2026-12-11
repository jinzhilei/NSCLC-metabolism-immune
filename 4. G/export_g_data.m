function export_g_data()
%EXPORT_G_DATA  Write the data consumed by Figure/fig5.m.
%
%   Called at the end of 4. G/solve.m after all scenario trajectories exist.
%   Trajectory aggregation, mean +/- SD bands and endpoint bar statistics are
%   computed here, not in the plotting script.
%
%   Outputs (Figure/fig5/data/)
%       panel_bands.dat     scenario_id, variable_id, day, mean, sd
%       panel_markers.dat   scenario_id, variable_id, day, mean
%       endpoint_bars.dat   scenario_id, mean, sd
%
%   scenario_id: 1 HighG_Baseline, 2 LowG_Baseline, 3 LowG_NoImmuneG,
%                4 LowG_NoQ2O, 5 LowG_NoO_Lac
%   variable_id: 1 C (tumour), 2 T_h+T_c, 3 O, 4 Q

gDir    = fileparts(mfilename('fullpath'));
rootDir = fileparts(gDir);
figRoot = fullfile(rootDir, 'Figure');

addpath(figRoot);
cleanupPath = onCleanup(@() rmpath(figRoot));

dataDir = fullfile(gDir, 'data');

[files_H,   idx_H]   = list_scenario(dataDir, 'HighG_Baseline');
[files_L,   idx_L]   = list_scenario(dataDir, 'LowG_Baseline');
[files_Imm, idx_Imm] = list_scenario(dataDir, 'LowG_NoImmuneG');
[files_Q2O, idx_Q2O] = list_scenario(dataDir, 'LowG_NoQ2O');
[files_Lac, idx_Lac] = list_scenario(dataDir, 'LowG_NoO_Lac');

n_mice = numel(idx_H);
if n_mice == 0
    error('export_g_data:noData', ...
        'No trajectory files found in %s. Run 4. G/solve.m first.', dataDir);
end

cohorts = {idx_L, idx_Imm, idx_Q2O, idx_Lac};
names   = {'LowG_Baseline', 'LowG_NoImmuneG', 'LowG_NoQ2O', 'LowG_NoO_Lac'};
for k = 1:numel(cohorts)
    if numel(cohorts{k}) ~= n_mice || any(cohorts{k}(:) ~= idx_H(:))
        error('export_g_data:cohortMismatch', ...
            'Scenario %s does not cover the same mice as HighG_Baseline.', ...
            names{k});
    end
end

t      = 0:35;
n_time = numel(t);

C_H   = zeros(n_mice, n_time); TcTh_H = zeros(n_mice, n_time);
O_H   = zeros(n_mice, n_time); Q_H    = zeros(n_mice, n_time);
C_L   = zeros(n_mice, n_time); TcTh_L = zeros(n_mice, n_time);
O_L   = zeros(n_mice, n_time); Q_L    = zeros(n_mice, n_time);

for i = 1:n_mice
    y = load_trajectory(files_H(i));
    C_H(i, :)    = y(:, 3).';
    TcTh_H(i, :) = (y(:, 5) + y(:, 7)).';
    O_H(i, :)    = y(:, 1).';
    Q_H(i, :)    = y(:, 2).';

    y = load_trajectory(files_L(i));
    C_L(i, :)    = y(:, 3).';
    TcTh_L(i, :) = (y(:, 5) + y(:, 7)).';
    O_L(i, :)    = y(:, 1).';
    Q_L(i, :)    = y(:, 2).';
end

c_Imm = zeros(n_mice, 1);
c_Q2O = zeros(n_mice, 1);
c_Lac = zeros(n_mice, 1);
for i = 1:n_mice
    y = load_trajectory(files_Imm(i)); c_Imm(i) = y(end, 3);
    y = load_trajectory(files_Q2O(i)); c_Q2O(i) = y(end, 3);
    y = load_trajectory(files_Lac(i)); c_Lac(i) = y(end, 3);
end

%% Mean +/- SD bands and every-fifth-day markers
data_H = {C_H, TcTh_H, O_H, Q_H};
data_L = {C_L, TcTh_L, O_L, Q_L};

bands   = zeros(0, 5);
markers = zeros(0, 4);
marker_idx = 1:5:n_time;

for v = 1:4
    m_H = mean(data_H{v}, 1);
    s_H = std(data_H{v}, 0, 1);
    m_L = mean(data_L{v}, 1);
    s_L = std(data_L{v}, 0, 1);

    bands = [bands; ...
        1 * ones(n_time, 1), v * ones(n_time, 1), t(:), m_H(:), s_H(:); ...
        2 * ones(n_time, 1), v * ones(n_time, 1), t(:), m_L(:), s_L(:)]; %#ok<AGROW>

    markers = [markers; ...
        1 * ones(numel(marker_idx), 1), v * ones(numel(marker_idx), 1), ...
        t(marker_idx).', m_H(marker_idx).'; ...
        2 * ones(numel(marker_idx), 1), v * ones(numel(marker_idx), 1), ...
        t(marker_idx).', m_L(marker_idx).']; %#ok<AGROW>
end

write_dat(fullfile(figRoot, 'fig5', 'data', 'panel_bands.dat'), ...
    {'scenario_id', 'variable_id', 'day', 'mean', 'sd'}, bands);

write_dat(fullfile(figRoot, 'fig5', 'data', 'panel_markers.dat'), ...
    {'scenario_id', 'variable_id', 'day', 'mean'}, markers);

%% Endpoint bars for the five scenarios
means = [mean(C_H(:, end)), mean(C_L(:, end)), ...
         mean(c_Imm), mean(c_Q2O), mean(c_Lac)];
errs  = [std(C_H(:, end)), std(C_L(:, end)), ...
         std(c_Imm), std(c_Q2O), std(c_Lac)];

write_dat(fullfile(figRoot, 'fig5', 'data', 'endpoint_bars.dat'), ...
    {'scenario_id', 'mean', 'sd'}, ...
    [(1:5).', means(:), errs(:)]);

end

% =========================================================================
function [files, idx] = list_scenario(dataDir, prefix)
%LIST_SCENARIO  Files of one scenario, sorted by numeric mouse index.
d = dir(fullfile(dataDir, [prefix '_*.mat']));
if isempty(d)
    files = d;
    idx = zeros(0, 1);
    return
end
idx = zeros(numel(d), 1);
for i = 1:numel(d)
    tok = regexp(d(i).name, '_(\d+)\.mat$', 'tokens', 'once');
    if isempty(tok)
        error('export_g_data:badFileName', ...
            'Cannot read a mouse index from %s.', d(i).name);
    end
    idx(i) = str2double(tok{1});
end
[idx, order] = sort(idx);
files = d(order);
end

% =========================================================================
function y = load_trajectory(f)
%LOAD_TRAJECTORY  Load one trajectory and check its shape.
S = load(fullfile(f.folder, f.name), 'y');
y = S.y;
if size(y, 1) ~= 36 || size(y, 2) ~= 9
    error('export_g_data:badTrajectory', ...
        '%s has size %dx%d, expected 36x9.', f.name, size(y, 1), size(y, 2));
end
end
