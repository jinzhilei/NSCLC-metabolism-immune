function export_auc_data()
%EXPORT_AUC_DATA  Write the data consumed by Figure/fig7.m.
%
%   Called at the end of 6. AUC/ROC.m.  The bootstrap ROC curves, the AUC
%   values and the jitter offsets are generated here with the same RNG seed
%   as the old plotting script, so the figure is unchanged.
%
%   Outputs (Figure/fig7/data/)
%       auc_panels.dat    panel_k, param_index, auc
%       roc_full.dat      panel_k, fpr, tpr
%       roc_bootstrap.dat panel_k, boot_i, fpr, tpr
%       auc_box.dat       panel_position, boot_i, auc
%       auc_jitter.dat    boot_i, x_offset

aucDir  = fileparts(mfilename('fullpath'));
rootDir = fileparts(aucDir);
figRoot = fullfile(rootDir, 'Figure');

addpath(figRoot);
cleanupPath = onCleanup(@() rmpath(figRoot));

immuneFile = fullfile(aucDir, 'VP_immune', 'immune.mat');
if ~exist(immuneFile, 'file')
    error('export_auc_data:missingImmune', ...
        'Cannot find %s. Run 6. AUC/ROC.m first.', immuneFile);
end
M = load(immuneFile, 'T');
Tmat = M.T;

labelFile = fullfile(rootDir, '3. VP', 'data', 'Res.mat');
if ~exist(labelFile, 'file')
    error('export_auc_data:missingLabels', ...
        'Cannot find %s. Run 3. VP/solve.m first.', labelFile);
end
L = load(labelFile, 'response_label');
response = L.response_label(:);

names = {'\(T_h\)', '\(T_r\)', '\(T_c\)', '\(G\)', '\(E\)', ...
         '\(T_h/T_r\)', '\(T_r/T_c\)', '\(T_h/T_c\)'};
positive_class = [1, 0, 1, 1, 0, 1, 0, 1];

if size(Tmat, 1) ~= numel(response) || size(Tmat, 2) ~= numel(names)
    error('export_auc_data:badDimensions', ...
        'Biomarker matrix and response labels have inconsistent dimensions.');
end

number = 100;
n_boot = 10;
n_panel = numel(names);

AUC   = zeros(1, n_panel);
AUC_T = zeros(n_boot, n_panel);

%% Full-sample AUC, used only for ordering (same as the old script)
for j = 1:n_panel
    [~, ~, ~, AUC(j)] = perfcurve(response, Tmat(:, j), positive_class(j));
end
[~, I_sort] = sort(AUC, 'descend');

%% Bootstrap curves: identical random stream to the old plotting script
rng(4, 'twister');

roc_full_rows = zeros(0, 3);
roc_boot_rows = zeros(0, 4);

for k = 1:n_panel
    idx = I_sort(k);

    for i = 1:n_boot
        Lidx = randi([1, numel(response)], number, 1);
        if numel(unique(response(Lidx))) < 2
            continue;
        end
        [fpr, tpr, ~, U] = perfcurve(response(Lidx), ...
            Tmat(Lidx, idx), positive_class(idx));
        AUC_T(i, idx) = U;
        roc_boot_rows = [roc_boot_rows; ...
            k * ones(numel(fpr), 1), i * ones(numel(fpr), 1), ...
            fpr(:), tpr(:)]; %#ok<AGROW>
    end

    [fpr, tpr, ~, auc_t] = perfcurve(response, ...
        Tmat(:, idx), positive_class(idx));
    AUC(idx) = auc_t;
    roc_full_rows = [roc_full_rows; ...
        k * ones(numel(fpr), 1), fpr(:), tpr(:)]; %#ok<AGROW>
end

x_offset = rand(1, n_boot) * 0.45;

%% Write files
write_dat(fullfile(figRoot, 'fig7', 'data', 'auc_panels.dat'), ...
    {'panel_k', 'param_index', 'auc'}, ...
    [(1:n_panel).', I_sort(:), AUC(I_sort).']);

write_dat(fullfile(figRoot, 'fig7', 'data', 'roc_full.dat'), ...
    {'panel_k', 'fpr', 'tpr'}, roc_full_rows);

write_dat(fullfile(figRoot, 'fig7', 'data', 'roc_bootstrap.dat'), ...
    {'panel_k', 'boot_i', 'fpr', 'tpr'}, roc_boot_rows);

box_rows = zeros(0, 3);
for k = 1:n_panel
    for i = 1:n_boot
        box_rows = [box_rows; ...
            k, i, AUC_T(i, I_sort(k))]; %#ok<AGROW>
    end
end
write_dat(fullfile(figRoot, 'fig7', 'data', 'auc_box.dat'), ...
    {'panel_position', 'boot_i', 'auc'}, box_rows);

write_dat(fullfile(figRoot, 'fig7', 'data', 'auc_jitter.dat'), ...
    {'boot_i', 'x_offset'}, [(1:n_boot).', x_offset(:)]);

%% Preserve the old numerical result file as well
save(fullfile(aucDir, 'VP_immune', 'AUC_results.mat'), ...
    'AUC', 'AUC_T', 'names', 'I_sort');

end
