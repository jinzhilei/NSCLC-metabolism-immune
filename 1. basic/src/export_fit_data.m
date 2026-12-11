function export_fit_data()
%EXPORT_FIT_DATA  Write the data consumed by Figure/fig1.m and Figure/fig3.m.
%
%   Called automatically at the end of run_fit.m after fitted_params.mat has
%   been saved.  It can also be called on its own to regenerate the .dat
%   files from an existing fitted_params.mat.
%
%   Outputs
%       Figure/fig1/data/fit_trajectories.dat
%       Figure/fig1/data/fit_stats.dat
%       Figure/fig1/data/dosing_schedule.dat
%       Figure/fig3/data/phenotype_OQ.dat
%       Figure/fig3/data/relative_survival.dat
%       Figure/shared/data/observed_tumor.dat   (also used by fig4)

srcDir   = fileparts(mfilename('fullpath'));
basicDir = fileparts(srcDir);
rootDir  = fileparts(basicDir);
figRoot  = fullfile(rootDir, 'Figure');

addpath(figRoot);
cleanupPath = onCleanup(@() rmpath(figRoot));

fitFile = fullfile(basicDir, 'results', 'fitted_params.mat');
if ~exist(fitFile, 'file')
    error('export_fit_data:missingFitFile', ...
        'Cannot find fitted parameter file: %s', fitFile);
end

S = load(fitFile);

t    = S.t(:).';
n    = numel(t);
nArm = numel(S.Y_best);

V = zeros(nArm, n);
O = zeros(nArm, n);
Q = zeros(nArm, n);
for k = 1:nArm
    O(k, :) = S.Y_best{k}(1, :);
    Q(k, :) = S.Y_best{k}(2, :);
    V(k, :) = S.Y_best{k}(3, :) * S.scale;
end

%% fig1: fitted tumor-volume trajectories
write_dat(fullfile(figRoot, 'fig1', 'data', 'fit_trajectories.dat'), ...
    {'t_day', 'V_control', 'V_oxamate', 'V_pembrolizumab', 'V_combination'}, ...
    [t(:), V.']);

%% fig1: fit quality per arm
write_dat(fullfile(figRoot, 'fig1', 'data', 'fit_stats.dat'), ...
    {'arm_index', 'R2'}, ...
    [(1:nArm).', S.R2(:)]);

%% fig1: dosing schedule (cumulative exponentially decaying dose)
t_o = 15:28;
t_l = [15 18 22 25];
A_t = cumulative_dose(t, t_o, 6000, 4);
B_t = cumulative_dose(t, t_l, 200, 0.2);

write_dat(fullfile(figRoot, 'fig1', 'data', 'dosing_schedule.dat'), ...
    {'t_day', 'oxamate_ug', 'pembrolizumab_ug'}, ...
    [t(:), A_t(:), B_t(:)]);

%% shared: observed tumor volumes (fig1 and the fig4 inset)
day      = S.day(:);
nDay     = numel(day);
ci_lower = nan(nDay, 1);
ci_upper = nan(nDay, 1);
i31      = find(day == 31, 1);
if ~isempty(i31)
    ci_lower(i31) = 142.99;
    ci_upper(i31) = 214.63;
end

write_dat(fullfile(figRoot, 'shared', 'data', 'observed_tumor.dat'), ...
    {'day', 'tumor_control', 'tumor_oxamate', 'tumor_pembrolizumab', ...
     'tumor_combination', 'ci_lower', 'ci_upper'}, ...
    [day, S.data.', ci_lower, ci_upper]);

%% fig3: O/Q trajectories and Q share of total burden
Q_ratio = Q ./ (O + Q);
write_dat(fullfile(figRoot, 'fig3', 'data', 'phenotype_OQ.dat'), ...
    {'t_day', ...
     'O_control', 'O_oxamate', 'O_pembrolizumab', 'O_combination', ...
     'Q_control', 'Q_oxamate', 'Q_pembrolizumab', 'Q_combination', ...
     'Q_ratio_control', 'Q_ratio_oxamate', ...
     'Q_ratio_pembrolizumab', 'Q_ratio_combination'}, ...
    [t(:), O.', Q.', Q_ratio.']);

%% fig3: survival of treated arms relative to control
O_rel = O(2:4, :) ./ O(1, :);
Q_rel = Q(2:4, :) ./ Q(1, :);
write_dat(fullfile(figRoot, 'fig3', 'data', 'relative_survival.dat'), ...
    {'t_day', ...
     'O_rel_oxamate', 'O_rel_pembrolizumab', 'O_rel_combination', ...
     'Q_rel_oxamate', 'Q_rel_pembrolizumab', 'Q_rel_combination'}, ...
    [t(:), O_rel.', Q_rel.']);

end

% =========================================================================
function y = cumulative_dose(t, tDose, dosePer, decayRate)
%CUMULATIVE_DOSE  Sum of exponentially decaying doses.
%   y(t) = sum_i dosePer * exp(-decayRate * (t - tDose(i))) for t >= tDose(i)

y = zeros(size(t));
for tk = tDose
    dt = t - tk;
    y  = y + dosePer * exp(-decayRate * dt) .* (dt >= 0);
end
end
