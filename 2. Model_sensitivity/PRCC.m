function PRCC()
%PRCC  Partial rank correlation analysis of the sensitivity model.
%
%   Single output: tumor volume (C = O + Q) at the final simulated time
%   (day 35).
%
%   Results are saved to data_prcc/prcc_results.mat and
%   data_prcc/prcc_summary.csv.  Figure data are written to
%   Figure/fig2/data.  No global variables are used.

runs = 1000;

% moduleDir : this module folder ("2. Model_sensitivity"), where outputs live
% rootDir   : the project folder that contains "1. basic", "2. Model_sensitivity", ...
moduleDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(moduleDir);
outputDir = fullfile(moduleDir, 'data_prcc');
if ~exist(outputDir, 'dir'), mkdir(outputDir); end

%% Parameters
[par, md] = parameter_basis();
baseline  = par;

param_names = fieldnames(baseline);
keep = cellfun(@(name) isnumeric(baseline.(name)) && ...
    isscalar(baseline.(name)) && baseline.(name) > 0, param_names);
param_names = param_names(keep);
n_params    = numel(param_names);

if n_params < 2
    error('PRCC:tooFewParameters', ...
        'PRCC requires at least two sampled parameters.');
end

param_values = cellfun(@(name) baseline.(name), param_names);

%% Latin hypercube sampling on [0.5p, 1.5p]
rng(1, 'twister');
LHS = zeros(runs, n_params);
for j = 1:n_params
    LHS(:, j) = LHS_Call(0.5 * param_values(j), param_values(j), ...
        1.5 * param_values(j), 0, runs, 'unif');
end

%% Simulate cohort up to the final time point
simSrcDir = fullfile(rootDir, '1. basic', 'src');
addpath(simSrcDir);
cleanupPath = onCleanup(@() rmpath(simSrcDir));

x0 = initialzation();
h  = 0.01;
t  = (0:h:35).';

D = zeros(runs, 1);
for i = 1:runs
    par = baseline;
    for j = 1:n_params
        par.(param_names{j}) = LHS(i, j);
    end
    y = Euler(t, x0, h, par, md);   % Euler returns states (rows) x time (cols)
    D(i) = y(3, end);               % C = O + Q at the final time
end

%% Partial rank correlation
Xrank = tiedrank(LHS);

nuisance = cell(n_params, 1);
for j = 1:n_params
    nuisance{j} = setdiff(1:n_params, j);
end

% Residualize each parameter rank on the remaining parameter ranks.
Xres = zeros(runs, n_params);
for j = 1:n_params
    Z = [ones(runs, 1), Xrank(:, nuisance{j})];
    Xres(:, j) = Xrank(:, j) - Z * (Z \ Xrank(:, j));
end

% Same residualization for the output rank, then correlate.
yrank = tiedrank(D);
prcc  = zeros(n_params, 1);
for j = 1:n_params
    Z  = [ones(runs, 1), Xrank(:, nuisance{j})];
    yr = yrank - Z * (Z \ yrank);
    prcc(j) = corr(Xres(:, j), yr, 'Rows', 'complete');
end

%% Save key results
save(fullfile(outputDir, 'prcc_results.mat'), ...
    'param_names', 'prcc', 'D', 'LHS');

summary = table(param_names(:), prcc(:), ...
    'VariableNames', {'parameter', 'PRCC_Tumor'});
writetable(summary, fullfile(outputDir, 'prcc_summary.csv'));

export_prcc_data();

end
