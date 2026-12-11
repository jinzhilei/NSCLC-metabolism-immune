function solve()
%SOLVE  Scan independent first-dose times for the virtual-mouse cohort.
%
%   Summary results are saved in data/; the data read by Figure/fig6.m are
%   written to Figure/fig6/data by export_timing_data.m at the end.
%
%   Sample columns from 3. VP:
%       beta_O, beta_Q, rho_OQ, rho_QO, K_A, alpha_PB
%
%   C_M, eta_O and eta_Q are not part of the current VP sample matrix and
%   remain at their fitted bestPar baseline values.

t_start = 0;
t_end   = 35;
n_workers = 8;

currentDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(currentDir);
dataDir = fullfile(currentDir, 'data');
immuneDir = fullfile(dataDir, 'immune');
if ~exist(dataDir, 'dir'), mkdir(dataDir); end
if ~exist(immuneDir, 'dir'), mkdir(immuneDir); end
addpath(rootDir);

%% Selected cohort and sampled parameters
patientFile = fullfile(currentDir, '..', '..', '3. VP', 'data', ...
    'Number_VP_patients.mat');
modelParamFile = fullfile(currentDir, '..', '..', '3. VP', 'data', ...
    'VP_model_parameter.mat');
if ~exist(patientFile, 'file') || ~exist(modelParamFile, 'file')
    error('solve:missingVPData', 'Cannot find the 3. VP cohort files.');
end

I = load(patientFile, 'SampleLabel');
selected_idx = I.SampleLabel(:);
n_selected = numel(selected_idx);
if n_selected == 0
    error('solve:emptyCohort', 'The selected virtual-mouse cohort is empty.');
end

P = load(modelParamFile, 'samples');
samples = P.samples;
if size(samples, 2) ~= 6
    error('solve:badSampleWidth', ...
        'Expected 6 sampled columns from 3. VP, found %d.', size(samples, 2));
end
M = samples(selected_idx, :);

%% Fitted parameters and initial state from 1. basic
basicDir = fullfile(currentDir, '..', '..', '1. basic');
fitFile = fullfile(basicDir, 'results', 'fitted_params.mat');
if ~exist(fitFile, 'file')
    error('solve:missingFitFile', ...
        'Cannot find fitted parameter file: %s', fitFile);
end
S = load(fitFile, 'bestPar');
p = S.bestPar;

basicSrc = fullfile(basicDir, 'src');
addpath(basicSrc);
cleanupBasic = onCleanup(@() rmpath(basicSrc));
x0 = initialzation();

%% Dosing schedules
shifts = -6:2:6;
oxamate_schedules = shifts(:) + (15:28);
pembrolizumab_schedules = shifts(:) + [15 18 22 25];
n_timing = numel(shifts);

%% Parallel pool
if isempty(gcp('nocreate'))
    parpool('local', n_workers);
else
    pool = gcp;
    if pool.NumWorkers ~= n_workers
        delete(pool);
        parpool('local', n_workers);
    end
end
pool = gcp;

try
    addAttachedFiles(pool, { ...
        fullfile(currentDir, 'solve_ODE.m'), ...
        fullfile(rootDir, 'model_rhs.m')});
catch ME
    warning('solve:attach', ...
        'Could not attach model files to the pool: %s', ME.message);
end

%% Scan dose timing
for a = 1:n_timing
    for b = 1:n_timing
        futures = parfeval(pool, @solve_ODE, 1, M(1, :), ...
            oxamate_schedules(a, :), pembrolizumab_schedules(b, :), ...
            6000, 200, t_start, t_end, p, x0);

        for j = 2:n_selected
            futures(j) = parfeval(pool, @solve_ODE, 1, M(j, :), ...
                oxamate_schedules(a, :), pembrolizumab_schedules(b, :), ...
                6000, 200, t_start, t_end, p, x0);
        end

        states = zeros(n_selected, 3);
        for completed = 1:n_selected
            [idx, state] = fetchNext(futures);
            states(idx, :) = state([3, 1, 2]);
        end

        save(fullfile(immuneDir, sprintf('regimen_%d_%d.mat', a, b)), ...
            'states');
        fprintf('Completed timing regimen %d/%d.\n', ...
            (a-1)*n_timing + b, n_timing^2);
    end
end

data_P();
export_timing_data();

end
