function solve()
%SOLVE  Simulate the cohort for multiple scenarios to dissect low-G effects.
%
%   Trajectories are saved in data/; aggregated figure data are written to
%   Figure/fig5/data by export_g_data.m at the end.

t_start = 0;
t_end   = 35;
n_workers = 8;

currentDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(currentDir, 'data');
trajectoryDir = dataDir;
if ~exist(dataDir, 'dir'), mkdir(dataDir); end

%% Fitted parameters
fitFile = fullfile(currentDir, '..', '1. basic', 'results', 'fitted_params.mat');
if ~exist(fitFile, 'file')
    error('solve:missingFitFile', 'Cannot find fitted parameter file: %s', fitFile);
end
S = load(fitFile, 'bestPar');
par = S.bestPar;

% Treatment arm 4: oxamate plus anti-PD-1.
par.A = 6000;
par.B = 200;
par.theta_G_base = 3.6;  
par.t_switch = 15;

%% Selected VP cohort
patientFile = fullfile(currentDir, '..', '3. VP', 'data', 'Number_VP_patients.mat');
modelParamFile = fullfile(currentDir, '..', '3. VP', 'data', 'VP_model_parameter.mat');

I = load(patientFile, 'SampleLabel');
selected_idx = I.SampleLabel(:);
n_selected = numel(selected_idx);

P = load(modelParamFile, 'samples');
samples = P.samples;
if size(samples, 2) ~= 6
    error('solve:badSampleWidth', 'Expected 6 sampled columns from 3. VP, found %d.', size(samples, 2));
end
selected_samples = samples(selected_idx, :);

%% Initial state from the basic model
simSrcDir = fullfile(currentDir, '..', '1. basic', 'src');
addpath(simSrcDir);
cleanupPath = onCleanup(@() rmpath(simSrcDir));
x0 = initialzation();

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
    addAttachedFiles(pool, fullfile(currentDir, 'solve_ODE.m'));
catch ME
    warning('solve:attach', 'Could not attach solve_ODE.m to the pool: %s', ME.message);
end

%% Five scenarios
scenarios = {
    'HighG_Baseline', 7,  'Baseline';
    'LowG_Baseline',  1,  'Baseline';
    'LowG_NoImmuneG', 1,  'NoImmuneG'; % check 1: immune cells are not glucose-starved
    'LowG_NoQ2O',     1,  'NoQ2O';     % check 2: block the Q-to-O conversion
    'LowG_NoO_Lac',   1,  'NoO_Lac'    % check 3: O cells cannot take up lactate
};

fprintf('Running %d scenarios in parallel...\n', size(scenarios, 1));

for i = 1:size(scenarios, 1)
    name = scenarios{i, 1};
    par.theta_G_new = scenarios{i, 2};
    mode = scenarios{i, 3};
    
    fprintf('  running: %s ...\n', name);
    
    futures = parfeval(pool, @solve_ODE, 1, selected_samples(1, :), t_start, t_end, par, x0, mode);
    for j = 2:n_selected
        futures(j) = parfeval(pool, @solve_ODE, 1, selected_samples(j, :), t_start, t_end, par, x0, mode);
    end
    
    for completed = 1:n_selected
        [idx, y] = fetchNext(futures);
        if completed == 1 || mod(completed, 100) == 0
            fprintf('    completed %d/%d\n', completed, n_selected);
        end
        trajectoryFile = fullfile(trajectoryDir, sprintf('%s_%d.mat', name, idx));
        save(trajectoryFile, 'y');
    end
end

fprintf('All simulations finished. Exporting figure data...\n');

%% Export the data read by Figure/fig5.m
export_g_data();

end