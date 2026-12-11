function solve()
%SOLVE  Generate, screen, and summarize the virtual-mouse cohort.
%
%   The cohort is saved under data/; the data read by Figure/fig4.m are
%   written to Figure/fig4/data by export_vp_data.m at the end.
%
%   Parameter order used throughout the VP workflow:
%       beta_O, beta_Q, rho_OQ, rho_QO, K_A, alpha_PB

t_start = 0;
t_end   = 35;
n_vp    = 1000;
n_workers = 8;

rng(1, 'twister');

%% Paths
currentDir = fileparts(mfilename('fullpath'));
dataDir    = fullfile(currentDir, 'data');
trajectoryDir = fullfile(dataDir, 'trajectories');

if ~exist(dataDir, 'dir'), mkdir(dataDir); end
if ~exist(trajectoryDir, 'dir'), mkdir(trajectoryDir); end

%% Load fitted parameters
fitFile = fullfile(currentDir, '..', '1. basic', 'results', 'fitted_params.mat');
if ~exist(fitFile, 'file')
    error('solve:missingFitFile', ...
        'Cannot find fitted parameter file: %s', fitFile);
end

S = load(fitFile, 'bestPar');
par = S.bestPar;

% Treatment arm 4: anti-PD-1 + Oxamate.
par.A = 6000;
par.B = 200;

%% Parameters sampled in the virtual-patient cohort
target_params = {'beta_O', 'beta_Q', 'rho_OQ', 'rho_QO', 'K_A', 'alpha_PB'};
n_params = numel(target_params);

values = zeros(n_params, 1);
for i = 1:n_params
    values(i) = par.(target_params{i});
end

bounds = [0.5 * values, 1.5 * values];

%% Latin hypercube sampling
samples = LHS(n_vp, n_params, bounds);
save(fullfile(dataDir, 'VP_model_parameter.mat'), 'samples');

%% Initial state on the client (workers receive it explicitly)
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

% solve_ODE is a separate file; attach it so workers can find it.
try
    addAttachedFiles(pool, fullfile(currentDir, 'solve_ODE.m'));
catch ME
    warning('solve:attach', ...
        'Could not attach solve_ODE.m to the pool: %s', ME.message);
end

%% Submit one ODE integration per virtual mouse
futures = parfeval(pool, @solve_ODE, 1, ...
    samples(1, :), t_start, t_end, par, x0);

for j = 2:n_vp
    futures(j) = parfeval(pool, @solve_ODE, 1, ...
        samples(j, :), t_start, t_end, par, x0);
end

%% Collect results
for completed = 1:n_vp
    [idx, y] = fetchNext(futures);

    if completed == 1 || mod(completed, 100) == 0
        fprintf('  completed: %d/%d\n', completed, n_vp);
    end

    trajectoryFile = fullfile(trajectoryDir, ...
        sprintf('mouse_%d.mat', idx));
    save(trajectoryFile, 'y');
end

%% Downstream analyses
select();
Classification();
select_par();
summarize_vp();
export_vp_data();

end
