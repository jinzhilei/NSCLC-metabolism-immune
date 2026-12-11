function run_fit()
%RUN_FIT  PSO fit of tumor volume for four treatment arms (calculation only).
%
%   The four arms are fitted simultaneously with equal weight:
%       arm1: A=0,    B=0
%       arm2: A=6000, B=0
%       arm3: A=0,    B=200
%       arm4: A=6000, B=200
%
%   The 19 fitted parameters are optimized through scaled variables
%       q_i = p_i / base_i,   q_i in [0.1, 2],
%   and p_i = q_i * base_i is substituted back before simulation.
%
%   Optimizer : particleswarm (UseParallel = true, 8-worker local pool)
%   Constraint: beta_Q > beta_O, enforced as a hard penalty in objective_pso
%
%   This script ONLY computes and saves results.  It does not create figures.
%   At the end it calls export_fit_data.m, which writes the .dat files read
%   by Figure/fig1.m and Figure/fig3.m.
%
%   Usage (from the project root):
%       addpath('1. basic/src'); run_fit
%
%   Outputs
%       data/experiment_data.mat, data/experiment_data.csv
%       results/fitted_params.mat
%       results/fit_summary.csv
%       Figure/fig1/data/*.dat, Figure/fig3/data/*.dat,
%       Figure/shared/data/observed_tumor.dat
%
%   Figures (separate step)
%       run('Figure/fig1.m'), run('Figure/fig3.m')

%% ------------------------------------------------------------------
%  Paths and output folders
% ------------------------------------------------------------------
srcDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(srcDir);
dataDir = fullfile(rootDir, 'data');
resDir  = fullfile(rootDir, 'results');

if ~exist(dataDir, 'dir'), mkdir(dataDir); end
if ~exist(resDir,  'dir'), mkdir(resDir);  end
addpath(srcDir);

% The original project folder contains files with the same names
% (parameter_basis.m, initialzation.m, ...).  MATLAB gives the current
% folder priority over the path, so move into src/ while fitting; all
% input/output paths used below are absolute.  The original folder is
% restored automatically when this function returns (also on error).
oldDir = pwd;
cd(srcDir);
restoreDir = onCleanup(@() cd(oldDir));

%% ------------------------------------------------------------------
%  Parallel pool: 8 local workers
% ------------------------------------------------------------------
if isempty(gcp('nocreate'))
    parpool('local', 8);
else
    p = gcp;
    if p.NumWorkers ~= 8
        delete(p);
        parpool('local', 8);
    end
end
pool = gcp;

% Make the model/objective files visible on the workers.
try
    srcFiles = dir(fullfile(srcDir, '*.m'));
    addAttachedFiles(pool, fullfile(srcDir, {srcFiles.name}));
catch ME
    warning('run_fit:attach', ...
        'Could not attach source files to the pool: %s', ME.message);
end

%% ------------------------------------------------------------------
%  Experimental data and treatment settings
% ------------------------------------------------------------------
data = [34.61, 57.69, 87.69, 153.27, 369.05, 705.11, 977.18;
        31.57, 48.55, 73.55, 122.62, 262.96, 386.82, 557.52;
        27.71, 43.48, 62.69,  87.21, 187.50, 268.94, 474.99;
        32.23, 48.64, 69.85,  87.24, 119.13, 160.49, 185.00];

day  = [8:4:28, 31];
armA = [0, 6000, 0, 6000];
armB = [0, 0, 200, 200];

%% ------------------------------------------------------------------
%  Simulation settings
% ------------------------------------------------------------------
h     = 0.01;
t     = 0:h:35;
idx   = round(day / h) + 1;
scale = 2.572e-6 / 0.37;

% Save the raw data that are used by the fit.
save(fullfile(dataDir, 'experiment_data.mat'), ...
     'data', 'day', 'armA', 'armB', 't', 'h');
write_experiment_csv(fullfile(dataDir, 'experiment_data.csv'), day, data);

%% ------------------------------------------------------------------
%  Parameters: parameter_basis is called exactly ONCE
% ------------------------------------------------------------------
base = parameter_basis();

% Fixed parameters (not fitted).
base.d_A = 4;
base.d_B = 0.2;
base.t_o = 15:28;
base.t_l = [15 18 22 25]; 
base.A   = 0;
base.B   = 0;

% Explicit list of the 19 fitted parameters (no comment parsing).
param_names = { ...
    'K_PL', 'beta_O', 'beta_Q', 'C_M', 'rho_QO', 'rho_OQ', 'eta_Q', ...
    'G_min', 'E1', 'K_THG', 'K_TRE', 'K_TCG', 'K_TCE', 'K_G', 'K_G1', ...
    'K_C1', 'K_E', 'alpha_PB', 'K_A'};

nP = numel(param_names);

base_vals = zeros(nP, 1);
for i = 1:nP
    if ~isfield(base, param_names{i})
        error('run_fit:missingParam', ...
              'Parameter "%s" is missing from parameter_basis.', param_names{i});
    end
    base_vals(i) = base.(param_names{i});
end

% Parameter bounds (p space), used for reporting in fit_summary.csv.
lb = 0.1 * base_vals;
ub = 2.0 * base_vals;

% Optimization bounds in q space.  Because p_i = q_i*base_i, the parameter
% interval [0.1*base_i, 2*base_i] is exactly q_i in [0.1, 2].
q_lb = 0.1 * ones(nP, 1);
q_ub = 2.0 * ones(nP, 1);

x0 = initialzation();
m  = numel(x0);

%% ------------------------------------------------------------------
%  Configuration passed to the residual/objective functions
% ------------------------------------------------------------------
TSS = sum((data - mean(data, 2)).^2, 2);   % 4x1, one TSS per arm

cfg = struct();
cfg.data        = data;
cfg.day         = day;
cfg.t           = t;
cfg.h           = h;
cfg.idx         = idx;
cfg.x0          = x0;
cfg.m           = m;
cfg.armA        = armA;
cfg.armB        = armB;
cfg.scale       = scale;
cfg.TSS         = TSS;
cfg.sqrtTSS     = sqrt(TSS);
cfg.nRes        = numel(data);
cfg.nArm        = numel(armA);
cfg.param_names = param_names;

cfg.i_beta_O = find(strcmp(param_names, 'beta_O'), 1);
cfg.i_beta_Q = find(strcmp(param_names, 'beta_Q'), 1);

%% ------------------------------------------------------------------
%  PSO options
% ------------------------------------------------------------------
psoOpts = optimoptions('particleswarm', ...
    'Display', 'iter', ...
    'UseParallel', true, ...
    'SwarmSize', 60, ...
    'MaxIterations', 200, ...
    'MaxStallIterations', 30, ...
    'FunctionTolerance', 1e-6, ...
    'HybridFcn', []);

%% ------------------------------------------------------------------
%  PSO optimization
% ------------------------------------------------------------------
rng(2024, 'twister');

fprintf('\nPSO joint fit: %d parameters, %d data residuals.\n', nP, cfg.nRes);
fprintf('Parallel: %d workers, swarm size = %d.\n', ...
        pool.NumWorkers, psoOpts.SwarmSize);

[q_pso, fval, exitflag, psoOutput] = particleswarm( ...
    @(q) objective_pso(q, base, cfg), nP, q_lb, q_ub, psoOpts);

q_best = q_pso(:);
p_best = q_best .* base_vals;

iterations = psoOutput.iterations;
if isfield(psoOutput, 'funccount')
    funcCount = psoOutput.funccount;
elseif isfield(psoOutput, 'funcCount')
    funcCount = psoOutput.funcCount;
else
    funcCount = NaN;
end

%% ------------------------------------------------------------------
%  Re-evaluate the best point and compute R2 / loss
% ------------------------------------------------------------------
[res_best, sim_best, ok_best, Y_best] = fit_residual(q_best, base, cfg);
if ~ok_best
    error('run_fit:invalidBest', ...
          'The best PSO parameter set produces a non-physical simulation.');
end

R2        = 1 - sum((sim_best - data).^2, 2) ./ TSS;   % 4x1
mean_loss = mean(1 - R2);
resnorm   = sum(res_best.^2);

beta_gap = p_best(cfg.i_beta_Q) - p_best(cfg.i_beta_O);
if beta_gap <= 0
    error('run_fit:betaOrder', ...
        'Final solution violates beta_Q > beta_O (gap = %.3g).', beta_gap);
end

if mean_loss >= 1e5 || ~isfinite(mean_loss)
    error('run_fit:badFit', ...
        'PSO returned a penalized/non-finite solution (mean loss = %.6g).', mean_loss);
end

%% ------------------------------------------------------------------
%  Build the saved parameter structure (without treatment A/B fields)
% ------------------------------------------------------------------
bestPar = base;
for i = 1:nP
    bestPar.(param_names{i}) = p_best(i);
end
bestPar = rmfield(bestPar, {'A', 'B'});   % keep the saved struct free of treatment fields

% Struct containing exactly the 19 fitted parameters.
fitted = struct();
for i = 1:nP
    fitted.(param_names{i}) = p_best(i);
end

%% ------------------------------------------------------------------
%  Save results
% ------------------------------------------------------------------
save(fullfile(resDir, 'fitted_params.mat'), ...
    'fitted', 'p_best', 'q_best', 'param_names', 'base_vals', 'lb', 'ub', ...
    'q_lb', 'q_ub', 'R2', 'mean_loss', 'exitflag', 'iterations', 'funcCount', ...
    'resnorm', 'fval', 'sim_best', 'Y_best', 'bestPar', 'day', 'data', ...
    't', 'h', 'scale', 'idx', 'beta_gap', 'psoOutput');

write_summary_csv(fullfile(resDir, 'fit_summary.csv'), ...
    param_names, base_vals, lb, ub, p_best, R2, mean_loss, ...
    exitflag, iterations, funcCount);

% Export every quantity that the two fit-related figures need.
export_fit_data();

%% ------------------------------------------------------------------
%  Console summary
% ------------------------------------------------------------------
fprintf('\nPSO best result\n');
fprintf('  mean loss = %.8g (fval = %.8g)\n', mean_loss, fval);
for k = 1:numel(armA)
    fprintf('  R2(arm%d)  = %.8f\n', k, R2(k));
end
fprintf('  beta_O = %.6g, beta_Q = %.6g, beta_Q-beta_O = %.6g\n', ...
        p_best(cfg.i_beta_O), p_best(cfg.i_beta_Q), beta_gap);
fprintf('  exitflag=%d, iterations=%d, funcCount=%d\n', ...
        exitflag, iterations, funcCount);
fprintf('  results saved to: %s\n', resDir);
fprintf('  figure data written to: %s\n', fullfile(rootDir, 'Figure'));

end

%% ==================================================================
%  Local helper functions
% ==================================================================

function write_experiment_csv(csvPath, day, data)
%WRITE_EXPERIMENT_CSV  Save the 4x7 observations next to the .mat file.

fid = fopen(csvPath, 'w', 'n', 'UTF-8');
if fid < 0
    error('run_fit:fileOpen', 'Cannot open %s for writing.', csvPath);
end
fprintf(fid, 'day,arm1,arm2,arm3,arm4\n');
for j = 1:numel(day)
    fprintf(fid, '%.10g,%.10g,%.10g,%.10g,%.10g\n', ...
        day(j), data(1, j), data(2, j), data(3, j), data(4, j));
end
fclose(fid);

end

function write_summary_csv(csvPath, param_names, base_vals, lb, ub, ...
                           p_best, R2, mean_loss, exitflag, iterations, funcCount)
%WRITE_SUMMARY_CSV  Parameter table with fit statistics.

fid = fopen(csvPath, 'w', 'n', 'UTF-8');
if fid < 0
    error('run_fit:fileOpen', 'Cannot open %s for writing.', csvPath);
end

fprintf(fid, '%s\n', ...
    'param,base,lb,ub,best,R2_arm1,R2_arm2,R2_arm3,R2_arm4,mean_loss,exitflag,iterations,funcCount');

for i = 1:numel(param_names)
    fprintf(fid, ...
        '%s,%.12g,%.12g,%.12g,%.12g,%.8f,%.8f,%.8f,%.8f,%.8f,%d,%d,%d\n', ...
        param_names{i}, base_vals(i), lb(i), ub(i), p_best(i), ...
        R2(1), R2(2), R2(3), R2(4), mean_loss, ...
        exitflag, iterations, funcCount);
end

fclose(fid);

end
