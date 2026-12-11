function [par, md] = parameter_basis()
%PARAMETER_BASIS  Load fitted parameters and fixed model constants.
%
%   [par, md] = parameter_basis()
%
%   par : parameters sampled in the sensitivity analysis
%   md  : fixed model/treatment constants that are not sampled
%
%   The fitted parameter file is located with an absolute path derived from
%   this file, so the function works regardless of the current folder.
%   No global variables are used.

% thisDir   : this module folder ("2. Model_sensitivity"), where outputs live
% rootDir   : the project folder that contains "1. basic", "2. Model_sensitivity", ...
moduleDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(moduleDir);

fitFile = fullfile(rootDir, '1. basic', 'results', 'fitted_params.mat');
if ~exist(fitFile, 'file')
    error('parameter_basis:missingFile', ...
        'Cannot find fitted parameter file: %s', fitFile);
end

S = load(fitFile, 'bestPar');
if ~isfield(S, 'bestPar')
    error('parameter_basis:missingBestPar', ...
        'The fitted parameter file does not contain "bestPar".');
end
bestPar = S.bestPar;

% Fixed fields are not sampled in the PRCC analysis.
fixed_names = {'K_A', 'd_A', 'd_B', 'alpha_PB', 'n', 't_o', 't_l', 'A', 'B'};
for i = 1:numel(fixed_names)
    if isfield(bestPar, fixed_names{i})
        bestPar = rmfield(bestPar, fixed_names{i});
    end
end

par = bestPar;

% Fixed model and treatment constants used by Euler.m.
md = struct( ...
    'K_A',     1500, ...
    'd_A',     4, ...
    'd_B',     0.2, ...
    'alpha_PB', 2e6, ...
    'n',       4, ...
    't_o',     [], ...
    't_l',     [], ...
    'A',       0, ...
    'B',       0);

% Keep parameters.mat for the legacy Sobol script.
% Outputs belong to this module, not to the project root.
dataDir = fullfile(moduleDir, 'data_prcc');
if ~exist(dataDir, 'dir'), mkdir(dataDir); end

param_names  = fieldnames(par);
param_values = cellfun(@(name) par.(name), param_names);
save(fullfile(dataDir, 'parameters.mat'), 'param_names', 'param_values');

end