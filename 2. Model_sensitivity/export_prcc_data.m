function export_prcc_data()
%EXPORT_PRCC_DATA  Write the data consumed by Figure/fig2.m.
%
%   Called at the end of PRCC.m.  All quantities that Figure/fig2.m used to
%   derive itself (sorting and linear trend lines) are computed here once.
%
%   Outputs
%       Figure/fig2/data/prcc_bars.dat
%           rank, param_index, prcc
%       Figure/fig2/data/prcc_scatter.dat
%           slot, param_index, sample_value, model_output, fit_value, prcc

moduleDir = fileparts(mfilename('fullpath'));
rootDir   = fileparts(moduleDir);
figRoot   = fullfile(rootDir, 'Figure');

addpath(figRoot);
cleanupPath = onCleanup(@() rmpath(figRoot));

resultFile = fullfile(moduleDir, 'data_prcc', 'prcc_results.mat');
if ~exist(resultFile, 'file')
    error('export_prcc_data:missingFile', ...
        'Cannot find %s. Run PRCC.m first.', resultFile);
end

R = load(resultFile);
prcc  = R.prcc(:);
names = R.param_names;
n     = numel(prcc);

if numel(names) ~= n
    error('export_prcc_data:sizeMismatch', ...
        'param_names and PRCC have different lengths.');
end

%% Sorted bars (descending PRCC, exactly as the old plot did)
[~, order] = sort(prcc, 'descend');
rank       = (1:n).';
bars       = [rank, order, prcc(order)];

write_dat(fullfile(figRoot, 'fig2', 'data', 'prcc_bars.dat'), ...
    {'rank', 'param_index', 'prcc'}, bars);

%% Scatter panels: top four and bottom four ranked parameters
which_idx = [1 2 3 4 n-3 n-2 n-1 n];
rows = zeros(0, 6);
for k = 1:numel(which_idx)
    idx   = order(which_idx(k));
    x     = R.LHS(:, idx);
    y     = R.D(:);
    coeff = polyfit(x, y, 1);
    y_hat = polyval(coeff, x);

    rows = [rows; ...
        k * ones(numel(x), 1), ...
        idx * ones(numel(x), 1), ...
        x(:), y(:), y_hat(:), prcc(idx) * ones(numel(x), 1)]; %#ok<AGROW>
end

write_dat(fullfile(figRoot, 'fig2', 'data', 'prcc_scatter.dat'), ...
    {'slot', 'param_index', 'sample_value', 'model_output', ...
     'fit_value', 'prcc'}, rows);

end
