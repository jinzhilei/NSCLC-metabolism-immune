function summarize_vp(trajectory_dir)
%SUMMARIZE_VP  Save tumor-volume trajectories for the selected cohort.
%
%   Writes data/tumor.mat with the variable name "tumor" (n_time x n_mice),
%   the same name and layout produced by Classification.m, so that the two
%   scripts can run in any order without breaking the data exporter.

currentDir = fileparts(mfilename('fullpath'));
dataDir    = fullfile(currentDir, 'data');
if nargin < 1
    trajectory_dir = fullfile(dataDir, 'trajectories');
end

S = load(fullfile(dataDir, 'Number_VP_patients.mat'), 'SampleLabel');
Index = S.SampleLabel(:);
if isempty(Index)
    error('summarize_vp:noMice', ...
        'No virtual mice passed the screening criteria.');
end

% Determine trajectory length from the first selected mouse.
firstFile = fullfile(trajectory_dir, ...
    sprintf('mouse_%d.mat', Index(1)));
first = load(firstFile, 'y');
n_time = size(first.y, 1);

scale = 2.572e-6 / 0.37;
tumor = zeros(n_time, numel(Index));

for i = 1:numel(Index)
    mouseFile = fullfile(trajectory_dir, ...
        sprintf('mouse_%d.mat', Index(i)));
    R = load(mouseFile, 'y');
    tumor(:, i) = R.y(:, 3) * scale;
end

% Figure/fig4.m assumes a daily grid from day 0 to day 35.
if n_time ~= 36
    error('summarize_vp:badTimeGrid', ...
        'Expected 36 daily rows (day 0-35) in the trajectories, found %d.', ...
        n_time);
end

save(fullfile(dataDir, 'tumor.mat'), 'tumor');

end
