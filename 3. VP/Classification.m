function Classification(trajectory_dir)
%CLASSIFICATION  Label selected mice by median endpoint tumor burden.

currentDir = fileparts(mfilename('fullpath'));
dataDir    = fullfile(currentDir, 'data');
if nargin < 1
    trajectory_dir = fullfile(dataDir, 'trajectories');
end

S = load(fullfile(dataDir, 'Number_VP_patients.mat'), 'SampleLabel');
Index = S.SampleLabel(:);
n_selected = numel(Index);
scale = 2.572e-6 / 0.37;
Tumor = zeros(n_selected, 1);
tumor = zeros(36,n_selected);
for i = 1:n_selected
    mouseFile = fullfile(trajectory_dir, ...
        sprintf('mouse_%d.mat', Index(i)));
    R = load(mouseFile, 'y');
    Tumor(i) = R.y(end, 3);
    tumor(:,i) = R.y(:, 3) * scale;
end

median_tumor = median(Tumor);
response_label = double(Tumor <= median_tumor);

save(fullfile(dataDir, 'Res.mat'), 'response_label');
% Variable name must stay "tumor": summarize_vp.m writes the same variable
% and the data exporter / Figure/fig4.m consume it.
save(fullfile(dataDir, 'tumor.mat'), 'tumor');
end
