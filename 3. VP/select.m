function select(trajectory_dir)
%SELECT  Retain virtual mice matching the observed day-31 tumor interval.

currentDir = fileparts(mfilename('fullpath'));
dataDir    = fullfile(currentDir, 'data');
if nargin < 1
    trajectory_dir = fullfile(dataDir, 'trajectories');
end

S = load(fullfile(dataDir, 'VP_model_parameter.mat'), 'samples');
n_samples = size(S.samples, 1);

lower_volume = 142.99;
upper_volume = 214.63;
screening_day = 31;
screening_index = screening_day + 1;   
scale = 2.572e-6 / 0.37;

is_selected = false(n_samples, 1);

for i = 1:n_samples
    mouseFile = fullfile(trajectory_dir, ...
        sprintf('mouse_%d.mat', i));
    R = load(mouseFile, 'y');
    volume = R.y(screening_index, 3) * scale;
    is_selected(i) = volume >= lower_volume && volume <= upper_volume;
end

SampleLabel = find(is_selected);
if isempty(SampleLabel)
    error('select:noMice', ...
        'No virtual mice met the tumor-volume interval [%.2f, %.2f] mm^3.', ...
        lower_volume, upper_volume);
end

save(fullfile(dataDir, 'Number_VP_patients.mat'), 'SampleLabel');

end
