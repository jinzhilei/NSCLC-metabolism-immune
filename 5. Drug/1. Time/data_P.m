function data_P()
%DATA_P  Aggregate endpoint tumor/O/Q states across timing regimens.
%
%   Saves one compact summary:
%       data/drug_summary.mat  (Tumor, O, Q, sample)

currentDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(currentDir, 'data');
immuneDir = fullfile(dataDir, 'immune');

I = load(fullfile(currentDir, '..', '..', '3. VP', 'data', ...
    'Number_VP_patients.mat'), 'SampleLabel');
sample = numel(I.SampleLabel);
if sample == 0
    error('data_P:emptyCohort', ...
        'The selected virtual-mouse cohort is empty.');
end

n_timing = numel(-6:2:6);
Tumor = zeros(n_timing, n_timing);
O = zeros(n_timing, n_timing);
Q = zeros(n_timing, n_timing);

for a = 1:n_timing
    for b = 1:n_timing
        R = load(fullfile(immuneDir, ...
            sprintf('regimen_%d_%d.mat', a, b)), 'states');
        if size(R.states, 1) ~= sample || size(R.states, 2) ~= 3
            error('data_P:badRegimen', ...
                'Regimen %d/%d has unexpected dimensions. Rerun solve.', a, b);
        end
        Tumor(a, b) = mean(R.states(:, 1));
        O(a, b) = mean(R.states(:, 2));
        Q(a, b) = mean(R.states(:, 3));
    end
end

save(fullfile(dataDir, 'drug_summary.mat'), 'Tumor', 'O', 'Q', 'sample');

end
