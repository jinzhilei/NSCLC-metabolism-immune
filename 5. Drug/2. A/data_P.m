function data_P()
%DATA_P  Aggregate endpoint tumor/O/Q states across dose regimens.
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

n_doses = numel(0:0.1:2);
Tumor = zeros(n_doses, n_doses);
O = zeros(n_doses, n_doses);
Q = zeros(n_doses, n_doses);

for a = 1:n_doses
    for b = 1:n_doses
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
