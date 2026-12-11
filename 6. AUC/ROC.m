function ROC()
%ROC  Assemble the day-22 biomarkers for the response analysis.
%
%   The sample grid of 3. VP/solve_ODE.m is 0:1:35, so row 23 is day 22.
%   All paths are derived from this file's location; the function can be
%   started from any working directory.
%
%   Outputs
%       VP_immune/immune.mat
%       VP_immune/AUC_results.mat
%       Figure/fig7/data/*.dat

currentDir = fileparts(mfilename('fullpath'));
vpDataDir  = fullfile(currentDir, '..', '3. VP', 'data');
outDir     = fullfile(currentDir, 'VP_immune');
if ~exist(outDir, 'dir'), mkdir(outDir); end

index_data = load(fullfile(vpDataDir, 'Number_VP_patients.mat'), 'SampleLabel');
Index = index_data.SampleLabel(:);
sample = numel(Index);
if sample == 0, error('ROC:emptyCohort', 'The selected virtual-mouse cohort is empty.'); end

% Columns: Th, Tr, Tc, G, E, Th/Tr, Tr/Tc, Th/Tc.
T = zeros(sample,8);
for i = 1:sample
    file = fullfile(vpDataDir, 'trajectories', ...
        ['mouse_' num2str(Index(i)) '.mat']);
    result = load(file,'y');
    state = result.y(23,:); % day 22 on the daily output grid (day 0 is row 1)
    T(i,:) = [state(5), state(6), state(7),state(8),state(9) ...
        state(5)/state(6), state(6)/state(7), state(5)/state(7)];
end

save(fullfile(outDir, 'immune.mat'), 'T', 'Index');
export_auc_data();

end
