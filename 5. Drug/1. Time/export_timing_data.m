function export_timing_data()
%EXPORT_TIMING_DATA  Write the data consumed by Figure/fig6.m.
%
%   Called at the end of 5. Drug/1. Time/solve.m after data_P.m.
%   The relative-to-standard-of-care transformation is done here.
%
%   Output (Figure/fig6/data/drug_timing_grid.dat)
%       first_oxamate_day, first_pembrolizumab_day,
%       tumor_rel, O_rel, Q_rel
%
%   Each grid row is one oxamate schedule and each grid column is one
%   pembrolizumab schedule; the plotting script reshapes and transposes the
%   long table (format conversion only).

timeDir = fileparts(mfilename('fullpath'));
drugDir = fileparts(timeDir);
rootDir = fileparts(drugDir);
figRoot = fullfile(rootDir, 'Figure');

addpath(figRoot);
cleanupPath = onCleanup(@() rmpath(figRoot));

S = load(fullfile(timeDir, 'data', 'drug_summary.mat'));
Tumor = S.Tumor;
O     = S.O;
Q     = S.Q;

Tumor_1 = (Tumor - Tumor(4, 4)) / Tumor(4, 4);
O_1     = (O - O(4, 4)) / O(4, 4);
Q_1     = (Q - Q(4, 4)) / Q(4, 4);

xvalues = 9:2:21;   % first pembrolizumab dose (columns)
yvalues = 9:2:21;   % first oxamate dose (rows)
n = numel(xvalues);

rows = zeros(n * n, 5);
r = 0;
for a = 1:n
    for b = 1:n
        r = r + 1;
        rows(r, :) = [yvalues(a), xvalues(b), ...
                      Tumor_1(a, b), O_1(a, b), Q_1(a, b)];
    end
end

write_dat(fullfile(figRoot, 'fig6', 'data', 'drug_timing_grid.dat'), ...
    {'first_oxamate_day', 'first_pembrolizumab_day', ...
     'tumor_rel', 'O_rel', 'Q_rel'}, rows);

end
