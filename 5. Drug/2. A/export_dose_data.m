function export_dose_data()
%EXPORT_DOSE_DATA  Write the data consumed by Figure/fig6.m.
%
%   Called at the end of 5. Drug/2. A/solve.m after data_P.m.
%   The relative-to-SOC values and the HSA synergy surface are computed here.
%
%   Output (Figure/fig6/data/dose_response_grid.dat)
%       oxamate_ug, pembrolizumab_ug,
%       tumor_rel_soc, O_rel_soc, Q_rel_soc, hsa
%
%   The plotting script reshapes and transposes the long table
%   (format conversion only).

doseDir = fileparts(mfilename('fullpath'));
drugDir = fileparts(doseDir);
rootDir = fileparts(drugDir);
figRoot = fullfile(rootDir, 'Figure');

addpath(figRoot);
cleanupPath = onCleanup(@() rmpath(figRoot));

S = load(fullfile(doseDir, 'data', 'drug_summary.mat'));
Tumor = S.Tumor;
O     = S.O;
Q     = S.Q;

%% Standard of care and blank control
N0_blank = Tumor(1, 1);
N0_soc   = Tumor(11, 11);
O_soc0   = O(11, 11);
Q_soc0   = Q(11, 11);

%% Relative to standard of care
Tumor_soc = (Tumor - N0_soc) / N0_soc;
O_soc     = (O - O_soc0) / O_soc0;
Q_soc     = (Q - Q_soc0) / Q_soc0;

%% HSA synergy model (based on the blank control)
B_obs = Tumor / N0_blank;
B_t   = Tumor(:, 1) / N0_blank;
B_p   = Tumor(1, :) / N0_blank;
[g_t, g_p] = ndgrid(B_t, B_p);
B_exp_hsa  = min(g_t, g_p);
S_hsa      = B_exp_hsa - B_obs;

xvalues = (0:0.1:2) * 200;   % pembrolizumab dose (columns)
yvalues = (0:0.1:2) * 6000;  % oxamate dose (rows)
n = numel(xvalues);

rows = zeros(n * n, 6);
r = 0;
for a = 1:n
    for b = 1:n
        r = r + 1;
        rows(r, :) = [yvalues(a), xvalues(b), ...
                      Tumor_soc(a, b), O_soc(a, b), Q_soc(a, b), ...
                      S_hsa(a, b)];
    end
end

write_dat(fullfile(figRoot, 'fig6', 'data', 'dose_response_grid.dat'), ...
    {'oxamate_ug', 'pembrolizumab_ug', ...
     'tumor_rel_soc', 'O_rel_soc', 'Q_rel_soc', 'hsa'}, rows);

end
