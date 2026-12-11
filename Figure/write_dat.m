function write_dat(filePath, header, data)
%WRITE_DAT  Write a numeric matrix as a tab-separated .dat file.
%
%   write_dat(filePath, header, data)
%
%   filePath : destination file, e.g. Figure/fig1/data/fit_trajectories.dat
%   header   : cell array of column names (written after a leading "# ")
%   data     : numeric matrix, one row per record
%
%   Values are written with 17 significant digits, which round-trips every
%   IEEE-754 double exactly, so re-reading the file does not change results.

if nargin ~= 3
    error('write_dat:args', 'Usage: write_dat(filePath, header, data)');
end
if ischar(header)
    header = {header};
end
if size(data, 2) ~= numel(header)
    error('write_dat:headerSize', ...
        'Header has %d names but data has %d columns.', ...
        numel(header), size(data, 2));
end

outDir = fileparts(filePath);
if ~isempty(outDir) && ~exist(outDir, 'dir')
    mkdir(outDir);
end

fid = fopen(filePath, 'w', 'n', 'UTF-8');
if fid < 0
    error('write_dat:open', 'Cannot open %s for writing.', filePath);
end
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, '# %s\n', strjoin(header, sprintf('\t')));

for i = 1:size(data, 1)
    if size(data, 2) > 1
        fprintf(fid, '%.17g\t', data(i, 1:end-1));
        fprintf(fid, '%.17g\n', data(i, end));
    else
        fprintf(fid, '%.17g\n', data(i, 1));
    end
end

end
