function [data, header] = read_dat(filePath)
%READ_DAT  Read a .dat file written by write_dat.
%
%   [data, header] = read_dat(filePath)
%
%   data   : numeric matrix (empty when the file has no data rows)
%   header : cell array of column names from the leading "# " line

if ~exist(filePath, 'file')
    error('read_dat:missing', ...
        'Cannot find %s. Run the corresponding calculation script first.', ...
        filePath);
end

fid = fopen(filePath, 'r', 'n', 'UTF-8');
if fid < 0
    error('read_dat:open', 'Cannot open %s for reading.', filePath);
end
firstLine = fgetl(fid);
fclose(fid);

if ~ischar(firstLine) || ~strncmp(firstLine, '#', 1)
    error('read_dat:header', '%s does not start with a "#" header.', filePath);
end
header = strsplit(strtrim(firstLine(2:end)), sprintf('\t'));

data = readmatrix(filePath, 'CommentStyle', '#', 'Delimiter', '\t');

end
