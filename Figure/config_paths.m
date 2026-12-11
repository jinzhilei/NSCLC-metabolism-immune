function cfg = config_paths()
%CONFIG_PATHS  Single source of truth for all figure/data paths.
%
%   cfg = config_paths()
%
%   Every path is derived from the location of this file, so the scripts work
%   from any current working directory.
%
%   cfg.figureRoot  : the Figure/ folder
%   cfg.projectRoot : the project root (parent of Figure/)
%   cfg.sharedData  : Figure/shared/data (data used by more than one figure)

figureRoot = fileparts(mfilename('fullpath'));

cfg = struct();
cfg.figureRoot  = figureRoot;
cfg.projectRoot = fileparts(figureRoot);
cfg.sharedData  = fullfile(figureRoot, 'shared', 'data');

end
