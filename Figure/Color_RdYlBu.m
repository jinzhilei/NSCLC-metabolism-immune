function cmap = Color_RdYlBu(nColors)
%COLOR_RDYLBu  Interpolate a red-yellow-blue diverging color map.
%
%   cmap = Color_RdYlBu(nColors)
%
%   Plotting-only helper shared by all Figure/figN.m scripts.

if nargin < 1
    nColors = 256;
end

pos = (0:0.1:1)';

rgb = [165,   0,  38;
       215,  48,  39;
       244, 109,  67;
       253, 174,  97;
       254, 224, 139;
       255, 255, 191;
       224, 243, 248;   % light blue
       171, 217, 233;   % sky blue
       116, 173, 209;   % medium blue
        69, 117, 180;   % deep blue
        49,  54, 149] / 255;   % dark blue

rgb = flipud(rgb);
xi  = linspace(0, 1, nColors)';

cmap = interp1(pos, rgb, xi, 'pchip');

end
