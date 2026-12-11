function select_par()
%SELECT_PAR  Save selected virtual-mouse parameter distributions.

currentDir = fileparts(mfilename('fullpath'));
dataDir    = fullfile(currentDir, 'data');

I = load(fullfile(dataDir, 'Number_VP_patients.mat'), 'SampleLabel');
Index = I.SampleLabel(:);

P = load(fullfile(dataDir, 'VP_model_parameter.mat'), 'samples');
samples = P.samples;

selected = samples(Index, :);
if isempty(selected)
    error('select_par:noMice', ...
        'No virtual mice passed screening; inspect the tumor interval.');
end

n_params = size(samples, 2);

[f, xi] = ksdensity(selected(:, 1));
n_grid = numel(xi);
density_bands = zeros(2 * n_params, n_grid);
density_bands(1, :) = xi(:).';
density_bands(2, :) = f(:).';

for i = 2:n_params
    [f, xi] = ksdensity(selected(:, i));
    if numel(xi) ~= n_grid
        error('select_par:gridMismatch', ...
            'ksdensity returned inconsistent grid sizes.');
    end
    density_bands(2*i - 1, :) = xi(:).';
    density_bands(2*i, :)     = f(:).';
end

save(fullfile(dataDir, 'parameter.mat'), 'density_bands');

end
