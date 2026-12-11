function S = LHS(n_samples, n_dims, bounds)
%LHS  Generate independent Latin hypercube samples within parameter bounds.
%
%   S = LHS(n_samples, n_dims, bounds)
%
%   n_samples : number of samples
%   n_dims    : number of parameters
%   bounds    : n_dims x 2 matrix [lower, upper]; pass [] for [0,1]

S = zeros(n_samples, n_dims);
edges = linspace(0, 1, n_samples + 1);

for i = 1:n_dims
    S(:, i) = edges(1:n_samples)' + ...
        rand(n_samples, 1) * (edges(2) - edges(1));
    S(:, i) = S(randperm(n_samples), i);
end

if ~isempty(bounds)
    if size(bounds, 1) ~= n_dims || size(bounds, 2) ~= 2
        error('LHS:badBounds', ...
            'bounds must be an n_dims-by-2 matrix.');
    end
    low  = bounds(:, 1)';
    high = bounds(:, 2)';
    S = low + S .* (high - low);
end

end
