function s = LHS_Call(xmin, xmean, xmax, xsd, nsample, distrib, threshold)
%LHS_CALL  Latin hypercube sampling without correlation.
%
%   s = LHS_Call(xmin, xmean, xmax, xsd, nsample, distrib, threshold)
%
%   distrib = 'unif' : uniform LHS on [xmin, xmax]
%   distrib = 'norm' : normal LHS with mean xmean and std xsd
%
%   threshold : use log-scale uniform sampling when xmax/xmin >= threshold.
%
%   The method follows Stein (1987), Technometrics 29:143-151.

if nargin < 7
    threshold = 1e20;
end

if nsample == 1
    s = xmean;
    return;
end

xmin = xmin(:).';
xmax = xmax(:).';

if strcmpi(distrib, 'norm')
    xmean = xmean(:).';
    xsd   = xsd(:).';
    nvar  = numel(xmean);

    ran = rand(nsample, nvar);
    s   = zeros(nsample, nvar);

    for j = 1:nvar
        idx = randperm(nsample);
        P   = (idx' - ran(:, j)) / nsample;
        P   = min(max(P, eps), 1 - eps);
        s(:, j) = xmean(j) + sqrt(2) * erfinv(2 * P - 1) .* xsd(j);
    end

elseif strcmpi(distrib, 'unif')
    nvar = numel(xmin);
    if numel(xmax) ~= nvar
        error('LHS_Call:sizeMismatch', ...
            'xmin and xmax must have the same number of elements.');
    end

    ran = rand(nsample, nvar);
    s   = zeros(nsample, nvar);

    for j = 1:nvar
        idx = randperm(nsample);
        P   = (idx' - ran(:, j)) / nsample;

        if xmin(j) == 0
            xmin(j) = 1e-300;
        end

        if (xmax(j) / xmin(j)) < threshold
            s(:, j) = xmin(j) + P .* (xmax(j) - xmin(j));
        else
            s(:, j) = exp(log(xmin(j)) + ...
                P .* (log(xmax(j)) - log(xmin(j))));
        end
    end

else
    error('LHS_Call:unknownDistribution', ...
        'Unknown distribution "%s". Use "norm" or "unif".', distrib);
end

end