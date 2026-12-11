function [res, sim, ok, Y] = fit_residual(q, base, cfg)
%FIT_RESIDUAL  Normalized data residual vector for the four-arm joint fit.
%
%   [res, sim, ok, Y] = fit_residual(q, base, cfg)
%
%   q    : 19x1 vector of scaled parameters, q_i = p_i / base_i
%   base : base parameter struct returned by parameter_basis (called once)
%   cfg  : struct with fields
%            data, day, t, h, idx, x0, m, armA, armB, scale,
%            TSS, sqrtTSS, nRes, nArm, param_names
%
%   res  : 28x1 normalized data residual, grouped by treatment arm
%   sim  : 4x7 simulated tumor volumes at the observation times
%   ok   : false when the simulation is non-finite or non-physical
%   Y    : 4x1 cell of full 9xN state trajectories (used by the data exporter)
%
%   If a simulation contains NaN/Inf or a negative state, a large residual
%   (1e6*ones) is returned.  The model equations themselves are not changed.
%   The inequality beta_Q > beta_O is enforced in objective_pso.m.

q = q(:);
nP = numel(cfg.param_names);
if numel(q) ~= nP
    error('fit_residual:qSize', 'q must have %d elements.', nP);
end

%% Expand scaled parameters: p_i = q_i * base_i
par = base;
for i = 1:nP
    par.(cfg.param_names{i}) = q(i) * base.(cfg.param_names{i});
end

nArm = numel(cfg.armA);
nDay = numel(cfg.day);

sim = nan(nArm, nDay);
Y   = cell(nArm, 1);
ok  = true;

for k = 1:nArm
    par.A = cfg.armA(k);
    par.B = cfg.armB(k);

    y = Euler_fit(cfg.t, cfg.x0, cfg.m, cfg.h, par);
    Y{k} = y;

    % Reject non-finite or non-physical trajectories.  The tolerance only
    % removes floating-point round-off around zero; real negative values are
    % still rejected.
    if any(~isfinite(y(:))) || any(y(:) < -1e-8) || any(abs(y(:)) > 1e15)
        ok  = false;
        res = 1e6 * ones(cfg.nRes, 1);
        sim = [];
        Y   = {};
        return;
    end

    v = y(3, cfg.idx) * cfg.scale;   % V = (O+Q) * 2.572e-6 / 0.37
    if any(~isfinite(v)) || any(v < 0)
        ok  = false;
        res = 1e6 * ones(cfg.nRes, 1);
        sim = [];
        Y   = {};
        return;
    end

    sim(k, :) = v;
end

%% Each arm has equal weight: (sim_k - data_k) / sqrt(TSS_k)
res = zeros(cfg.nRes, 1);
for k = 1:nArm
    res((k-1)*nDay + (1:nDay)) = ...
        (sim(k, :) - cfg.data(k, :)) ./ cfg.sqrtTSS(k);
end

end
