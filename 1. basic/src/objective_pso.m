function cost = objective_pso(q, base, cfg)
%OBJECTIVE_PSO  Scalar objective for particleswarm.
%
%   cost = objective_pso(q, base, cfg)
%
%   q    : 19x1 scaled parameter vector, q_i = p_i / base_i
%   base : base parameter struct from parameter_basis
%   cfg  : configuration struct used by fit_residual
%
%   The physical parameters are p_i = q_i * base_i.  The inequality
%   beta_Q > beta_O is enforced here as a hard penalty: any particle with
%   beta_Q <= beta_O receives cost = 1e6.  Non-finite or non-physical
%   simulations also receive cost = 1e6.

q = q(:);

%% Physical beta values (constraint check before simulation)
beta_O_phys = q(cfg.i_beta_O) * base.beta_O;
beta_Q_phys = q(cfg.i_beta_Q) * base.beta_Q;

if beta_Q_phys <= beta_O_phys
    cost = 1e6;
    return;
end

%% Data misfit: L = mean_k(1-R2_k) = sum(res.^2) / nArm
[res, ~, ok] = fit_residual(q, base, cfg);
if ~ok || any(~isfinite(res))
    cost = 1e6;
    return;
end

cost = sum(res.^2) / cfg.nArm;

if ~isfinite(cost)
    cost = 1e6;
end

end
