function y = Euler_fit(t_vec, x0, m, h, par)
%EULER_FIT  Explicit forward-Euler integrator used by the fitting code.
%
%   y = Euler_fit(t_vec, x0, m, h, par)
%
%   t_vec : 1xN time grid (uniform, spacing h)
%   x0    : m x 1 initial state
%   m     : number of states (kept for interface compatibility)
%   h     : Euler step
%   par   : complete parameter struct, passed unchanged to model_fit
%
%   The model right-hand side is model_fit(t,x,par); parameter_basis is NOT
%   called here, so no parameter is ever reset during a fit.

t_vec = t_vec(:).';
n = numel(t_vec);

y = zeros(m, n);
y(:, 1) = x0(:);

for i = 1:n-1
    y(:, i+1) = y(:, i) + h * model_fit(t_vec(i), y(:, i), par);
end

end
