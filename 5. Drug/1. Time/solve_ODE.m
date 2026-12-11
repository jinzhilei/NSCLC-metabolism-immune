function state = solve_ODE(M_j, t_oxamate, t_pembrolizumab, ...
    dose_oxamate, dose_pembrolizumab, t_start, t_end, p, x0)
%SOLVE_ODE  Return one mouse's endpoint state under a shifted schedule.
%
%   M_j : 1x6 sampled parameters in the order
%         [beta_O, beta_Q, rho_OQ, rho_QO, K_A, alpha_PB]
%
%   C_M, eta_O and eta_Q remain at the values supplied in p.

p.beta_O   = M_j(1);
p.beta_Q   = M_j(2);
p.rho_OQ   = M_j(3);
p.rho_QO   = M_j(4);
p.K_A      = M_j(5);
p.alpha_PB = M_j(6);

times = (t_start:1:t_end).';
opts  = odeset('RelTol', 1e-7, 'AbsTol', 1e-9);

[~, trajectory] = ode15s(@(t, x) model_rhs(t, x, p, ...
    t_oxamate, t_pembrolizumab, dose_oxamate, dose_pembrolizumab), ...
    times, x0(:), opts);

state = trajectory(end, :);

end
