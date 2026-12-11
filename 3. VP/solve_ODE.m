function y = solve_ODE(M_j, t_start, t_end, par, x0)
%SOLVE_ODE  Simulate one virtual mouse from a sampled parameter row.
%
%   y = solve_ODE(M_j, t_start, t_end, par, x0)
%
%   M_j : 1x6 sampled parameters in the order
%         [beta_O, beta_Q, rho_OQ, rho_QO, K_A, alpha_PB]
%   par : complete parameter struct (A/B, d_A/d_B, t_o/t_l, etc.)
%   x0  : initial state, passed explicitly from solve.m
%
%   No global variables and no addpath calls are used.

% Map sampled parameters to model fields.
par.beta_O   = M_j(1);
par.beta_Q   = M_j(2);
par.rho_OQ   = M_j(3);
par.rho_QO   = M_j(4);
par.K_A      = M_j(5);
par.alpha_PB = M_j(6);

times = (t_start:1:t_end).';
opts  = odeset('RelTol', 1e-7, 'AbsTol', 1e-9);

[~, y] = ode15s(@(t, x) model(t, x, par), times, x0(:), opts);

end

function dx = model(t, x, par)
%MODEL  Right-hand side of the virtual-patient model.

O   = x(1);  Q   = x(2);  C   = x(3);  D   = x(4);
T_h = x(5);  T_r = x(6);  T_c = x(7);  G = x(8);  E = x(9);

dx = zeros(9, 1);

%% Cytokines (quasi-steady state)
I_2     = par.delta_I2Th     * T_h / par.d_I2;
I_10    = (par.delta_I10T_r  * T_r + par.delta_I10C  * C) / par.d_I10;
I_12    =  par.delta_I12D    * D   / par.d_I12;
T_beta  = (par.delta_TbetaC  * C   + par.delta_TbetaTr * T_r) / par.d_Tbeta;
I_gamma = (par.delta_IgammaTh * T_h + par.delta_IgammaTc * T_c) / par.d_Igamma;

%% Drug concentrations
A = par.A * sum(exp(-par.d_A * (t - par.t_o(par.t_o <= t))));
B = par.B * sum(exp(-par.d_B * (t - par.t_l(par.t_l <= t))));

%% PD-1 / PD-L1 checkpoint
L   = par.rho_L * (T_h + T_c + par.var * C);
P   = par.rho_P * (T_h + T_c);
P_L = par.alpha_PL * P * L / (1 + par.alpha_PL * L + par.alpha_PB * B);
F   = 1 / (1 + P_L / par.K_PL);

%% Reusable powers and saturation terms
n     = par.n;
Gn    = G^n;
En    = E^n;
E1n   = par.E1^n;
Gminn = par.G_min^n;
KAn   = par.K_A^n;
KAnA  = KAn / (KAn + A^n);

KTHGn = par.K_THG^n;
KTREn = par.K_TRE^n;
KTCGn = par.K_TCG^n;
KTCEn = par.K_TCE^n;

denG   = par.alpha_G * G + par.alpha_E * E;
G_flux = par.alpha_G * G / (denG + par.K_G);
E_flux = par.alpha_E * E / (denG + par.K_E);
G_KG1  = G / (G + par.K_G1);

%% Glucose
dx(8) = par.theta_G * par.K_C1 / (par.K_C1 + C) ...
      - par.mu_O * G_flux * O ...
      - par.mu_G * KAnA * G_KG1 * Q ...
      - par.mu_Th * Gn / (Gn + KTHGn) * T_h ...
      - par.mu_Tc * Gn / (Gn + KTCGn) * T_c ...
      - par.d_G * G;

%% Effector cells
dx(9) = par.theta_E ...
      - par.mu_E * E_flux * O ...
      + 2 * KAnA * par.mu_G * G_KG1 * Q ...
      - par.mu_Tr * En / (En + KTREn) * T_r ...
      - par.d_E * E;

%% Tumor cells
R    = En / (En + E1n);
R_G  = Gn / (Gn + Gminn);
J    = par.rho_QO * R * Q - par.rho_OQ * R_G * O;

Phi_O = par.beta_O * (G_flux + E_flux);
Phi_Q = par.beta_Q * KAnA * G_KG1;

carrying = 1 - (O + Q) / par.C_M;

dx(1) = Phi_O * carrying * O + J - par.eta_O * T_c * O;
dx(2) = Phi_Q * carrying * Q - J - par.eta_Q * T_c * Q;
dx(3) = dx(1) + dx(2);

%% Dendritic cells
dx(4) = par.lambda_DC * C / (par.K_C + C) * par.D_0 - par.d_D * D;

%% T helper cells
I12_ratio = I_12 / (I_12 + par.K_I12);
I2_ratio  = I_2 / (I_2 + par.K_I2);
I10_Th    = par.K_ThI10 / (I_10 + par.K_ThI10);
I10_Tc    = par.K_TcI10 / (I_10 + par.K_TcI10);
Tbeta_Th  = par.K_ThTbeta / (T_beta + par.K_ThTbeta);
Tbeta_Tc  = par.K_TcTbeta / (T_beta + par.K_TcTbeta);
D_ratio   = D / (D + par.K_D);

G_Th = Gn / (Gn + KTHGn);
G_Tc = Gn / (Gn + KTCGn);
E_Tr = En / (En + KTREn);
E_Tc = KTCEn / (En + KTCEn);

H_1 = par.kappa_Th * I12_ratio * I10_Th * Tbeta_Th * D_ratio * par.T_N4;
dx(5) = (H_1 + par.beta_ThI2 * I2_ratio * T_h) * F * G_Th ...
      - par.d_Th * T_h;

%% Regulatory T cells
H_2 = par.kappa_Tr * (T_beta / (T_beta + par.K_Tbeta)) ...
    * (par.K_TrIgamma / (I_gamma + par.K_TrIgamma)) ...
    * D_ratio * par.T_N4;
dx(6) = H_2 * E_Tr - par.d_Tr * T_r;

%% Cytotoxic T cells
H_3 = par.kappa_Tc * I12_ratio * I10_Tc * Tbeta_Tc * D_ratio * par.T_N8;
dx(7) = (H_3 + par.beta_TcI2 * I2_ratio * T_c) * F * G_Tc * E_Tc ...
      - par.d_Tc * T_c;

end
