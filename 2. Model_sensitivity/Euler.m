function y = Euler(t_vec, x0, h, par, md)
%EULER  Explicit forward-Euler integrator for the sensitivity model.
%
%   y = Euler(t_vec, x0, h, par, md)
%
%   t_vec : time grid
%   x0    : initial state
%   h     : Euler step
%   par   : sampled parameter struct
%   md    : fixed model/treatment constants
%
%   All parameters are passed explicitly; no global variables are used.

n = numel(t_vec);
m = numel(x0);

y = zeros(m, n);
y(:, 1) = x0(:);

for i = 1:n-1
    y(:, i+1) = y(:, i) + h * model(t_vec(i), y(:, i), par, md);
end

end

function dx = model(t, x, par, md)
%MODEL  Right-hand side of the sensitivity model.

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
A = md.A * sum(exp(-md.d_A * (t - md.t_o(md.t_o <= t))));
B = md.B * sum(exp(-md.d_B * (t - md.t_l(md.t_l <= t))));

%% PD-1 / PD-L1 checkpoint
L   = par.rho_L * (T_h + T_c + par.var * C);
P   = par.rho_P * (T_h + T_c);
P_L = par.alpha_PL * P * L / (1 + par.alpha_PL * L + md.alpha_PB * B);
F   = 1 / (1 + P_L / par.K_PL);

%% Reusable powers and saturation terms
n     = md.n;
Gn    = G^n;
En    = E^n;
E1n   = par.E1^n;
Gminn = par.G_min^n;
KAn   = md.K_A^n;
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

%% Lactate
dx(9) = par.theta_E ...
      - par.mu_E * E_flux * O ...
      + 2 * KAnA * par.mu_G * G_KG1 * Q ...
      - par.mu_Tr * E^md.n / (E^md.n + par.K_TRE^md.n) * T_r ...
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