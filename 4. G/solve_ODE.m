function y = solve_ODE(M_j, t_start, t_end, par, x0, mode)
%SOLVE_ODE  Simulate one virtual mouse at a given glucose input.

par.beta_O   = M_j(1);
par.beta_Q   = M_j(2);
par.rho_OQ   = M_j(3);
par.rho_QO   = M_j(4);
par.K_A      = M_j(5);
par.alpha_PB = M_j(6);

times = (t_start:1:t_end).';
opts  = odeset('RelTol', 1e-7, 'AbsTol', 1e-9);

[~, y] = ode15s(@(t, x) model(t, x, par, mode), times, x0(:), opts);

end

function dx = model(t, x, par, mode)
%MODEL  Right-hand side of the model with mechanism switches.

O   = x(1);  Q   = x(2);  C   = x(3);  D   = x(4);
T_h = x(5);  T_r = x(6);  T_c = x(7);  G = x(8);  E = x(9);

dx = zeros(9, 1);

%% ================== Mechanism switches ==================
k_imm_glucose = 1; % immune cells depend on glucose by default
k_Q2O         = 1; % Q-to-O conversion allowed by default
k_O_lac       = 1; % O cells take up lactate by default

if strcmp(mode, 'NoImmuneG'), k_imm_glucose = 0; end
if strcmp(mode, 'NoQ2O'),     k_Q2O = 0; end
if strcmp(mode, 'NoO_Lac'),   k_O_lac = 0; end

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

if t >= par.t_switch
    current_theta_G = par.theta_G_new;
else
    current_theta_G = par.theta_G_base;
end

%% Glucose
dx(8) = current_theta_G * par.K_C1 / (par.K_C1 + C) ...
      - par.mu_O * G_flux * O ...
      - par.mu_G * KAnA * G_KG1 * Q ...
      - par.mu_Th * Gn / (Gn + KTHGn) * T_h * k_imm_glucose...
      - par.mu_Tc * Gn / (Gn + KTCGn) * T_c * k_imm_glucose...
      - par.d_G * G;

%% Lactate (with the k_O_lac switch)
dx(9) = par.theta_E ...
      - k_O_lac * par.mu_E * E_flux * O ...
      + 2 * KAnA * par.mu_G * G_KG1 * Q ...
      - par.mu_Tr * En / (En + KTREn) * T_r ...
      - par.d_E * E;

%% Tumor cells (with the k_Q2O switch)
R    = En / (En + E1n);
R_G  = Gn / (Gn + Gminn);
J    = k_Q2O * (par.rho_QO * R * Q - par.rho_OQ * R_G * O);

Phi_O = par.beta_O * (G_flux + E_flux * k_O_lac);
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

% k_imm_glucose switch: when 0, the glucose limitation is removed
G_Th = k_imm_glucose * (Gn / (Gn + KTHGn)) + (1 - k_imm_glucose);
G_Tc = k_imm_glucose * (Gn / (Gn + KTCGn)) + (1 - k_imm_glucose);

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