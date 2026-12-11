function dx = model_fit(t, x, par)
%MODEL_FIT  Right-hand side of the tumor-immune-metabolism model.
%
%   dx = model_fit(t, x, par)
%
%   t   : scalar time
%   x   : 9x1 state vector [O; Q; C; D; T_h; T_r; T_c; G; E]
%   par : complete parameter struct (see parameter_basis.m)
%
%   IMPORTANT: this function receives all parameters through "par" and never
%   calls parameter_basis().  The fitted parameters are therefore not reset
%   during optimization.

%% State variables
O   = x(1);  Q   = x(2);  C   = x(3);  D   = x(4);
T_h = x(5);  T_r = x(6);  T_c = x(7);  G = x(8);  E = x(9);

%% Cytokines (quasi-steady state)
I_2     = par.delta_I2Th     * T_h / par.d_I2;
I_10    = (par.delta_I10T_r  * T_r + par.delta_I10C  * C) / par.d_I10;
I_12    =  par.delta_I12D    * D   / par.d_I12;
T_beta  = (par.delta_TbetaC  * C   + par.delta_TbetaTr * T_r) / par.d_Tbeta;
I_gamma = (par.delta_IgammaTh* T_h + par.delta_IgammaTc* T_c) / par.d_Igamma;

%% Drug concentrations (sum of exponential boluses)
A = 0;
if par.A ~= 0
    idA = (par.t_o <= t);
    if any(idA)
        A = par.A * sum(exp(-par.d_A * (t - par.t_o(idA))));
    end
end

B = 0;
if par.B ~= 0
    idB = (par.t_l <= t);
    if any(idB)
        B = par.B * sum(exp(-par.d_B * (t - par.t_l(idB))));
    end
end

%% PD-1 / PD-L1
L   = par.rho_L * (T_h + T_c + par.var * C);
P   = par.rho_P * (T_h + T_c);
P_L = par.alpha_PL * P * L / (1 + par.alpha_PL * L + par.alpha_PB * B);
F   = 1 / (1 + P_L / par.K_PL);

%% Reusable powers
Gn  = G^par.n;
En  = E^par.n;
KAn = par.K_A^par.n;
KAnA = KAn / (KAn + A^par.n);          % drug A suppression factor
denG = par.alpha_G * G + par.alpha_E * E;

%% Glucose
dx    = zeros(9, 1);
dx(8) = par.theta_G * par.K_C1 / (par.K_C1 + C) ...
      - par.mu_O * (par.alpha_G * G / (denG + par.K_G)) * O ...
      - par.mu_G * KAnA * G / (G + par.K_G1) * Q ...
      - par.mu_Th * Gn / (Gn + par.K_THG^par.n) * T_h ...
      - par.mu_Tc * Gn / (Gn + par.K_TCG^par.n) * T_c ...
      - par.d_G * G;

%% Lactate (E)
dx(9) = par.theta_E ...
      - par.mu_E * (par.alpha_E * E / (denG + par.K_E)) * O ...
      + 2 * KAnA * par.mu_G * G / (G + par.K_G1) * Q ...
      - par.mu_Tr * En / (En + par.K_TRE^par.n) * T_r ...
      - par.d_E * E;

%% Tumor cells (O, Q)
R    = En / (En + par.E1^par.n);
R_G  = Gn / (Gn + par.G_min^par.n);
J    = par.rho_QO * R * Q - par.rho_OQ * R_G * O;

Phi_O = par.beta_O * ( par.alpha_G * G / (denG + par.K_G) ...
                     + par.alpha_E * E / (denG + par.K_E) );
Phi_Q = par.beta_Q * KAnA * (G / (par.K_G1 + G));

dx(1) = Phi_O * (1 - (O + Q) / par.C_M) * O + J - par.eta_O * T_c * O;
dx(2) = Phi_Q * (1 - (O + Q) / par.C_M) * Q - J - par.eta_Q * T_c * Q;
dx(3) = dx(1) + dx(2);

%% Dendritic cells
dx(4) = par.lambda_DC * C / (par.K_C + C) * par.D_0 - par.d_D * D;

%% T helper cells
H_1 = par.kappa_Th * I_12 / (I_12 + par.K_I12) ...
    * par.K_ThI10 / (I_10 + par.K_ThI10) ...
    * par.K_ThTbeta / (T_beta + par.K_ThTbeta) ...
    * D / (D + par.K_D) * par.T_N4;
dx(5) = (H_1 + par.beta_ThI2 * I_2 / (I_2 + par.K_I2) * T_h) * F ...
      * Gn / (Gn + par.K_THG^par.n) - par.d_Th * T_h;

%% Regulatory T cells
H_2 = par.kappa_Tr * T_beta / (T_beta + par.K_Tbeta) ...
    * par.K_TrIgamma / (I_gamma + par.K_TrIgamma) ...
    * D / (D + par.K_D) * par.T_N4;
dx(6) = H_2 * En / (En + par.K_TRE^par.n) - par.d_Tr * T_r;

%% Cytotoxic T cells
H_3 = par.kappa_Tc * I_12 / (I_12 + par.K_I12) ...
    * par.K_TcI10 / (I_10 + par.K_TcI10) ...
    * par.K_TcTbeta / (T_beta + par.K_TcTbeta) ...
    * D / (D + par.K_D) * par.T_N8;
dx(7) = (H_3 + par.beta_TcI2 * I_2 / (I_2 + par.K_I2) * T_c) * F ...
      * Gn / (Gn + par.K_TCG^par.n) ...
      * par.K_TCE^par.n / (En + par.K_TCE^par.n) - par.d_Tc * T_c;

end
