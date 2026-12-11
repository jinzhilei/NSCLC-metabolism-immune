function base = parameter_basis()
%PARAMETER_BASIS  Return the base parameter struct used by the joint fit.
%
%   base = parameter_basis();
%
%   This function is called EXACTLY ONCE by run_fit.m.  The returned struct
%   contains every parameter needed by model_fit.m.  The 19 parameters that
%   are fitted are listed explicitly in run_fit.m (no parsing of % / %%
%   comments is used).
%
%   The model RHS (model_fit.m) never calls this function, so the fitted
%   parameter values stored in the local copy of the struct are never reset.

base = struct();

%% K
base.K_I2       = 3e4;
base.K_ThI10    = 2e-1;
base.K_TcI10    = 2e-1;
base.K_I12      = 1e3;
base.K_ThTbeta  = 2.06e-2;
base.K_TcTbeta  = 2.06e-2;
base.K_C        = 1e7;
base.K_Tbeta    = 1;
base.K_TrIgamma = 1e-2;
base.K_PL       = 1e3;      % fitted

%% Tumor
base.beta_O  = 0.25;         % fitted
base.beta_Q  = 0.35;        % fitted
base.C_M     = 1e9;         % fitted
base.rho_QO  = 0.25;        % fitted
base.rho_OQ  = 0.25;        % fitted
base.eta_O   = 1.1e-11;
base.eta_Q   = 5e-12;       % fitted
base.G_min   = 1;           % fitted
base.n       = 4;
base.E1      = 5;           % fitted

%% T cells
% D
base.lambda_DC = 10;
base.D_0       = 1.94e7;
base.d_D       = 0.1;
% Th
base.T_N4        = 1.88e9;
base.K_D         = 8e7;
base.kappa_Th   = 24.9;
base.beta_ThI2  = 2;
base.K_THG      = 5;        % fitted
base.d_Th       = 0.197;
% Tr
base.kappa_Tr   = 20;
base.K_TRE      = 2;        % fitted
base.d_Tr       = 0.1;
% Tc
base.T_N8       = 9.39e8;
base.kappa_Tc   = 27.96;
base.beta_TcI2  = 3.5;
base.K_TCG      = 5;        % fitted
base.K_TCE      = 5;        % fitted
base.d_Tc       = 0.18;

%% Glucose / effector
base.theta_G  = 3.6;
base.theta_E  = 13;
base.mu_O     = 2.8e-9;
base.mu_G     = 8e-9;
base.mu_Th    = 1e-11;
base.mu_Tc    = 5e-11;
base.alpha_G  = 0.75;
base.alpha_E  = 0.25;
base.K_G      = 5;          % fitted
base.K_G1     = 2.5;        % fitted
base.K_C1     = 5e7;        % fitted
base.mu_E     = 1e-9;
base.mu_Tr    = 1e-11;
base.K_E      = 5;          % fitted
base.d_G      = 1;
base.d_E      = 1;

%% PD-1 / PD-L1
base.alpha_PL = 50;
base.alpha_PB = 2e6;        % fitted
base.rho_P    = 1e-6;
base.rho_L    = 2.5e-6;
base.var      = 50;
    
%% Drug
base.K_A = 1500;            % fitted
base.d_A = 4;
base.d_B = 0.2;

%% Cytokines
base.delta_I2Th     = 1.15e-4;
base.delta_I10T_r   = 1.4e-8;
base.delta_I10C     = 1.3e-10;
base.delta_I12D     = 9e-7;
base.delta_TbetaC   = 1.1e-7;
base.delta_TbetaTr  = 9.24e-10;
base.delta_IgammaTh = 6.5e-8;
base.delta_IgammaTc = 2.5e-7;
base.d_I2           = 2.376;
base.d_I10          = 20;
base.d_I12          = 0.672;
base.d_Tbeta        = 198;
base.d_Igamma       = 10;

%% Treatment schedule (fixed, overwritten explicitly in run_fit.m)
base.t_o = 15:28;                 % oxamate dosing days
base.t_l = [15 18 22 25];   % anti-PD-1 dosing days
base.A   = 0;                     % oxamate dose, set per arm
base.B   = 0;                     % anti-PD-1 dose, set per arm

end
