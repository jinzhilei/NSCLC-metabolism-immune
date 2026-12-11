function dx = model_rhs(t,x,p,t_oxamate,t_pembrolizumab,dose_oxamate,dose_pembrolizumab)
% MODEL_RHS Evaluate the baseline equations under pulsed drug exposure.
O = x(1); Q = x(2); C = x(3); D = x(4);
Th = x(5); Tr = x(6); Tc = x(7); G = x(8); E = x(9);

I2 = p.delta_I2Th*Th/p.d_I2;
I10 = (p.delta_I10T_r*Tr+p.delta_I10C*C)/p.d_I10;
I12 = p.delta_I12D*D/p.d_I12;
Tbeta = (p.delta_TbetaC*C+p.delta_TbetaTr*Tr)/p.d_Tbeta;
Igamma = (p.delta_IgammaTh*Th+p.delta_IgammaTc*Tc)/p.d_Igamma;

A = sum(dose_oxamate*exp(-p.d_A*(t-t_oxamate(t>=t_oxamate))));
B = sum(dose_pembrolizumab*exp(-p.d_B*(t-t_pembrolizumab(t>=t_pembrolizumab))));
L = p.rho_L*(Th+Tc+p.var*C);
P = p.rho_P*(Th+Tc);
PL = p.alpha_PL*P*L/(1+p.alpha_PL*L+p.alpha_PB*B);
F = 1/(1+PL/p.K_PL);

dx = zeros(9,1);
% Glucose.  Identical in structure to the main model
% (1. basic/src/model_fit.m, 3. VP/solve_ODE.m, 4. G/solve_ODE.m):
% the C-dependent saturation of the glucose supply, the oxamate block on
% Q glycolysis (K_A^n/(K_A^n+A^n)) and the glucose consumed by Th/Tc are
% all included here as well.
dx(8) = p.theta_G*p.K_C1/(p.K_C1+C) ...
    -p.mu_O*(p.alpha_G*G/(p.alpha_G*G+p.alpha_E*E+p.K_G))*O ...
    -p.mu_G*p.K_A^p.n/(p.K_A^p.n+A^p.n)*G/(G+p.K_G1)*Q ...
    -p.mu_Th*G^p.n/(G^p.n+p.K_THG^p.n)*Th ...
    -p.mu_Tc*G^p.n/(G^p.n+p.K_TCG^p.n)*Tc ...
    -p.d_G*G;
dx(9) = p.theta_E-p.mu_E*(p.alpha_E*E/(p.alpha_G*G+p.alpha_E*E+p.K_E))*O ...
    +2*p.K_A^p.n/(p.K_A^p.n+A^p.n)*p.mu_G*G/(G+p.K_G1)*Q ...
    -p.mu_Tr*E^p.n/(E^p.n+p.K_TRE^p.n)*Tr ...
    -p.d_E*E;

R = E^p.n/(E^p.n+p.E1^p.n);
RG = G^p.n/(G^p.n+p.G_min^p.n);
J = p.rho_QO*R*Q-p.rho_OQ*RG*O;
PhiO = p.beta_O*(p.alpha_G*G/(p.alpha_G*G+p.alpha_E*E+p.K_G) ...
    +p.alpha_E*E/(p.alpha_G*G+p.alpha_E*E+p.K_E));
PhiQ = p.beta_Q*p.K_A^p.n/(p.K_A^p.n+A^p.n)*G/(p.K_G1+G);
dx(1) = PhiO*(1-(O+Q)/p.C_M)*O+J-p.eta_O*Tc*O;
dx(2) = PhiQ*(1-(O+Q)/p.C_M)*Q-J-p.eta_Q*Tc*Q;
dx(3) = dx(1)+dx(2);
dx(4) = p.lambda_DC*C/(p.K_C+C)*p.D_0-p.d_D*D;
H1 = p.kappa_Th*I12/(I12+p.K_I12)*p.K_ThI10/(I10+p.K_ThI10) ...
    *p.K_ThTbeta/(Tbeta+p.K_ThTbeta)*D/(D+p.K_D)*p.T_N4;
dx(5) = (H1+p.beta_ThI2*I2/(I2+p.K_I2)*Th)*F ...
    *G^p.n/(G^p.n+p.K_THG^p.n)-p.d_Th*Th;
H2 = p.kappa_Tr*Tbeta/(Tbeta+p.K_Tbeta)*p.K_TrIgamma/(Igamma+p.K_TrIgamma) ...
    *D/(D+p.K_D)*p.T_N4;
dx(6) = H2*E^p.n/(E^p.n+p.K_TRE^p.n)-p.d_Tr*Tr;
H3 = p.kappa_Tc*I12/(I12+p.K_I12)*p.K_TcI10/(I10+p.K_TcI10) ...
    *p.K_TcTbeta/(Tbeta+p.K_TcTbeta)*D/(D+p.K_D)*p.T_N8;
dx(7) = (H3+p.beta_TcI2*I2/(I2+p.K_I2)*Tc)*F ...
    *G^p.n/(G^p.n+p.K_TCG^p.n)*p.K_TCE^p.n/(E^p.n+p.K_TCE^p.n)-p.d_Tc*Tc;
end
