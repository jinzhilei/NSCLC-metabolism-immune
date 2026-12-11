function y = initialzation()
%INITIALZATION  Initial state used for all simulations.
%

O   = 1e5;
Q   = 4e5;
C   = 5e5;
D   = 0;
T_h = 0;
T_r = 0;
T_c = 0;
G   = 3.6;
E   = 13;

y = [O; Q; C; D; T_h; T_r; T_c; G; E];

end
