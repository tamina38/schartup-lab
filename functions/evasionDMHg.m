function F = evasionDMHg(u, windheight, Tw, Cw, Ca)
%% evasionDMHg.m
% Calculates how much DMHg moves from seawater to the air (evasion), using the
% wind relationship from Nightingale et al. (2000).
%
% Equation: F = Kw * (Cw - Ca/H)
%
% Inputs:
%   u           wind speed (m/s)
%   windheight  height of the wind measurement (m)
%   Tw          surface water temperature (degrees C)
%   Cw          DMHg concentration in water (pM)
%   Ca          DMHg concentration in air (pmol/m^3)
%
% Output:
%   F           evasion flux (pmol/m^2/day). Positive = from water to air.

%% Henry's law constant (how DMHg splits between air and water, no units)

H           =   exp(-2512.43/(Tw+273.15)+7.27);     % from Andersson et al. (2008) and Lindqvist and Rodhe (1985)

%% Wind speed corrected to 10 m above the surface (m/s)

u10         =   10.4*u/(log(windheight) + 8.1);

%% Schmidt numbers (how easily each gas moves through water, no units)

ScCO2       =   668;                                % CO2 in seawater at 20 degrees C, from Wanninkhof (2014)

% Kinematic viscosity of seawater
dv          =   1.88e-3 - 0.04e-3*(Tw);             % viscosity (kg/m/s)
p           =   1025;                               % density (kg/m^3)
kv          =   dv/p;                               % kinematic viscosity (m^2/s)

% Diffusivity of DMHg, from the Wilke-Chang (1955) method
molw        =   18.01;                              % molecular weight of water (g/mol)
Vb          =   72.11;                              % molal volume of DMHg at its boiling temperature (cm^3/mol)
phi         =   2.26;                               % solvent association factor for water, from Hayduk and Laudie (1974)
Do          =   (7.4e-8*(phi*molw)^0.5*(Tw+273.15))...
                /((dv*10^3)*Vb^0.6);                % diffusivity (cm^2/s)

ScHg        =   kv/(Do*10^-4);                      % DMHg, from its viscosity and diffusivity

%% Gas transfer velocity (m/day)

A           =   0.25;                               % constant based on the distribution of wind speeds over the ocean
Kw          =   (A*u10^2*((ScHg/ScCO2)^-0.5))*24/100;

%% Evasion flux (pmol/m^2/day)

F           =   Kw * (Cw*1000 - Ca/H);              % Cw*1000 converts pM to pmol/m^3

%% References

% Andersson, M.E. et al., 2008. Chemosphere, 73(4), 587.
% Hayduk, W. and Laudie, H., 1974. AIChE Journal, 20(3), 611.
% Lindqvist, O. and Rodhe, H., 1985. Tellus B, 37, 136-159.
% Nightingale, P. et al., 2000. Global Biogeochemical Cycles, 14(1), 373.
% Wanninkhof, R., 2014. Limnology and Oceanography: Methods, 12, 351-362.
% Wilke, C.R. and Chang, P., 1955. AIChE Journal, 1(2), 264.

end
