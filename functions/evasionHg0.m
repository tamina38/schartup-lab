function F = evasionHg0(u, windheight, Tw, Cw, Ca)
%% evasionHg0.m
% Calculates how much Hg0 moves from seawater to the air (evasion), using the
% wind relationship from Nightingale et al. (2000).
%
% Equation: F = Kw * (Cw - Ca/H)
%
% Inputs:
%   u           wind speed (m/s)
%   windheight  height of the wind measurement (m)
%   Tw          surface water temperature (degrees C)
%   Cw          Hg0 concentration in water (pM)
%   Ca          Hg0 concentration in air (pmol/m^3)
%
% Output:
%   F           evasion flux (pmol/m^2/day). Positive = from water to air.

%% Henry's law constant (how Hg0 splits between air and water, no units)

H           =   exp(-2403.3/(Tw+273.15)+6.92);      % from Andersson et al. (2008)

%% Wind speed corrected to 10 m above the surface (m/s)

u10         =   10.4*u/(log(windheight) + 8.1);

%% Schmidt numbers (how easily each gas moves through water, no units)

ScCO2       =   668;                                % CO2 in seawater at 20 degrees C, from Wanninkhof (2014)
ScHg        =   ScCO2*5.16;                         % Hg0

%% Gas transfer velocity (m/day)

A           =   0.25;                               % constant based on the distribution of wind speeds over the ocean
Kw          =   (A*u10^2*((ScHg/ScCO2)^-0.5))*24/100;

%% Evasion flux (pmol/m^2/day)

F           =   Kw * (Cw*1000 - Ca/H);              % Cw*1000 converts pM to pmol/m^3

%% References

% Andersson, M.E. et al., 2008. Chemosphere, 73(4), 587.
% Nightingale, P. et al., 2000. Global Biogeochemical Cycles, 14(1), 373.
% Wanninkhof, R., 2014. Limnology and Oceanography: Methods, 12, 351-362.

end
