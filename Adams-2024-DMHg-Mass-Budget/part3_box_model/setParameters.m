%% setParameters.m
% Sets every starting value for the box model:
%   1. Physical properties: box size, weather, particles and water flow
%   2. Mercury (Hg): concentrations and deposition
%
% To test your own values, change them here. Rate constants are in
% calculateRates.m.
%
% Values are in Tables S2 to S8 of the paper's Supporting Information.

%% 1. PHYSICAL PROPERTIES

%% Box size
% Coast to Station S1, 34-37 degrees N, upper 200 m

width               =   7.5E5;                          % m, coast to the end of the transect (about 750 km)
boxLength           =   3*111*10^3;                     % m, 3 degrees of latitude at 111 km per degree
depth               =   200;                            % m, depth of the box
SA                  =   width*boxLength;                % m^2, water surface area of the box
V                   =   width*boxLength*depth;          % m^3, water volume of the box

%% Weather and surface conditions
% Used for air-sea exchange (evasion*.m) and light (averageLight.m)

windspeed           =   5.94;                           % m/s, average from the ship anemometer
windheight          =   82;                             % m, height of the anemometer on R/V Roger Revelle
watertemp           =   16.04;                          % degrees C, average surface water temperature
shortwave           =   201.145;                        % W/m^2, average shortwave radiation, measured on R/V Roger Revelle

%% Particles, organic carbon and productivity

SPM                 =   3.31E-08;                       % kg/L, suspended particles in the box, from Cui et al.
DOC                 =   0.694;                          % mg/L, average dissolved organic carbon, from the Aluwihare lab
Chla                =   0.835/1000;                     % mg/L, average chlorophyll a from the cruise
NPP                 =   0.98;                           % g/m^2/day of organic matter, average net primary production from the cruise (0.49 g/m^2/day of carbon)

%% Atmosphere

precip              =   2.1/1000;                       % m/day, average precipitation from PRISM (not used in the Hg calculations)
dust                =   0.00137;                        % g/m^2/day, dust deposition from Jickells et al. (2005)
evap                =   0.01/1000;                      % m/day, evaporation from Wei et al. (2016) (not used in the Hg calculations)

%% Upwelling
% Water enters the box by upwelling along a band next to the coast

upwelling_width     =   75.5*1000;                      % m, width of the upwelling band
SA_upwelling        =   upwelling_width*boxLength;      % m^2, surface area of the upwelling band
velocity_upwell     =   0.896;                          % m/day, upwelling velocity from CUTI, July 2021
upwell_inflow       =   SA_upwelling*velocity_upwell;   % m^3/day, water entering by upwelling
SPM_upwell          =   1.11E-08;                       % kg/L, particles in upwelled water, from Cui et al.

%% Outflow

outflow             =   23.02E9;                        % m^3/day, water leaving the box (Figure S4)

%% 2. MERCURY
% Every array with four values uses the same order:
%       [MMHg, Hg0, HgII, DMHg]
%   MMHg = monomethylmercury      Hg0  = elemental mercury
%   HgII = inorganic mercury      DMHg = dimethylmercury

species             =   {'MMHg', 'Hg0', 'HgII', 'DMHg'};

%% Water in the box

% Average for the whole box, calculated in calculateBoxAverages.m. Moving
% offshore, it combines 150 km of California Undercurrent water, 150 km of
% transition and 450 km of California Current water.
Cwater              =   [0.033307, 0.073533, 0.231336, 0.049469];   % pM, average dissolved concentration

% Kp describes how strongly each species sticks to particles. Hg0 and DMHg
% are treated as fully dissolved, so their Kp is 0.
LogKp               =   [5.82, 0, 6.13, 0];                         % log10 of Kp (L/kg), from Cui et al.
Kp                  =   [660693, 0, 1348963, 0];                    % L/kg, same values without the log
Cparticles          =   (Kp).*Cwater.*SPM;                          % pM, concentration on particles
HgtoCRatio_particles =  [0.0487, 0, 0.9836, 0];                     % pmol/mg, Hg to carbon ratio in particles

%% Atmosphere

CairHg0             =   7.0293;                                     % pmol/m^3, Hg0 in air, from Weiss-Penzias et al. (2013)
CairDMHg            =   3.8/230.66;                                 % pmol/m^3, DMHg in air, from Baya et al. (2015)
WetDep              =   [7.19*10^-13, 0, 2.4*10^-11, 0];            % mol/m^2/day, average wet deposition. MMHg from Weiss-Penzias et al. (2016), HgII from GEOS-Chem (Horowitz et al., 2017)
DryDep              =   [0, 0, 1.32*10^-11, 0];                     % mol/m^2/day, average dry deposition, from GEOS-Chem (Horowitz et al., 2017)

%% Upwelled water

% Filtered (dissolved) concentrations. The particle-bound part is added on the
% next line.
Cupwell             =   [0.05743, 0.09706, 0.47992, 0.13179];       % pM, dissolved concentration in upwelled water
Cupwell_particles   =   Kp.*Cupwell.*SPM_upwell;                    % pM, concentration on particles in upwelled water
