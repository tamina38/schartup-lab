%% part2_demethylation_rate.m
% PART 2: DEMETHYLATION RATE
%
% Calculates the net DMHg demethylation (degradation) rate in upwelled water
% as it moves offshore.
%
% The idea:
%   1. Start with the DMHg concentration in the California Undercurrent (CU),
%      the source of the upwelled water.
%   2. Each day, subtract the DMHg lost to the air (evasion).
%   3. After 47 days, compare what is left with the DMHg measured in the
%      California Current (CC).
%   4. The remaining difference is assumed to be demethylation.
%
% The 47 days is the transit time from Part 1
% (part1_advection.m). The result, kd, is about -0.020 per day, or a loss of
% 2.0% per day.
%
% Uses: evasionDMHg.m from the functions folder

addpath('functions')                % evasion and light functions

%% Average DMHg profiles for each water mass
% Depths are in m, concentrations are in fM

depth_DMHg_avg_CU   =   [10; 15; 20; 25; 30; 40; 50; 60; 75; 80; 100; 120; 125; 150; 200];
DMHg_avg_CU         =   [41.923; 50.376; 65.544; 58.280; 45.919; 110.072; 55.298; 100.090; 100.725; 71.776; 153.368; 122.176; 72.200; 141; 79.835];

depth_DMHg_avg_CC   =   [10; 20; 30; 45; 60; 70; 80; 90; 100; 120; 150; 160; 200];
DMHg_avg_CC         =   [46.9189; 26.593; 17.237; 13.4117; 9.7648; 4.37109; 9.88178; 24.1823; 12.0472; 10.2957; 52.1514; 43.4703; 95.891];

%% Depth-integrated averages
% Interpolate to every meter, add up over depth with the trapezoidal rule
% (trapz), then divide by 200 m.

start_depth         =   10;             % m
end_depth           =   200;            % m
num_intervals       =   190;            % 1 m intervals
depth_intervals     =   linspace(start_depth, end_depth, num_intervals+1);
total_depth         =   end_depth;      % m

interp_DMHg_CU_avg  =   interp1(depth_DMHg_avg_CU, DMHg_avg_CU, depth_intervals);
interp_DMHg_CC_avg  =   interp1(depth_DMHg_avg_CC, DMHg_avg_CC, depth_intervals);

DI_DMHg_CU_avg      =   trapz(depth_intervals, interp_DMHg_CU_avg) / total_depth;      % fM
DI_DMHg_CC_avg      =   trapz(depth_intervals, interp_DMHg_CC_avg) / total_depth;      % fM

C_DMHg_CU           =   DI_DMHg_CU_avg/1000;    % pM, starting concentration (0.0955)
C_DMHg_CC           =   DI_DMHg_CC_avg/1000;    % pM, ending concentration (0.0295)

C_DMHg_CU_std       =   0.05191;                % pM, standard deviation (not used below)
C_DMHg_CC_std       =   0.03339;                % pM, standard deviation (not used below)

%% Settings

% A 200 x 200 x 200 m block of water. The length and width cancel out, so
% only the depth affects the result.
boxLength           =   200;            % m
width               =   200;            % m
depth               =   200;            % m
SA                  =   boxLength*width;    % m^2, surface area
V                   =   SA*depth;       % m^3, volume

time                =   47;             % days, transit time

% Conditions for the evasion calculation
u                   =   5.94;           % m/s, average wind speed
windheight          =   82;             % m, height of the ship's anemometer
Tw                  =   16.04;          % degrees C, average surface water temperature
Ca_DMHg             =   0.0165;         % pmol/m^3, DMHg in air, from Baya et al. (2015)

%% Remove DMHg by evasion, one day at a time
% Position 1 is the starting water, so position 48 is day 47

nSteps              =   time + 1;

C_DMHg              =   zeros(1,nSteps);    % pM, concentration
R_DMHg              =   zeros(1,nSteps);    % pmol, total amount
F                   =   zeros(1,nSteps);    % pmol/m^2/day, evasion flux
Evasion             =   zeros(1,nSteps);    % pmol/day, amount lost to the air
ke                  =   zeros(1,nSteps);    % 1/day, evasion rate constant

C_DMHg(1)           =   C_DMHg_CU;
R_DMHg(1)           =   C_DMHg_CU*V*1000;   % 1000 converts m^3 to L

for i = 2:nSteps
    F(i)            =   evasionDMHg(u, windheight, Tw, C_DMHg(i-1), Ca_DMHg);
    Evasion(i)      =   F(i)*SA;
    R_DMHg(i)       =   R_DMHg(i-1) - Evasion(i);
    C_DMHg(i)       =   R_DMHg(i)/V/1000;
    ke(i)           =   Evasion(i)/R_DMHg(i);
end

%% Calculate the demethylation rate
% Assumes first-order (exponential) loss. Negative means DMHg is being lost.

kd = log(C_DMHg_CC/C_DMHg(nSteps))/time     % 1/day
