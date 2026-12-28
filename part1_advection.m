%% part1_advection.m
% PART 1: ADVECTION
%
% Calculates how long upwelled water takes to move offshore, from the
% California Undercurrent (CU) to the California Current (CC).
%
% The idea:
%   1. Calculate the average total Hg (THg) in each water mass.
%   2. Start with the THg in the CU. Each day, subtract what sinks on
%      particles and what is lost to the air as Hg0 and DMHg (evasion).
%   3. Find the day when the THg left matches each CC station. The transit time
%      is the average of those days (47 +/- 4 days).
%
% The transit time is used in Part 2 (part2_demethylation_rate.m).
%
% Input file: THg_profile_average.xlsx
%   "Average profiles" tab: column 1 = water mass, column 2 = what was averaged,
%       column 3 = depth (m), columns 4 to 6 = average, minimum and maximum THg (pM)
%   "Station profiles" tab: column 1 = station number (S1 to S6), column 2 =
%       depth (m), column 3 = THg (pM)
% Uses: evasionHg0.m and evasionDMHg.m from the functions folder

addpath('functions')

%% Load the data

alldata         =   readmatrix('THg_profile_average.xlsx', 'Sheet', 'Average profiles');
stations        =   readmatrix('THg_profile_average.xlsx', 'Sheet', 'Station profiles');

% Average, minimum and maximum profiles for each water mass (pM)
% Rows 1 to 18 are the CU, averaged over Cycles 1 and 2 and Station 8. Rows 19
% to 36 are the CC, averaged over Stations S1 to S6.
THg_avg_CU      =   alldata(1:18,4);
THg_min_CU      =   alldata(1:18,5);
THg_max_CU      =   alldata(1:18,6);

THg_avg_CC      =   alldata(19:36,4);
THg_min_CC      =   alldata(19:36,5);
THg_max_CC      =   alldata(19:36,6);

% Remove empty cells. Not every depth has an average, minimum and maximum.
THg_avg_CU      =   THg_avg_CU(~isnan(THg_avg_CU));
THg_min_CU      =   THg_min_CU(~isnan(THg_min_CU));
THg_max_CU      =   THg_max_CU(~isnan(THg_max_CU));

THg_avg_CC      =   THg_avg_CC(~isnan(THg_avg_CC));
THg_min_CC      =   THg_min_CC(~isnan(THg_min_CC));
THg_max_CC      =   THg_max_CC(~isnan(THg_max_CC));

% Depths (m) that go with the values left in each profile. If you change the
% spreadsheet, update these to match.
depth_CU_avg    =   [10; 20; 25; 30; 40; 50; 60; 75; 80; 100; 125; 150; 200];
depth_CU_min    =   [10; 20; 25; 30; 35; 40; 50; 60; 75; 80; 100; 120; 125; 150; 175; 200];
depth_CU_max    =   [10; 15; 20; 25; 30; 40; 50; 60; 75; 80; 90; 100; 125; 150; 200];

depth_CC_avg    =   [10; 20; 30; 45; 60; 70; 80; 90; 100; 120; 150; 160; 200];
depth_CC_min    =   [10; 20; 25; 30; 45; 50; 55; 60; 70; 80; 90; 95; 100; 120; 150; 160; 200];
depth_CC_max    =   [10; 20; 30; 45; 60; 70; 75; 80; 90; 100; 120; 150; 160; 200];

%% Fill in concentrations at every meter from 10 to 200 m

start_depth     =   10;                 % m
end_depth       =   200;                % m
num_intervals   =   190;                % 1 m intervals
depth_intervals =   linspace(start_depth, end_depth, num_intervals+1);

interp_THg_CU_avg   =   interp1(depth_CU_avg, THg_avg_CU, depth_intervals);
interp_THg_CU_min   =   interp1(depth_CU_min, THg_min_CU, depth_intervals);
interp_THg_CU_max   =   interp1(depth_CU_max, THg_max_CU, depth_intervals);

interp_THg_CC_avg   =   interp1(depth_CC_avg, THg_avg_CC, depth_intervals);
interp_THg_CC_min   =   interp1(depth_CC_min, THg_min_CC, depth_intervals);
interp_THg_CC_max   =   interp1(depth_CC_max, THg_max_CC, depth_intervals);

%% Depth-integrated averages (pM)
% trapz adds up the concentration over depth (trapezoidal rule). Dividing by
% 200 m gives the average.

total_depth     =   end_depth;          % m

DI_THg_CU_avg   =   trapz(depth_intervals, interp_THg_CU_avg) / total_depth;
DI_THg_CU_min   =   trapz(depth_intervals, interp_THg_CU_min) / total_depth;
DI_THg_CU_max   =   trapz(depth_intervals, interp_THg_CU_max) / total_depth;

DI_THg_CC_avg   =   trapz(depth_intervals, interp_THg_CC_avg) / total_depth;
DI_THg_CC_min   =   trapz(depth_intervals, interp_THg_CC_min) / total_depth;
DI_THg_CC_max   =   trapz(depth_intervals, interp_THg_CC_max) / total_depth;

%% Total amount of THg from 10 to 200 m (pmol/m^2)
% trapz adds up the concentration over depth. Dividing by 0.001 converts pM
% to pmol/m^3.

TOTAL_Hg_avg_CU =   trapz(depth_CU_avg, THg_avg_CU)/0.001;
TOTAL_Hg_min_CU =   trapz(depth_CU_min, THg_min_CU)/0.001;
TOTAL_Hg_max_CU =   trapz(depth_CU_max, THg_max_CU)/0.001;

TOTAL_Hg_avg_CC =   trapz(depth_CC_avg, THg_avg_CC)/0.001;
TOTAL_Hg_min_CC =   trapz(depth_CC_min, THg_min_CC)/0.001;
TOTAL_Hg_max_CC =   trapz(depth_CC_max, THg_max_CC)/0.001;

%% Losses

sinking_flux    =   1621;               % pmol/m^2/day, THg sinking on particles, from Cui et al. (average of Cycles 1 and 2 at 100 and 150 m)

% Conditions for the evasion calculation
u               =   5.94;               % m/s, average wind speed
windheight      =   82;                 % m, height of the ship's anemometer
Tw              =   16.04;              % degrees C, average surface water temperature
Ca_DMHg         =   3.8/230.66;         % pmol/m^3, DMHg in air, from Baya et al. (2015)
Ca_Hg0          =   7.0293;             % pmol/m^3, Hg0 in air, from Weiss-Penzias et al. (2013)

% Evasion on the first day, from the CU averages
Cw_DMHg_0       =   0.095;              % pM
Cw_Hg0_0        =   0.071;              % pM
evasion_flux_0  =   evasionDMHg(u, windheight, Tw, Cw_DMHg_0, Ca_DMHg) + evasionHg0(u, windheight, Tw, Cw_Hg0_0, Ca_Hg0);     % pmol/m^2/day

% After the first day, Hg0 and DMHg are assumed to stay the same share of THg
frac_Hg0        =   0.11;
frac_DMHg       =   0.13;

%% Remove THg one day at a time for 80 days
% Evasion is based on the average profile and used for all three lines

days            =   1:80;

for i = days

    if i == 1
        THg_remaining_avg(i) = TOTAL_Hg_avg_CU - evasion_flux_0 - sinking_flux;
        THg_remaining_min(i) = TOTAL_Hg_min_CU - evasion_flux_0 - sinking_flux;
        THg_remaining_max(i) = TOTAL_Hg_max_CU - evasion_flux_0 - sinking_flux;
    else
        THg_remaining_avg(i) = THg_remaining_avg(i-1) - evasion_flux(i-1) - sinking_flux;
        THg_remaining_min(i) = THg_remaining_min(i-1) - evasion_flux(i-1) - sinking_flux;
        THg_remaining_max(i) = THg_remaining_max(i-1) - evasion_flux(i-1) - sinking_flux;
    end

    % Concentrations left in the water (pM), used for the next day's evasion.
    % Dividing by 200 m and multiplying by 0.001 converts pmol/m^2 to pM.
    Cw_Hg0(i)       =   frac_Hg0*THg_remaining_avg(i)/200*0.001;
    Cw_DMHg(i)      =   frac_DMHg*THg_remaining_avg(i)/200*0.001;
    evasion_flux(i) =   evasionDMHg(u, windheight, Tw, Cw_DMHg(i), Ca_DMHg) + evasionHg0(u, windheight, Tw, Cw_Hg0(i), Ca_Hg0);

end

%% Calculate the transit time
% For each CC station, find the first day the upwelled water has no more THg
% than the station does. The transit time is the average of the six stations,
% and the uncertainty is their standard deviation.
%
% The day the water upwells is counted as day 1, so THg_remaining_avg(1), which
% is after one day of losses, is day 2. That is why 1 is added below.

for s = 1:6
    thisStation         =   stations(stations(:,1) == s, :);                            % rows for this station
    TOTAL_Hg_station(s) =   trapz(thisStation(:,2), thisStation(:,3))/0.001;            % pmol/m^2
    transit_days(s)     =   find(THg_remaining_avg <= TOTAL_Hg_station(s), 1) + 1;      % day number
end

transit_time            =   mean(transit_days);         % days
transit_uncertainty     =   std(transit_days);          % days

fprintf('\nTransit time: %.0f +/- %.0f days\n\n', transit_time, transit_uncertainty)

%% Plot THg left in the upwelled water, with the CC average for comparison

plot_days = [1, days + 1];                              % day 1 is the starting water

figure
hAvg = plot(plot_days, [TOTAL_Hg_avg_CU, THg_remaining_avg], 'b-', 'linewidth', 1.5);
hold on
hMin = plot(plot_days, [TOTAL_Hg_min_CU, THg_remaining_min], 'c-');
hMax = plot(plot_days, [TOTAL_Hg_max_CU, THg_remaining_max], 'c-');
hCC  = plot(plot_days, TOTAL_Hg_avg_CC*ones(size(plot_days)), 'k--', 'linewidth', 1.5);
hold off
xlabel('Day (day of upwelling = 1)')
ylabel('Total Hg, 10 to 200 m (pmol/m^2)')
title('Total Hg in upwelled water over time')
legend([hAvg, hMin, hCC], 'Upwelled water, average', 'Upwelled water, minimum and maximum', 'California Current, average')
