%% calculateBoxAverages.m
% Calculates depth-integrated average concentrations of each Hg species in the
% California Undercurrent (CU) and California Current (CC). It then estimates
% how much Hg is in the water between them.
%
% Input file: HgReservoirsData.xlsx
%   Column 1 = water mass and species, column 2 = depth (m),
%   column 3 = average concentration (THg in pM, all others in fM)
%
% Main results:
%   DI_*_CU_avg, DI_*_CC_avg    depth-integrated averages (same units as above)
%   Total_*                     amount of Hg between the two water masses (kmol)
%   Cwater_box                  average for the whole box (pM), used as Cwater
%                               in setParameters.m

%% Load the data

alldata = readmatrix('HgReservoirsData.xlsx');

% The rows for each species and water mass
depth_DMHg_CU   =   alldata(1:15,2);
DMHg_CU         =   alldata(1:15,3);
depth_DMHg_CC   =   alldata(56:68,2);
DMHg_CC         =   alldata(56:68,3);

depth_Hg0_CU    =   alldata(16:30,2);
Hg0_CU          =   alldata(16:30,3);
depth_Hg0_CC    =   alldata(90:102,2);
Hg0_CC          =   alldata(90:102,3);

depth_THg_CU    =   alldata(31:43,2);
THg_CU          =   alldata(31:43,3);
depth_THg_CC    =   alldata(69:81,2);
THg_CC          =   alldata(69:81,3);

depth_MMHg_CU   =   alldata(44:55,2);
MMHg_CU         =   alldata(44:55,3);
depth_MMHg_CC   =   alldata(82:89,2);
MMHg_CC         =   alldata(82:89,3);

%% Fill in concentrations at every meter from 10 to 200 m

start_depth     =   10;                 % m
end_depth       =   200;                % m
num_intervals   =   190;                % 1 m intervals
depth_intervals =   linspace(start_depth, end_depth, num_intervals+1);

% Linear interpolation between the sampled depths
interp_DMHg_CU  =   interp1(depth_DMHg_CU, DMHg_CU, depth_intervals);
interp_DMHg_CC  =   interp1(depth_DMHg_CC, DMHg_CC, depth_intervals);
interp_Hg0_CU   =   interp1(depth_Hg0_CU, Hg0_CU, depth_intervals);
interp_Hg0_CC   =   interp1(depth_Hg0_CC, Hg0_CC, depth_intervals);
interp_THg_CU   =   interp1(depth_THg_CU, THg_CU, depth_intervals);
interp_THg_CC   =   interp1(depth_THg_CC, THg_CC, depth_intervals);
interp_MMHg_CU  =   interp1(depth_MMHg_CU, MMHg_CU, depth_intervals);
interp_MMHg_CC  =   interp1(depth_MMHg_CC, MMHg_CC, depth_intervals);

% HgII is what is left after subtracting the other species from total Hg.
% Multiplying by 1000 converts THg from pM to fM.
interp_HgII_CU  =   interp_THg_CU.*1000 - interp_MMHg_CU - interp_DMHg_CU - interp_Hg0_CU;
interp_HgII_CC  =   interp_THg_CC.*1000 - interp_MMHg_CC - interp_DMHg_CC - interp_Hg0_CC;

%% Depth-integrated averages
% trapz adds up the concentration over depth (trapezoidal rule). Dividing by
% 200 m gives the average.

total_depth     =   end_depth;          % m

DI_DMHg_CU_avg  =   trapz(depth_intervals, interp_DMHg_CU) / total_depth;
DI_DMHg_CC_avg  =   trapz(depth_intervals, interp_DMHg_CC) / total_depth;
DI_MMHg_CU_avg  =   trapz(depth_intervals, interp_MMHg_CU) / total_depth;
DI_MMHg_CC_avg  =   trapz(depth_intervals, interp_MMHg_CC) / total_depth;
DI_Hg0_CU_avg   =   trapz(depth_intervals, interp_Hg0_CU) / total_depth;
DI_Hg0_CC_avg   =   trapz(depth_intervals, interp_Hg0_CC) / total_depth;
DI_HgII_CU_avg  =   trapz(depth_intervals, interp_HgII_CU) / total_depth;
DI_HgII_CC_avg  =   trapz(depth_intervals, interp_HgII_CC) / total_depth;
DI_THg_CU_avg   =   trapz(depth_intervals, interp_THg_CU) / total_depth;
DI_THg_CC_avg   =   trapz(depth_intervals, interp_THg_CC) / total_depth;

%% Fill in concentrations between the two water masses
% Makes a grid with depth across and distance down, then interpolates every
% kilometer between the CU (0 km) and the CC (150 km).

[depth_grid, distance_grid]         =   meshgrid(depth_intervals, [0 150]);
[new_depth_grid, new_distance_grid] =   meshgrid(depth_intervals, linspace(0, 150, 151));

interp_DMHg_grid    =   interp2(depth_grid, distance_grid, [interp_DMHg_CU; interp_DMHg_CC], new_depth_grid, new_distance_grid, 'linear');
interp_Hg0_grid     =   interp2(depth_grid, distance_grid, [interp_Hg0_CU; interp_Hg0_CC], new_depth_grid, new_distance_grid, 'linear');
interp_MMHg_grid    =   interp2(depth_grid, distance_grid, [interp_MMHg_CU; interp_MMHg_CC], new_depth_grid, new_distance_grid, 'linear');
interp_THg_grid     =   interp2(depth_grid, distance_grid, [interp_THg_CU; interp_THg_CC], new_depth_grid, new_distance_grid, 'linear');
interp_HgII_grid    =   interp2(depth_grid, distance_grid, [interp_HgII_CU; interp_HgII_CC], new_depth_grid, new_distance_grid, 'linear');

%% Amount of Hg between the two water masses
% Adds up the grid and multiplies by 333 km of coastline. Each grid square is
% 1 m deep and 1 km wide. Dividing by 10^12 converts to mol, and by 10^3 to
% kmol, so all of these are in kmol.

Total_DMHg      =   sum(sum(interp_DMHg_grid))*333*1000*1000/10^12/10^3;
Total_MMHg      =   sum(sum(interp_MMHg_grid))*333*1000*1000/10^12/10^3;
Total_Hg0       =   sum(sum(interp_Hg0_grid))*333*1000*1000/10^12/10^3;
Total_HgII      =   sum(sum(interp_HgII_grid))*333*1000*1000/10^12/10^3;
Total_THg       =   sum(sum(interp_THg_grid))*333*1000*1000*1000/10^12/10^3;    % extra 1000 converts pM to fM

%% Average concentration for the whole box (pM)
% The box is 750 km wide. Moving offshore from the coast:
%       0 to 150 km     California Undercurrent water
%     150 to 300 km     transition between the two (the grid above)
%     300 to 750 km     California Current water
% Order: [MMHg, Hg0, HgII, DMHg], the same as Cwater in setParameters.m

width_CU        =   150;                % km
width_CC        =   450;                % km
width_box       =   750;                % km

DI_CU           =   [DI_MMHg_CU_avg, DI_Hg0_CU_avg, DI_HgII_CU_avg, DI_DMHg_CU_avg];       % fM
DI_CC           =   [DI_MMHg_CC_avg, DI_Hg0_CC_avg, DI_HgII_CC_avg, DI_DMHg_CC_avg];       % fM
gridSum         =   [sum(sum(interp_MMHg_grid)), sum(sum(interp_Hg0_grid)), sum(sum(interp_HgII_grid)), sum(sum(interp_DMHg_grid))];

Cwater_box      =   (DI_CU*width_CU*total_depth + gridSum + DI_CC*width_CC*total_depth) / (width_box*total_depth) / 1000    % pM
