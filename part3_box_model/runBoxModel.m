%% runBoxModel.m
% PART 3: BOX MODEL
%
% Main script for the mercury (Hg) box model of the California Current
% System. It works out how much monomethylmercury (MMHg) in surface water
% comes from the breakdown (demethylation) of dimethylmercury (DMHg).
%
% Makes the results shown in Figure 5 and Figure S11 of:
%   Adams et al. (2024), Environ. Sci. Technol. 58(24), 10591-10600,
%   https://doi.org/10.1021/acs.est.4c01112
%
% Created by H.M. Adams and A.T. Schartup in August 2023, based on the Lake
% Melville and Arctic Ocean models by A.L. Soerensen: A Mass Budget for
% Mercury and Methylmercury in the Arctic Ocean (2016), Global
% Biogeochemical Cycles 30, doi:10.1002/2015GB005280
%
% How to run: choose the figure below, then run this script. All the other
% scripts it needs are in this folder or the functions folder.

clear all
close all
format long
addpath('../functions')             % evasion and light functions

%% Choose which figure to run

%                 includeDMHgDemethylation    includeHgIItoDMHg
%   Figure 5A     true                        true
%   Figure 5B     false                       true
%   Figure S11A   true                        false
%   Figure S11B   false                       false

includeDMHgDemethylation = true;    % DMHg --> MMHg
includeHgIItoDMHg = true;           % HgII --> DMHg
maxyears = 4;                       % years, length of the run

%% Set up the model

setParameters                       % box size, weather, upwelling and Hg concentrations
calculateInputs                     % starting reservoirs, particles and Hg inputs
calculateRates                      % rate constants

if ~includeDMHgDemethylation
    kdm2_water = 0;                 % turn off DMHg --> MMHg
end

if ~includeHgIItoDMHg
    km3_water = 0;                  % turn off HgII --> DMHg
end

%% Run the model

runTimeSteps                        % step through time
calculateFluxes                     % calculate, print and plot the final fluxes

%% Average concentration in each year (pM)

CwYearly        =   mean(Cw, 2);
CwMMHgYearly    =   mean(Cw_MMHg, 2);
CwHg0Yearly     =   mean(Cw_Hg0, 2);
CwHgIIYearly    =   mean(Cw_HgII, 2);
CwDMHgYearly    =   mean(Cw_DMHg, 2);

%% Plot concentrations during the final year
% Nearly flat lines mean the model is close to steady state.

steps           =   1:StepsPerYear;

figure

subplot(2, 2, 1)
plot(steps, Cw(maxyears,:), 'g-', 'linewidth', 1)
hold on
plot(steps, Cw_MMHg(maxyears,:), 'r-', 'linewidth', 1)
plot(steps, Cw_Hg0(maxyears,:), 'b-', 'linewidth', 1)
plot(steps, Cw_HgII(maxyears,:), 'y-', 'linewidth', 1)
plot(steps, Cw_DMHg(maxyears,:), 'm-', 'linewidth', 1)
hold off
title('All species, final year')
xlabel('Time step (12 h)')
ylabel('Concentration (pM)')
legend('Total Hg', 'MMHg', 'Hg0', 'HgII', 'DMHg', 'Location', 'EastOutside')

subplot(2, 2, 2)
plot(steps, Cw_Hg0(maxyears,:), 'b-', 'linewidth', 1)
title('Hg0, final year')
xlabel('Time step (12 h)')
ylabel('Concentration (pM)')

subplot(2, 2, 3)
plot(steps, Cw_MMHg(maxyears,:), 'r-', 'linewidth', 1.5)
hold on
plot(steps, Cw_DMHg(maxyears,:), 'm-', 'linewidth', 1)
hold off
title('MMHg and DMHg, final year')
xlabel('Time step (12 h)')
ylabel('Concentration (pM)')
legend('MMHg', 'DMHg', 'Location', 'NorthOutside')

subplot(2, 2, 4)
plot(steps, Cw(maxyears,:), 'g-', 'linewidth', 1.5)
hold on
plot(steps, Cw_HgII(maxyears,:), 'y-', 'linewidth', 1)
hold off
title('Total Hg and HgII, final year')
xlabel('Time step (12 h)')
ylabel('Concentration (pM)')
legend('Total Hg', 'HgII', 'Location', 'NorthOutside')
