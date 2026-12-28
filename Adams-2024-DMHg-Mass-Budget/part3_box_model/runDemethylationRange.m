%% runDemethylationRange.m
% PART 3: BOX MODEL
%
% Runs the box model with DMHg demethylation rates from 0 to 5% per day, to
% show how the sources of MMHg change. Figure 6A uses 0 to 3% per day.
%
% The other rate constants stay at the values in calculateRates.m.

clear all
close all
format long
addpath('../functions')             % evasion and light functions

%% Set up the model

setParameters
calculateInputs
calculateRates

demeth      =   0:0.001:0.05;       % 1/day, DMHg demethylation rates to test
maxyears    =   8;                  % years, length of each run

%% Run the model once for each rate
% Fluxes are in mol/day. Concentrations are in pM.

for i = 1:length(demeth)

    kdm2_water                  =   demeth(i);

    runTimeSteps

    HgIImethylation(i)          =   km1_water*Mwd_HgII(maxyears,1);                 % HgII --> MMHg
    darkdemethylation(i)        =   -kdm1_water*Mwd_MMHg(maxyears,1);               % MMHg --> HgII in the dark
    netHgIImethylation(i)       =   HgIImethylation(i) + darkdemethylation(i);
    methylationDMHg(i)          =   -km2_water*Mwd_MMHg(maxyears,1);                % MMHg --> DMHg
    demethylation_DMHg(i)       =   kdm2_water*Mw_DMHg(maxyears,1);                 % DMHg --> MMHg
    netDMHgdemethylation(i)     =   demethylation_DMHg(i) + methylationDMHg(i);
    upwellMMHg(i)               =   Upwell_inputs_total(1);
    directdepMMHg(i)            =   Atm_total(1);
    out_MMHg(i)                 =   -ko*Mw_MMHg(maxyears,1);
    photodecomposition_MMHg(i)  =   -kdm_photo*Mw_MMHg(maxyears,1);
    sett_MMHg(i)                =   -kws1(1)*Mw_MMHg(maxyears,1);

    C_MMHg(i)                   =   Cw_MMHg(maxyears,1);
    C_DMHg(i)                   =   Cw_DMHg(maxyears,1);
    C_Hg0(i)                    =   Cw_Hg0(maxyears,1);
    C_HgII(i)                   =   Cw_HgII(maxyears,1);
    C_THg(i)                    =   Cw(maxyears,1);

end

%% Put the MMHg fluxes in one table
% One row per demethylation rate. Columns: deposition, upwelling, net HgII
% methylation, DMHg demethylation, net DMHg demethylation, breakdown by light,
% methylation to DMHg, outflow, settling

FluxesMMHg = [directdepMMHg', upwellMMHg', netHgIImethylation', demethylation_DMHg', netDMHgdemethylation', photodecomposition_MMHg', methylationDMHg', out_MMHg', sett_MMHg'];

%% Plot concentrations against the demethylation rate

figure
plot(demeth, C_MMHg, 'g-', 'linewidth', 1)
hold on
plot(demeth, C_DMHg, 'r-', 'linewidth', 1)
plot(demeth, C_Hg0, 'b-', 'linewidth', 1)
plot(demeth, C_HgII, 'y-', 'linewidth', 1)
hold off
title('Concentration with changing DMHg demethylation rate')
xlabel('DMHg demethylation rate (1/day)')
ylabel('Concentration (pM)')
legend('MMHg', 'DMHg', 'Hg0', 'HgII', 'Location', 'EastOutside')
