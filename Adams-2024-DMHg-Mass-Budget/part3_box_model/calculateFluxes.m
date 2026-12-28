%% calculateFluxes.m
% Calculates how much Hg moves through each process at the start of the final
% year, when the model is close to steady state. Also prints a summary and plots it.
%
% Called by: runBoxModel.m, after runTimeSteps.m
%
% Sign: positive = adds to that species, negative = removes it.
%       The exceptions are methylationDMHg and demethylation_DMHg, which are
%       written from the point of view of MMHg.
% Units: total Hg is in pmol/m^2/day. MMHg and DMHg are in mol/day for the
%        whole box.

%% Total Hg (pmol/m^2/day)

directdeposition        =   sum(Atm_total)*1e12/SA;
upwelling               =   sum(Upwell_inputs_total)*1e12/SA;
out                     =   -ko*Mw(maxyears,1)*1e12/SA;
evasion                 =   -(kv_Hg0(maxyears,1)*Mw_Hg0(maxyears,1)*1e12/SA + kv_DMHg(maxyears,1)*Mw_DMHg(maxyears,1)*1e12/SA);
sett                    =   -(kws1(3)*Mw_HgII(maxyears,1)+kws1(1)*Mw_MMHg(maxyears,1))*1e12/SA;

%% MMHg (mol/day)

directdeposition_MMHg   =   Atm_total(1);
upwelling_MMHg          =   Upwell_inputs_total(1);
out_MMHg                =   -ko*Mw_MMHg(maxyears,1);
HgIImethylation         =   km1_water*Mwd_HgII(maxyears,1);         % HgII --> MMHg
darkdemethylation       =   -kdm1_water*Mwd_MMHg(maxyears,1);       % MMHg --> HgII in the dark
photodecomposition_MMHg =   -kdm_photo*Mw_MMHg(maxyears,1);         % MMHg --> HgII from light
demethylation_DMHg      =   kdm2_water*Mw_DMHg(maxyears,1);         % DMHg --> MMHg
methylationDMHg         =   -km2_water*Mwd_MMHg(maxyears,1);        % MMHg --> DMHg
sett_MMHg               =   -kws1(1)*Mw_MMHg(maxyears,1);

% Net values, which are the ones reported in the paper
netmethylation          =   HgIImethylation + darkdemethylation;    % positive = net source of MMHg from HgII
netDMHgdemethylation    =   demethylation_DMHg + methylationDMHg;   % positive = net source of MMHg from DMHg

%% DMHg (mol/day)

upwelling_DMHg          =   Upwell_inputs_total(4);
evasion_DMHg            =   -kv_DMHg(maxyears,1)*Mw_DMHg(maxyears,1);
out_DMHg                =   -ko*Mw_DMHg(maxyears,1);
HgIIdoublemeth          =   km3_water*Mwd_HgII(maxyears,1);         % HgII --> DMHg

%% Check the budgets
% Inputs minus losses. These should be small compared with the fluxes.

WaterImbalance          =   (directdeposition+upwelling+out+evasion+sett);                          % pmol/m^2/day

WaterImbalance_MMHg     =   (directdeposition_MMHg+upwelling_MMHg+out_MMHg...
                            +photodecomposition_MMHg+sett_MMHg+HgIImethylation...
                            +darkdemethylation+demethylation_DMHg+methylationDMHg);                 % mol/day

WaterImbalance_DMHg     =   (upwelling_DMHg+evasion_DMHg+out_DMHg-demethylation_DMHg-methylationDMHg+HgIIdoublemeth);   % mol/day

BalanceCheck            =   [WaterImbalance, WaterImbalance_MMHg, WaterImbalance_DMHg]

%% Print a summary

% Share of MMHg sources that comes from DMHg. Processes only count as sources
% when they add MMHg.
sourcesMMHg             =   directdeposition_MMHg + upwelling_MMHg + max(netmethylation,0) + max(netDMHgdemethylation,0);
shareDMHg               =   max(netDMHgdemethylation,0)/sourcesMMHg;

fprintf('\nMMHg fluxes (mol/day)\n')
fprintf('  Net DMHg demethylation     %6.2f\n', netDMHgdemethylation)
fprintf('  Upwelling                  %6.2f\n', upwelling_MMHg)
fprintf('  Net HgII methylation       %6.2f\n', netmethylation)
fprintf('  Breakdown by light         %6.2f\n', photodecomposition_MMHg)
fprintf('  Share of MMHg sources from DMHg: %.0f%%\n\n', 100*shareDMHg)

%% Plot the fluxes

figure

subplot(3, 1, 1)
barh([sett, evasion, out, upwelling, directdeposition])
set(gca, 'YTickLabel', {'settling', 'evasion', 'outflow', 'upwelling', 'deposition'})
title('Total Hg (pmol/m^2/day)')

subplot(3, 1, 2)
barh([sett_MMHg, photodecomposition_MMHg, out_MMHg, methylationDMHg, netmethylation, demethylation_DMHg, upwelling_MMHg, directdeposition_MMHg])
set(gca, 'YTickLabel', {'settling', 'breakdown by light', 'outflow', 'methylation to DMHg', 'net HgII methylation', 'DMHg demethylation', 'upwelling', 'deposition'})
title('MMHg (mol/day)')

subplot(3, 1, 3)
barh([HgIIdoublemeth, -1*methylationDMHg, upwelling_DMHg, -1*demethylation_DMHg, evasion_DMHg, out_DMHg])
set(gca, 'YTickLabel', {'HgII methylation to DMHg', 'MMHg methylation to DMHg', 'upwelling', 'DMHg demethylation', 'evasion', 'outflow'})
title('DMHg (mol/day)')
