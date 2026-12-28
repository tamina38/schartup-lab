%% calculateRates.m
% Sets the rate constant (1/day) for each process that moves Hg in or out of
% the box or changes it from one species to another.
%
% Needs: setParameters.m and calculateInputs.m
% Uses:  evasionHg0.m, evasionDMHg.m and averageLight.m from the functions
%        folder
% Array order: [MMHg, Hg0, HgII, DMHg]
%
% Equations and values are in Table S9 of the paper's Supporting Information.
%
% To test a different methylation or demethylation rate, change it in the
% "Methylation and demethylation" section.

%% Outflow

ko              =   outflow/V;                          % 1/day, rate constant for water leaving the box
Fout            =   ko.* Mwater;                        % mol/day, total Hg leaving
Fout_d          =   ko.* Mwater_d;                      % mol/day, dissolved Hg leaving
Fout_s          =   ko.* Mwater_s;                      % mol/day, Hg on particles leaving

%% Settling on particles

% SetFlux is in kg/day, so 1000*1000 converts it to mg/day. 10^12 converts
% pmol to mol.
% The factor of 2 converts organic matter to carbon.
Fsett           =   SetFlux*2*1000*1000/10^12.*HgtoCRatio_particles;    % mol/day, Hg settling out
kws1            =   Fsett./Mwater;                                      % 1/day, rate constant for settling

%% Evasion (loss to the air)
% These are the values at the starting concentrations. runTimeSteps.m
% recalculates evasion at every time step. The "h" in the names means
% these use the higher estimate of evasion, from Nightingale et al. (2000).

% Hg0
Evrate_h_Hg0    =   evasionHg0(windspeed, windheight, watertemp, Cwater(2), CairHg0);       % pmol/m^2/day
Fv_h_Hg0        =   Evrate_h_Hg0*SA*10^-12;             % mol/day
kv_h_Hg0        =   (Fv_h_Hg0)/Mwater(2);               % 1/day

% DMHg
Evrate_h_DMHg   =   evasionDMHg(windspeed, windheight, watertemp, Cwater(4), CairDMHg);     % pmol/m^2/day
Fv_h_DMHg       =   Evrate_h_DMHg*SA*10^-12;            % mol/day
kv_h_DMHg       =   (Fv_h_DMHg)/Mwater(4);              % 1/day

%% Methylation and demethylation
% All in 1/day. Multiply by 100 for percent per day.

km1_water       =   0.0025;         % HgII --> MMHg, average of published rates (calculatePublishedRates.m)
km2_water       =   1.6*10^-3;      % MMHg --> DMHg, from Lehnherr et al. (2011)
km3_water       =   0.01*10^-3;     % HgII --> DMHg, from Lehnherr et al. (2011)
kdm1_water      =   0.0617;         % MMHg --> HgII in the dark, average of published rates (calculatePublishedRates.m)

% DMHg --> MMHg (Equation S17). Part 2 (part2_demethylation_rate.m) gives
% the NET rate, 0.020. The model needs the total rate, so this adds back the
% DMHg that forms at the same time:
%   0.020 + (km2_water*[MMHg] + km3_water*[HgII])/[DMHg] = 0.021
kdm2_water      =   0.021;

fMMHg           =   Cwater(1)/(Cwater(1)+Cwater(4));    % fraction of methylated Hg that is MMHg

%% Light

avgRAD          =   averageLight(0, depth, shortwave, DOC, Chla);    % W/m^2, average light over the depth of the box

%% Reduction (HgII --> Hg0) and oxidation (Hg0 --> HgII)

redpool         =   0.4;                        % fraction of HgII that can be reduced, from Guentzel et al. (1996)

kred1           =   0.16*avgRAD;                % 1/day, reduction by light, from Soerensen et al. (2016)
kred2           =   0.045*NPP/2;                % 1/day, reduction by organisms, from Soerensen et al. (2010). NPP/2 converts organic matter to carbon.
kred            =   kred1+ kred2;               % 1/day, total reduction

kox1            =   0.57*avgRAD;                % 1/day, oxidation by light, from Soerensen et al. (2016)
kox2            =   0.0086;                     % 1/day, oxidation in the dark, from Soerensen et al. (2010)
kox             =   kox1 + kox2;                % 1/day, total oxidation

Fred            =   kred * Mwater(3) * redpool; % mol/day, HgII reduced to Hg0
Fox             =   kox * Mwater(2);            % mol/day, Hg0 oxidized to HgII

%% Breakdown of MMHg by light (MMHg --> HgII)

kdm_photo       =   0.54/581.7*avgRAD;          % 1/day, from West et al. (2022): 0.54 per day at 581.7 W/m^2, scaled to the light in the box

%% References 

% Cerco, C., 2000. Phytoplankton kinetics in the Chesapeake Bay 
% Eutrophication Model. Water Quality and Ecosystem Modeling, 1: 5-49.

% Gill, G.A. et al., 1999. Sediment-water fluxes of mercury in Lavaca Bay,
% Texas. Environmental Science and Technology, 33(5): 663-669.

% Hammerschmidt, C., Fitzgerald, W., Lamborg, C., Balcom, P. and Visscher,
% P., 2004. Biogeochemistry of methylmercury in sediments of Long Island 
% Sound. Marine Chemistry, 90: 31-52.

% Lalonde, J., Amyot, M., Kraepiel, A. and Morel, F., 2001. Photooxidation 
% of Hg(0) in artificial and natural waters. Environmental Science and 
% Technology, 35: 1367-1372.

% Lalonde, J.D. et al., 2004. Photoinduced oxidation of Hg-0 (aq) in the 
% waters from the St. Lawrence estuary. Environmental Science & Technology,
% 38(2): 508-514.

% Nightingale, P. et al., 2000. In situ evaluation of air-sea gas exchange
% parameterizations using novel conservative and volatile tracers. 
% Global Biogeochemical Cycles, 14(1): 373-387.

% Sellers, P., C.A. Kelly, JWM Rudd, AR MacHutchon, 1996.  Photodegradation
% of methylmercury in lakes.  Nature. 380(25).

% Whalin, L., Kim, E. and Mason, R., 2007. Factors influencing the
% oxidation, reduction, methylation and demethylation of mercury species 
% in coastal waters. Marine Chemistry, 107: 278-294.
