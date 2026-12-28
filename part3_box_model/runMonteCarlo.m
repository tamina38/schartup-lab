%% runMonteCarlo.m
% PART 3: BOX MODEL
%
% Monte Carlo simulation for Figure 6B. It compares two sources of MMHg, net
% HgII methylation and net DMHg demethylation, as upwelling gets faster.
%
% For each of 1000 iterations, it picks random HgII methylation and MMHg
% demethylation rates from the 95% confidence intervals of published values,
% then runs the model at 21 upwelling speeds (0 to 2 m/day).
%
% Running the simulation is SLOW (21,000 model runs), so by default this
% script loads saved results instead. The saved results used a DMHg
% demethylation rate constant of 0.0214 per day.
%
% Needs the Statistics and Machine Learning Toolbox (prctile).

clear all
close all
format long
addpath('../functions')

%% Choose whether to run the simulation

useSavedResults =   true;           % true = load saved results, false = run the simulation (slow)

%% Load or run the simulation

if useSavedResults

    load('saved_output/outputsMonteCarlo_saved.mat', 'upwelling_speed', 'netHgIImethylation',...
        'netDMHgdemethylation', 'demethylation_DMHg', 'upwellMMHg', 'directdepMMHg')

else

    % Set up the model

    setParameters

    nIterations     =   1000;           % number of random rate pairs
    nSpeeds         =   21;             % number of upwelling speeds
    maxyears        =   8;              % years, length of each run

    % Pick random rates
    % Confidence intervals come from calculatePublishedRates.m

    meth_low        =   0.0018;         % 1/day, HgII --> MMHg
    meth_high       =   0.0036;
    demeth_low      =   0.0416;         % 1/day, MMHg --> HgII
    demeth_high     =   0.0915;

    meth            =   (meth_high-meth_low).*rand(1,nIterations) + meth_low;
    demeth          =   (demeth_high-demeth_low).*rand(1,nIterations) + demeth_low;

    % Create empty arrays for the results
    % One row per iteration, one column per upwelling speed

    HgIImethylation         =   zeros(nIterations,nSpeeds);
    darkdemethylation       =   zeros(nIterations,nSpeeds);
    netHgIImethylation      =   zeros(nIterations,nSpeeds);
    methylationDMHg         =   zeros(nIterations,nSpeeds);
    demethylation_DMHg      =   zeros(nIterations,nSpeeds);
    netDMHgdemethylation    =   zeros(nIterations,nSpeeds);
    upwellMMHg              =   zeros(nIterations,nSpeeds);
    directdepMMHg           =   zeros(nIterations,nSpeeds);
    out_MMHg                =   zeros(nIterations,nSpeeds);
    photodecomposition_MMHg =   zeros(nIterations,nSpeeds);
    sett_MMHg               =   zeros(nIterations,nSpeeds);
    C_MMHg                  =   zeros(nIterations,nSpeeds);
    C_DMHg                  =   zeros(nIterations,nSpeeds);
    C_Hg0                   =   zeros(nIterations,nSpeeds);
    C_HgII                  =   zeros(nIterations,nSpeeds);
    C_THg                   =   zeros(nIterations,nSpeeds);

    % Run the model

    for i = 1:nIterations

        for j = 1:nSpeeds

            % Set the upwelling speed and update everything that depends on it
            velocity_upwell     =   0.1*j - 0.1;                    % m/day
            upwell_inflow       =   velocity_upwell*SA_upwelling;   % m^3/day
            upwelling_speed(j)  =   velocity_upwell;

            calculateInputs
            calculateRates

            % Replace the average rates with this iteration's random rates
            km1_water           =   meth(i);
            kdm1_water          =   demeth(i);

            runTimeSteps

            % MMHg sources (mol/day)
            HgIImethylation(i,j)            =   km1_water*Mwd_HgII(maxyears,1);         % HgII --> MMHg
            darkdemethylation(i,j)          =   -kdm1_water*Mwd_MMHg(maxyears,1);       % MMHg --> HgII in the dark
            netHgIImethylation(i,j)         =   HgIImethylation(i,j) + darkdemethylation(i,j);
            methylationDMHg(i,j)            =   -km2_water*Mwd_MMHg(maxyears,1);        % MMHg --> DMHg
            demethylation_DMHg(i,j)         =   kdm2_water*Mw_DMHg(maxyears,1);         % DMHg --> MMHg
            netDMHgdemethylation(i,j)       =   demethylation_DMHg(i,j) + methylationDMHg(i,j);
            upwellMMHg(i,j)                 =   Upwell_inputs_total(1);
            directdepMMHg(i,j)              =   Atm_total(1);

            % MMHg losses (pmol/m^2/day)
            out_MMHg(i,j)                   =   -ko*Mw_MMHg(maxyears,1)*1e12/SA;
            photodecomposition_MMHg(i,j)    =   -kdm_photo*Mw_MMHg(maxyears,1)*1e12/SA;
            sett_MMHg(i,j)                  =   -kws1(1)*Mw_MMHg(maxyears,1)*1e12/SA;

            % Concentrations (pM)
            C_MMHg(i,j)                     =   Cw_MMHg(maxyears,1);
            C_DMHg(i,j)                     =   Cw_DMHg(maxyears,1);
            C_Hg0(i,j)                      =   Cw_Hg0(maxyears,1);
            C_HgII(i,j)                     =   Cw_HgII(maxyears,1);
            C_THg(i,j)                      =   Cw(maxyears,1);

        end
    end

    save outputsMonteCarlo

end

%% Medians and ranges at each upwelling speed, shown in Figure 6B (mol/day)
% DMHg = MMHg from net DMHg demethylation. HgII = MMHg from net HgII methylation.

% Medians

median_DMHg         =   median(netDMHgdemethylation);
median_HgII         =   median(netHgIImethylation);

% 25th and 75th percentiles

p25_DMHg            =   prctile(netDMHgdemethylation,25,1);
p75_DMHg            =   prctile(netDMHgdemethylation,75,1);
p25_HgII            =   prctile(netHgIImethylation,25,1);
p75_HgII            =   prctile(netHgIImethylation,75,1);

% Whiskers (1.5 times the interquartile range beyond the percentiles)

IQR_DMHg            =   p75_DMHg - p25_DMHg;
IQR_HgII            =   p75_HgII - p25_HgII;

whiskerLength_DMHg  =   1.5 * IQR_DMHg;
whiskerLength_HgII  =   1.5 * IQR_HgII;

upperWhisker_DMHg   =   p75_DMHg + whiskerLength_DMHg;
lowerWhisker_DMHg   =   p25_DMHg - whiskerLength_DMHg;
upperWhisker_HgII   =   p75_HgII + whiskerLength_HgII;
lowerWhisker_HgII   =   p25_HgII - whiskerLength_HgII;

% Smallest and largest values

min_DMHg            =   min(netDMHgdemethylation);
max_DMHg            =   max(netDMHgdemethylation);
min_HgII            =   min(netHgIImethylation);
max_HgII            =   max(netHgIImethylation);

%% Averages at each upwelling speed

% Average and standard deviation of each source (mol/day)
avgnetHgIImeth      =   mean(netHgIImethylation);
stdnetHgIImeth      =   std(netHgIImethylation);
avgDMHgdemeth       =   mean(netDMHgdemethylation);
stdDMHgdemeth       =   std(demethylation_DMHg);            % uses total, not net, demethylation

% Same, but with negative values set to 0, because a net loss isn't a source
corr_HgIImeth       =   max(netHgIImethylation, 0);
avg_corrHgIImeth    =   mean(corr_HgIImeth);
max_HgIImeth        =   max(corr_HgIImeth);
min_HgIImeth        =   min(corr_HgIImeth);

corr_DMHgdemeth     =   max(netDMHgdemethylation, 0);
avg_netDMHgdemeth   =   mean(corr_DMHgdemeth);
max_netDMHgdemeth   =   max(corr_DMHgdemeth);
min_DMHgdemeth      =   min(corr_DMHgdemeth);

% Fraction of MMHg sources from each process
sourcesMMHg             =   upwellMMHg + directdepMMHg + demethylation_DMHg + corr_HgIImeth;
HgIImethfracsource      =   netHgIImethylation./sourcesMMHg;
DMHgdemethfracsource    =   demethylation_DMHg./sourcesMMHg;

avgHgIIfracsource       =   mean(HgIImethfracsource);
stdHgIIfracsource       =   std(HgIImethfracsource);
avgDMHgdemethfracsource =   mean(DMHgdemethfracsource);
stdDMHgdemethfracsource =   std(DMHgdemethfracsource);

%% Plot both sources against upwelling speed
% Solid lines are medians. Dashed lines are the 25th and 75th percentiles.

figure
hDMHg = plot(upwelling_speed, median_DMHg, 'b-', 'linewidth', 1.5);
hold on
plot(upwelling_speed, p25_DMHg, 'b--', upwelling_speed, p75_DMHg, 'b--')
hHgII = plot(upwelling_speed, median_HgII, 'r-', 'linewidth', 1.5);
plot(upwelling_speed, p25_HgII, 'r--', upwelling_speed, p75_HgII, 'r--')
hold off
xlabel('Upwelling speed (m/day)')
ylabel('MMHg produced (mol/day)')
legend([hDMHg, hHgII], 'Net DMHg demethylation', 'Net HgII methylation', 'Location', 'NorthWest')
