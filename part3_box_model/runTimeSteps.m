%% runTimeSteps.m
% Runs the box model forward through time. At each step it adds what came in,
% subtracts what left, and moves Hg between species.
%
% Called by: runBoxModel.m, runDemethylationRange.m and runMonteCarlo.m
% Needs: maxyears (length of the run, in years) set by the calling script,
%        plus everything from setParameters.m, calculateInputs.m and
%        calculateRates.m
%
% Results are arrays with one row per year and one column per time step:
%   Mw_*   total amount of each species in the box (mol)
%   Mwd_*  dissolved amount (mol)
%   Cw_*   concentration (pM)
%   dMw_*  change during that step (mol)
%   kv_*   evasion rate constant (1/day)
%   F_*    evasion flux (pmol/m^2/day)
%
% Processes in the budget for each species:
%   MMHg:  + inputs, HgII methylation, DMHg demethylation
%          - outflow, settling, dark and light demethylation, methylation to DMHg
%   Hg0:   + inputs, reduction of HgII      - oxidation, outflow, evasion
%   HgII:  + inputs, oxidation of Hg0, MMHg demethylation
%          - reduction, settling, outflow, methylation to MMHg and DMHg
%   DMHg:  + inputs, methylation of MMHg and HgII
%          - outflow, evasion, demethylation to MMHg

%% Time step

dt              =   12/24;              % days, time step (must be 1 or smaller)
daily_dt        =   1/dt;               % time steps per day
StepsPerYear    =   365*daily_dt;       % time steps per year
picomoles       =   10^9;               % converts mol/m^3 to pM

%% Create empty arrays for the results
% This makes the loop below faster.

% Change at each step (mol)
dMw_MMHg    =   zeros(maxyears, StepsPerYear);
dMw_Hg0     =   zeros(maxyears, StepsPerYear);
dMw_HgII    =   zeros(maxyears, StepsPerYear);
dMw_DMHg    =   zeros(maxyears, StepsPerYear);
dMw         =   zeros(maxyears, StepsPerYear);

% Total amount in the box (mol)
Mw_MMHg     =   zeros(maxyears, StepsPerYear);
Mw_Hg0      =   zeros(maxyears, StepsPerYear);
Mw_HgII     =   zeros(maxyears, StepsPerYear);
Mw_DMHg     =   zeros(maxyears, StepsPerYear);
Mw          =   zeros(maxyears, StepsPerYear);

% Dissolved amount in the box (mol)
Mwd_MMHg    =   zeros(maxyears, StepsPerYear);
Mwd_HgII    =   zeros(maxyears, StepsPerYear);

% Concentration (pM)
Cw_MMHg     =   zeros(maxyears, StepsPerYear);
Cw_Hg0      =   zeros(maxyears, StepsPerYear);
Cw_HgII     =   zeros(maxyears, StepsPerYear);
Cw_DMHg     =   zeros(maxyears, StepsPerYear);
Cw          =   zeros(maxyears, StepsPerYear);

% Evasion rate constant (1/day)
kv_Hg0      =   zeros(maxyears, StepsPerYear);
kv_DMHg     =   zeros(maxyears, StepsPerYear);

% Evasion flux (pmol/m^2/day)
F_Hg0       =   zeros(maxyears, StepsPerYear);
F_DMHg      =   zeros(maxyears, StepsPerYear);

%% Step through time

for year = 1:maxyears

    for day = 1:StepsPerYear            % "day" counts time steps, so there are two per real day

        % Find the previous time step (row y, column d)
        if year == 1 && day == 1        % very first step: nothing comes before it
            y = year;
            d = day;
        elseif day ~= 1                 % any other step in the same year
            y = year;
            d = day-1;
        else                            % first step of a new year: use the end of last year
            y = year-1;
            d = StepsPerYear;
        end

        if year == 1 && day == 1

            % First step: start from the measured reservoirs (Mwater)

            dMw_MMHg(year,day)  =   (Load_total(1)*dt)-((ko+kdm_photo+kws1(1))*dt)*Mwater(1)...
                                    -((kdm1_water+km2_water)*dt)*Mwater_d(1)+(km1_water*dt)*Mwater_d(3)+(kdm2_water*dt)*Mwater(4);

            dMw_Hg0(year,day)   =   (Load_total(2)*dt)+(kred*redpool*dt)*Mwater(3)-((kox+ko+kv_h_Hg0)*dt)*Mwater(2);

            dMw_HgII(year,day)  =   (Load_total(3)*dt)-(((kred*redpool)+kws1(3)+ko)*dt)*Mwater(3)...
                                    + (kox*dt)*Mwater(2) + (kdm_photo*dt)*Mwater(1)-km3_water*dt*Mwater_d(3)...
                                    +(kdm1_water*dt)*Mwater_d(1)-(km1_water*dt)*Mwater_d(3);

            dMw_DMHg(year,day)  =   (Load_total(4)*dt)+ (km2_water*dt)*Mwater_d(1)-((ko+kv_h_DMHg+kdm2_water)*dt)*Mwater(4)+ km3_water*dt*Mwater_d(3);

            Mw_MMHg(year,day)   =   Mwater(1) + dMw_MMHg(1,1);
            Mw_Hg0(year,day)    =   Mwater(2) + dMw_Hg0(1,1);
            Mw_HgII(year,day)   =   Mwater(3) + dMw_HgII(1,1);
            Mw_DMHg(year,day)   =   Mwater(4) + dMw_DMHg(1,1);

        else

            % Every other step: start from the previous step

            dMw_MMHg(year,day)  =   (Load_total(1)*dt)- ((kws1(1)+ko)*dt)*Mw_MMHg(y,d)...
                                    - ((kdm1_water+km2_water)*dt)*Mwd_MMHg(y,d) - (kdm_photo*dt)*Mw_MMHg(y,d)...
                                    + (km1_water*dt)*Mwd_HgII(y,d)+(kdm2_water*dt)*Mw_DMHg(y,d);

            dMw_Hg0(year,day)   =   (Load_total(2)*dt) + (kred*redpool*dt)*Mw_HgII(y,d) - ((kox+ko+kv_Hg0(y,d))*dt)*Mw_Hg0(y,d);

            dMw_HgII(year,day)  =   (Load_total(3)*dt)-((kws1(3)+kred*redpool+ko)*dt)*Mw_HgII(y,d)...
                                    + (kox*dt)*Mw_Hg0(y,d)+(kdm_photo*dt)*Mw_MMHg(y,d)-(km3_water*dt)*Mwd_HgII(y,d)+...
                                    (kdm1_water*dt)*Mwd_MMHg(y,d) - (km1_water*dt)*Mwd_HgII(y,d);

            dMw_DMHg(year,day)  =   (Load_total(4)*dt)+(km2_water*dt)*Mwd_MMHg(y,d)-((ko+kdm2_water+kv_DMHg(y,d))*dt)*Mw_DMHg(y,d)+ km3_water*dt*Mwd_HgII(y,d);

            Mw_MMHg(year,day)   =   Mw_MMHg(y,d) + dMw_MMHg(year,day);
            Mw_Hg0(year,day)    =   Mw_Hg0(y,d) + dMw_Hg0(year,day);
            Mw_HgII(year,day)   =   Mw_HgII(y,d) + dMw_HgII(year,day);
            Mw_DMHg(year,day)   =   Mw_DMHg(y,d) + dMw_DMHg(year,day);

        end

        % Totals and dissolved amounts (mol)
        dMw(year,day)           =   dMw_MMHg(year,day) + dMw_Hg0(year,day) + dMw_HgII(year,day) + dMw_DMHg(year,day);
        Mwd_MMHg(year,day)      =   Mw_MMHg(year,day) * fdiss(1);
        Mwd_HgII(year,day)      =   Mw_HgII(year,day) * fdiss(3);
        Mw(year,day)            =   Mw_MMHg(year,day) + Mw_Hg0(year,day) + Mw_HgII(year,day) + Mw_DMHg(year,day);

        % Concentrations (pM)
        Cw_MMHg(year,day)       =   Mw_MMHg(year,day)/V * picomoles;
        Cw_Hg0(year,day)        =   Mw_Hg0(year,day)/V * picomoles;
        Cw_HgII(year,day)       =   Mw_HgII(year,day)/V * picomoles;
        Cw_DMHg(year,day)       =   Mw_DMHg(year,day)/V * picomoles;
        Cw(year,day)            =   Cw_MMHg(year,day) + Cw_Hg0(year,day) + Cw_HgII(year,day) + Cw_DMHg(year,day);

        % Evasion at the new concentrations, used in the next step
        F_Hg0(year,day)         =   evasionHg0(windspeed, windheight, watertemp, Cw_Hg0(year,day), CairHg0);
        F_DMHg(year,day)        =   evasionDMHg(windspeed, windheight, watertemp, Cw_DMHg(year,day), CairDMHg);
        kv_Hg0(year,day)        =   (F_Hg0(year,day)*SA * 10^-12)/ Mw_Hg0(year,day);
        kv_DMHg(year,day)       =   (F_DMHg(year,day)*SA * 10^-12)/ Mw_DMHg(year,day);

    end
end
