%% calculateInputs.m
% Uses the starting values to calculate:
%   1. Reservoirs: how much Hg is in the box at the start
%   2. Particle budget: how many particles enter and leave
%   3. Hg inputs: how much Hg enters from the atmosphere and upwelling
%
% Needs: setParameters.m
% Array order: [MMHg, Hg0, HgII, DMHg]

%% 1. RESERVOIRS
% pM is the same as 10^-9 mol/m^3, so pM * m^3 * 10^-9 = mol

Mwater_d            =   Cwater * V * 10^-9;             % mol, dissolved
Mwater_s            =   Cparticles*V*10^-9;             % mol, on particles
Mwater              =   Mwater_d + Mwater_s;            % mol, total

% Fraction of each species that is dissolved. Hg0 and DMHg are fully dissolved.
fdiss               =   [1/(1 + 10^LogKp(1) * SPM), 1,...
                         1/(1 + 10^LogKp(3) * SPM), 1];

%% 2. PARTICLE BUDGET
% The settling flux (SetFlux) is used in calculateRates.m to work out how much
% Hg sinks out of the box. Values are in Table S3.

particle_flux       =   0.01248;                                        % g/m^2/day, calculated particle settling flux
remin               =   0.97;                                           % g/m^2/day, remineralization rate (NPP minus the settling flux)

% Inputs (kg/day)

NPP_total           =   NPP*SA/1000;                                    % new particles from primary production
Upwell_particles    =   SPM_upwell*1000*velocity_upwell*SA_upwelling;   % particles in upwelled water
Dust_input          =   dust/1000*SA;                                   % dust
ParticleInputs      =   NPP_total + Upwell_particles + Dust_input;

% Losses (kg/day)

SetFlux             =   particle_flux*SA/1000;                          % settling
Remineralization    =   remin*SA/1000;                                  % remineralization
Exchange_solids     =   SPM*1000*outflow;                               % particles leaving with the outflow
ParticleOutputs     =   SetFlux + Remineralization + Exchange_solids;

% Close the budget. If inputs and losses don't match, the outflow term makes
% up the difference.

if ParticleInputs ~= ParticleOutputs
    Exchange_solids =   ParticleInputs - Remineralization - SetFlux;
    ParticleOutputs =   SetFlux + Remineralization + Exchange_solids;
else
    disp('solids are balanced')
end

%% 3. HG INPUTS (mol/day)

% Atmosphere
Atm_part            =   DryDep*SA;                                  % dry deposition
Atm_wet             =   WetDep*SA;                                  % wet deposition
Atm_total           =   Atm_wet + Atm_part;

% Upwelling
Upwell_inputs_diss  =   Cupwell*upwell_inflow/10^9;                 % dissolved Hg
Upwell_inputs_part  =   Cupwell_particles*upwell_inflow/10^9;       % Hg on particles
Upwell_inputs_total =   Upwell_inputs_diss + Upwell_inputs_part;

% Total
Load_total          =   Atm_total + Upwell_inputs_total;            % everything
Load_dissolved      =   Atm_wet + Upwell_inputs_diss;               % dissolved only
Load_particulate    =   Atm_part + Upwell_inputs_part;              % particles only
