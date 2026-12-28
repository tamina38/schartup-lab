# Mercury box model for surface waters of the California Current System

MATLAB code for:

> Adams, H. M., Cui, X., Lamborg, C. H., & Schartup, A. T. (2024). Dimethylmercury as a Source of Monomethylmercury in a Highly Productive Upwelling System. *Environmental Science & Technology*, 58(24), 10591-10600. https://doi.org/10.1021/acs.est.4c01112

## What this code does

Monomethylmercury (MMHg) is the form of mercury that builds up in seafood. This code estimates how much of the MMHg in surface water off California comes from the breakdown (demethylation) of another form, dimethylmercury (DMHg).

The code has three parts, in the same order as the paper:

| Part | Where | Question | Answer |
|---|---|---|---|
| 1. Advection | `part1_advection.m` | How long does upwelled water take to move offshore? | 47 days |
| 2. Demethylation rate | `part2_demethylation_rate.m` | How fast does DMHg break down during that time? | 2.0% per day |
| 3. Box model | `part3_box_model` folder | How much surface MMHg comes from DMHg? | About 60% |

Each part uses a result from the one before. These are already entered in the code, so you can run any part by itself.

The `functions` folder holds the evasion and light calculations the other folders use. Keep everything together as it is here, or the scripts won't find it.

## Abbreviations

| Short form | Meaning |
|---|---|
| MMHg | Monomethylmercury |
| DMHg | Dimethylmercury |
| Hg0 | Elemental mercury |
| HgII | Inorganic mercury |
| THg | Total mercury |
| CU | California Undercurrent |
| CC | California Current |
| CCE | California Current Ecosystem |

## Requirements

- MATLAB (written in R2022a)
- Statistics and Machine Learning Toolbox, only for `calculatePublishedRates.m` and `runMonteCarlo.m`

## Which script makes which result

Set MATLAB's current folder to the one that holds the script before you run it.

### Part 1: Advection (main folder)

Total mercury (THg) falls as upwelled water moves offshore, through sinking particles and loss to the air. The time it takes to fall from California Undercurrent to California Current levels is the transit time.

| Script | What it calculates |
|---|---|
| `part1_advection.m` | Average THg in each water mass, THg left in the water each day, and the transit time |

The transit time is 47 ± 4 days: the average and standard deviation of the days when the upwelled water reaches the THg level of each of the six California Current stations, counting the day of upwelling as day 1. Part 2 uses 47 days.

### Part 2: Demethylation rate (main folder)

DMHg also falls over the 47 days from Part 1. Whatever isn't lost to the air is counted as demethylation.

| Script | What it calculates |
|---|---|
| `part2_demethylation_rate.m` | Net DMHg demethylation rate, 2.0% per day |

### Part 3: Box model (`part3_box_model`)

This is a mercury budget for the upper 200 m, from the coast to Station S1 (34-37°N).

| Result | Script |
|---|---|
| Figure 5A, mass budget | `runBoxModel.m` |
| Figure 5B, without DMHg demethylation | `runBoxModel.m`, with `includeDMHgDemethylation = false` near the top |
| Figure S11, without DMHg forming from HgII | `runBoxModel.m`, with `includeHgIItoDMHg = false` near the top |
| Figure 6A, changing the demethylation rate | `runDemethylationRange.m` |
| Figure 6B, changing the upwelling speed | `runMonteCarlo.m` |
| Average published methylation and demethylation rates | `calculatePublishedRates.m` |
| Average concentration of each species in the box | `calculateBoxAverages.m` |

These scripts calculate the values in the figures. They do not draw the final published versions.

`runMonteCarlo.m` loads saved results by default. To run the full simulation, set `useSavedResults = false` near the top. This runs the model 21,000 times and is slow. The saved results used a DMHg demethylation rate constant of 0.0214 per day, and the rates are picked at random, so a new run will differ slightly.

## How the box model fits together

`runBoxModel.m` runs these scripts in order. You don't need to run them yourself.

| Step | Script | What it does |
|---|---|---|
| 1 | `setParameters.m` | Sets the box size, weather, upwelling, mercury concentrations and deposition |
| 2 | `calculateInputs.m` | Calculates the starting amount of mercury, the particle budget, and mercury coming in |
| 3 | `calculateRates.m` | Sets the rate constant for every process |
| 4 | `runTimeSteps.m` | Steps the model through time |
| 5 | `calculateFluxes.m` | Calculates, prints and plots the final fluxes |

To test your own values, change concentrations in step 1 or rates in step 3.

## Shared functions

These are in the `functions` folder:

| Function | What it calculates | Used in |
|---|---|---|
| `evasionHg0.m` | Hg0 lost to the air, from Nightingale et al. (2000) | Parts 1 and 3 |
| `evasionDMHg.m` | DMHg lost to the air, from Nightingale et al. (2000) | Parts 1, 2 and 3 |
| `averageLight.m` | Average light in the water column | Part 3 |

## Two demethylation rates

The paper reports a **net** DMHg demethylation rate of 2.0% per day, from Part 2. The box model in Part 3 uses 2.1% per day (`kdm2_water = 0.021`). This is the total rate, which also accounts for new DMHg forming from MMHg and HgII at the same time (Equation S17 in the Supporting Information).

## Data

### Raw data

The mercury measurements are from the 2021 CCE LTER process cruise on R/V *Roger Revelle* (RR2105, also called P2107). They are free to download from the Biological and Chemical Oceanography Data Management Office (BCO-DMO):

| Dataset | What it contains | Link |
|---|---|---|
| Dissolved mercury | THg, MMHg, DMHg and Hg0 in seawater | https://doi.org/10.26008/1912/bco-dmo.926873.1 |
| Suspended particles | THg and MMHg on particles | https://doi.org/10.26008/1912/bco-dmo.926959.1 |

Chlorophyll *a*, dissolved organic carbon and primary production are from the CCE LTER program, available through the Environmental Data Initiative (https://portal.edirepository.org). The exact datasets are references 1, 2 and 9 in the paper's Supporting Information.

### Input files in this repository

These files hold averages calculated from the dissolved mercury dataset, not the raw measurements.

| File | Contents | Units |
|---|---|---|
| `THg_profile_average.xlsx` | THg by depth for the California Undercurrent and California Current. The Undercurrent profile is the average of Cycles 1 and 2 and Station 8. The California Current profile is the average of Stations S1 to S6. A second tab lists each station. | pM |
| `part3_box_model/HgReservoirsData.xlsx` | Average concentration of each species by depth | THg in pM, others in fM |

Particle values, including the sinking flux, are from Cui et al. (2024), listed under [How to cite](#how-to-cite). Sources for other values are in the code comments and the paper's Supporting Information.

### Water mass averages

These are the starting and ending values in Parts 1 and 2 (10 to 200 m, divided by 200 m):

| | California Undercurrent (start) | California Current (end) |
|---|---|---|
| DMHg | 0.0955 pM | 0.0295 pM |
| THg | 0.657 pM | 0.271 pM |

## Contact

For questions about this code, contact Amina Schartup at aschartup@ucsd.edu.

## Credits

The box model is based on the Lake Melville model by A. T. Schartup: Schartup et al. (2015), Freshwater discharges drive high levels of methylmercury in Arctic marine biota, *Proceedings of the National Academy of Sciences*, 112 https://doi.org/10.1073/pnas.1505541112. and Arctic Ocean model by A. L. Soerensen: Soerensen et al. (2016), A mass budget for mercury and methylmercury in the Arctic Ocean, *Global Biogeochemical Cycles*, 30 https://doi.org/10.1002/2015GB005280.

Funded by the National Science Foundation (OCE-2023046 and OCE-1637632).

## How to cite

**If you use this code**, please cite the paper:

> Adams, H. M., Cui, X., Lamborg, C. H., & Schartup, A. T. (2024). Dimethylmercury as a Source of Monomethylmercury in a Highly Productive Upwelling System. *Environmental Science & Technology*, 58(24), 10591-10600. https://doi.org/10.1021/acs.est.4c01112

**If you use the data**, please also cite the dataset, and add the date you downloaded it:

> Adams, H. M., Schartup, A. T., Lamborg, C., & Cui, X. (2024). Dissolved mercury (Hg) speciation in the California Current System from samples collected on R/V Roger Revelle cruise RR2105 in July to August 2021 (Version 1) [Data set]. Biological and Chemical Oceanography Data Management Office (BCO-DMO). https://doi.org/10.26008/1912/bco-dmo.926873.1

> Cui, X., Adams, H. M., Schartup, A. T., & Lamborg, C. (2024). Suspended particle total mercury and monomethylmercury in the California Current Ecosystem (CCE) determined from samples collected on R/V Roger Revelle cruise RR2105 (P2107) in July to August 2021 (Version 1) [Data set]. Biological and Chemical Oceanography Data Management Office (BCO-DMO). https://doi.org/10.26008/1912/bco-dmo.926959.1

**Particle results used in the model:**

> Cui, X., Adams, H. M., Stukel, M. R., Song, Y., Schartup, A. T., & Lamborg, C. H. (2024). Upwelling Enhances Mercury Particle Scavenging in the California Current System. *Environmental Science & Technology*, 58(35). https://doi.org/10.1021/acs.est.4c04308
