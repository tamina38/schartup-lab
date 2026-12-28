function R = averageLight(x1, x2, RAD, DOC, Chla)
%% averageLight.m
% Calculates the average light between two depths. Light fades with depth
% because water, dissolved organic carbon (DOC) and chlorophyll a absorb it.
%
% Inputs:
%   x1      top depth (m)
%   x2      bottom depth (m)
%   RAD     shortwave radiation at the surface (W/m^2)
%   DOC     dissolved organic carbon (mg/L)
%   Chla    chlorophyll a (mg/L)
%
% Output:
%   R       average light between x1 and x2 (W/m^2)
%
% Uses 450 nm, about halfway through the visible spectrum, as a
% representative wavelength. Absorption coefficients are from the USEPA EXAMS
% model (http://www.epa.gov/ceampubl/swater/exams/index.html).

%% How much each component absorbs at 450 nm

nwater      =   0.0145;                             % water (1/m)
nChla       =   55;                                 % chlorophyll a (1/m per mg/L)
nDOC        =   0.654;                              % DOC (1/m per mg/L)

n           =   nwater + nDOC*DOC + nChla*Chla;     % total (1/m)

%% Average light, from the Beer-Lambert law (Schwarzenbach et al., 1993)

R           =   1/(x2-x1)*RAD/n*(exp(n*x1)-exp(-n*x2));

%% Reference

% Schwarzenbach, R.P., Gschwend, P.M. and Imboden, D.M., 1993. Environmental
% Organic Chemistry. John Wiley & Sons, New York.

end
