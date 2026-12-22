function P = pa_pk_schnider(ageY, weightKg, heightCm, sexMale, coScale)
% PA_PK_SCHNIDER  Three compartments plus an effect site, Schnider's parameters.
% This is the model Lab 08 of the BMCS manual builds, with one more compartment.
% coScale scales clearance with cardiac output: 1 is a normal heart, less than 1
% is a heart that moves less blood per minute, so the drug is cleared slower.
if nargin < 5, coScale = 1; end
if sexMale
    lbm = 1.1*weightKg - 128*(weightKg/heightCm)^2;
else
    lbm = 1.07*weightKg - 148*(weightKg/heightCm)^2;
end
P.V1  = 4.27;
P.V2  = 18.9 - 0.391*(ageY - 53);
P.V3  = 238;
P.Cl1 = (1.89 + 0.0456*(weightKg-77) - 0.0681*(lbm-59) + 0.0264*(heightCm-177)) * coScale;
P.Cl2 = (1.29 - 0.024*(ageY-53)) * coScale;
P.Cl3 = 0.836 * coScale;
P.ke0 = 0.456;
P.lbm = lbm;
k10 = P.Cl1/P.V1;  k12 = P.Cl2/P.V1;  k21 = P.Cl2/P.V2;
k13 = P.Cl3/P.V1;  k31 = P.Cl3/P.V3;
% states are drug amounts in each compartment, plus effect-site concentration
P.A = [ -(k10+k12+k13)   k21    k31    0
          k12           -k21     0     0
          k13             0    -k31    0
          P.ke0/P.V1      0      0   -P.ke0 ];
P.B = [1; 0; 0; 0];
P.C = [0 0 0 1];        % output is effect-site concentration
P.D = 0;
P.k = struct('k10',k10,'k12',k12,'k21',k21,'k13',k13,'k31',k31);
end
