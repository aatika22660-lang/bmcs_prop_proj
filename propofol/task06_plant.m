% TASK 06: Build the patient as a state-space model, find its eigenvalues,
% convert it to a transfer function, reduce it to second order with dead time,
% and build the three cardiac severity levels.
%
% Same method as Lab 08 (state-space, eig, ss2tf), on a four-compartment drug
% model instead of the manual's two.

clc; clear all; close all;
params_propofol;
S1 = load(fullfile(outDir,'s01_cases.mat'));
S5 = load(fullfile(outDir,'s05_index.mat'));

% Warn loudly if either input is a placeholder written by make_stubs_propofol.m, so a
% provisional number can never reach the report without someone noticing.
if isfield(S1,'isStub') || isfield(S5,'isStub')
    disp('*********************************************************')
    disp('*  STUBBED RUN. s01 and/or s05 are placeholders.        *')
    disp('*  Every number below is PROVISIONAL. Re-run tasks 01   *')
    disp('*  to 05 for real before using any of it in the report. *')
    disp('*********************************************************')
end

%% 6.1 State-space model of the patient
% Rate constants (per minute), Schnider's parameters for this patient
P = pa_pk_schnider(ageY, weightKg, heightCm, sexMale, 1.0);

V1  = P.V1
V2  = P.V2
V3  = P.V3
k10 = P.k.k10
k12 = P.k.k12
k21 = P.k.k21
k13 = P.k.k13
k31 = P.k.k31
ke0 = P.ke0

% State-space matrices
% states: x1 blood, x2 fast tissue, x3 slow tissue, x4 effect site
A = [-(k10 + k12 + k13),  k21,   k31,    0
       k12,              -k21,    0,     0
       k13,                0,   -k31,    0
       ke0/V1,             0,     0,   -ke0]
B = [1; 0; 0; 0]
C = [0, 0, 0, 1]
D = 0

% Create space-state system and calculate eigen values
sys = ss(A, B, C, D)
lambda = eig(A)

% Check the matrices written out above against the ones pa_pk_schnider builds
check = max(max(abs(A - P.A)))

% Convert to transfer function
[num4, den4] = ss2tf(A, B, C, D)
G4 = tf(num4, den4);

% Plot unit step response
t = 0:0.1:100;
figure;
step(sys, t);
grid on;
xlabel('Time (minutes)');
ylabel('Effect-site concentration (ug/mL)');
title('Four Compartment Drug Model: Step Response');
pa_savefig_png(figDir, 6, 1, 'state space step response');

%% 6.2 Fit the concentration-to-depth curve on a real case
% The model above says where the drug goes, not how deep it makes the patient.
% The pump's concentration estimate and the monitor's depth value give both
% sides of that curve on the same recording.
fitted = false;
for ci = 1:numel(S1.pick)
    f = fullfile(caseDir, sprintf('case_%05d.mat', S1.pick(ci)));
    if ~isfile(f), continue; end
    S = load(f); D = S.D;
    tg  = (D.info.anestart:epochSec:D.info.aneend)';
    Ce  = pa_to_grid(D.Ce_real,  tg);
    bis = pa_to_grid(D.bis_ref,  tg);
    ok  = ~isnan(Ce) & ~isnan(bis) & Ce > 0;
    if sum(ok) < 200, continue; end
    [H, rmseH] = pa_hill_fit(Ce(ok), bis(ok), 95);
    fitted = true; fitCase = D.caseid; break
end
if ~fitted
    % Fallback decided in advance: published values, marked (assumed) in the report
    H = struct('E0',95,'Emax',87,'Ce50',3.5,'g',2.4); rmseH = NaN; fitCase = NaN;
    disp('No case had enough paired data. Using published values instead.')
end

fitCase
Ce50 = H.Ce50
g    = H.g
rmseH

figure;
cc = linspace(0,10,200);
plot(cc, pa_hill(cc,H), 'LineWidth', 1.4); hold on;
yline(idxTarget,'r--'); xline(pa_hill(idxTarget,H,true),'r--');
grid on;
xlabel('Effect-site concentration (ug/mL)');
ylabel('Depth index');
title('Concentration to Depth');
legend('Fitted curve', sprintf('Target index = %d', idxTarget), 'Location', 'best');
pa_savefig_png(figDir, 6, 2, 'response curve');

%% 6.3 Linearise at the depth we hold
Ceop  = pa_hill(idxTarget, H, true)
d     = 1e-3;
slope = (pa_hill(Ceop+d,H) - pa_hill(Ceop-d,H))/(2*d)
u_ss  = Ceop * P.Cl1          % infusion needed to hold that concentration
uMax

%% 6.4 Reduce to second order with dead time
% Lab 13 tunes against num and den, and Lab 14's controlSystemDesigner needs a
% linear model, so the fourth-order model with a curve on the end has to go.
R = pa_plant_reduce(A, B, slope, 20);

K  = R.K
T1 = R.T1
T2 = R.T2
L  = R.L + S5.tau_bsp         % patient's own delay + the EEG chain's
rmseFit = R.rmse

% build transfer function
num = K;
den = conv([T1 1], [T2 1]);
Gp_nodelay = tf(num, den)
[nd, dd] = pade(L, 3);
Gp = Gp_nodelay * tf(nd, dd);
Hfb = [1];
M = feedback(Gp, Hfb)
poles_open = roots(den)
dc_gain = dcgain(Gp_nodelay)
bw = bandwidth(Gp_nodelay)
[wn, zeta] = damp(Gp_nodelay);
wn = wn(1); zeta = zeta(1);
wn
zeta

figure;
step(Gp, 30); hold on;
step(M, 30);
grid on;
xlabel('Time (minutes)');
ylabel('Depth index change');
title('Reduced Plant: Open Loop and Uncompensated Closed Loop');
legend('Open loop (Gp)', 'Closed loop, no controller (M)', 'Location', 'best');
pa_savefig_png(figDir, 6, 3, 'open and uncompensated closed loop');

stepinfo(M)
disp(pole(M))
fprintf('stable? %d\n', isstable(M));

%% 6.5 The three cardiac severity levels
% A weaker heart moves less blood per minute, so the drug is cleared slower and
% the same infusion lands harder.
Ptier = cell(1,3); Rtier = cell(1,3);
disp('severity          K       T1      T2      L')
for i = 1:3
    Ptier{i} = pa_pk_schnider(ageY, weightKg, heightCm, sexMale, tierCO(i));
    Rtier{i} = pa_plant_reduce(Ptier{i}.A, Ptier{i}.B, slope, 20);
    disp(sprintf('%-14s %7.2f %7.2f %7.2f %7.2f', tierNames{i}, Rtier{i}.K, ...
         Rtier{i}.T1, Rtier{i}.T2, Rtier{i}.L + S5.tau_bsp))
end

isStub = isfield(S1,'isStub') || isfield(S5,'isStub');
save(fullfile(outDir,'s06_plant.mat'), 'isStub','P','A','B','lambda','H','Ceop', ...
     'slope','R','K','T1','T2','L','num','den','Ptier','Rtier','u_ss','fitCase','rmseH');
