% TASK 06: STATE-SPACE PATIENT MODEL, REDUCED PLANT, SEVERITY LEVELS
% Method follows Lab 08 (state-space, eig, ss2tf), on a four-compartment drug
% model instead of the manual's two.

clc; clear all; close all;
params_propofol;
S1 = load(fullfile(outDir,'s01_cases.mat'));
S5 = load(fullfile(outDir,'s05_index.mat'));

if isfield(S1,'isStub') || isfield(S5,'isStub')
    disp('*********************************************************')
    disp('*  STUBBED RUN. s01 and/or s05 are placeholders.        *')
    disp('*  Every number below is PROVISIONAL. Re-run tasks 01   *')
    disp('*  to 05 for real before using any of it in the report. *')
    disp('*********************************************************')
end

%% 6.1 STATE-SPACE MODEL OF THE PATIENT
% Rate constants (per minute), Schnider's parameters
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
sys = ss(A, B, C, D);
disp(['states = ' num2str(size(A,1)) ', input = ' num2str(size(B,2)) ...
      ', output = ' num2str(size(C,1))])
lambda = eig(A)

% Check the matrices written out above against the ones pa_pk_schnider builds
check = max(max(abs(A - P.A)))

% Convert to transfer function
[num4, den4] = ss2tf(A, B, C, D)
G4 = tf(num4, den4);

% Plot unit step response
t = 0:0.1:100;
figure;
% step returns the data so the axis labels stay ours. calling step with
% no outputs draws its own 'Time (seconds)' label and ours lands beside it.
[y4, t4] = step(sys, t);
plot(t4, y4);
grid on;
xlabel('time (minutes)');
ylabel('effect-site concentration (ug/mL)');
title('four compartment drug model: step response');
pa_savefig_png(figDir, 6, 1, 'state space step response');

%% 6.2 FIT THE CONCENTRATION-TO-DEPTH CURVE ON a REAL CASE
% [H, rmse] = pa_hill_fit(Ce, index, E0)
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
xlabel('effect-site concentration (ug/mL)');
ylabel('depth index');
title('concentration to depth');
legend('fitted curve', sprintf('target index = %d', idxTarget), 'Location', 'best');
pa_savefig_png(figDir, 6, 2, 'response curve');

%% 6.3 LINEARISE AT THE DEPTH WE HOLD
Ceop  = pa_hill(idxTarget, H, true)
d     = 1e-3;
slope = (pa_hill(Ceop+d,H) - pa_hill(Ceop-d,H))/(2*d)
u_ss  = Ceop * P.Cl1          % infusion needed to hold that concentration
uMax

%% 6.4 REDUCE TO SECOND ORDER WITH DEAD TIME
% Lab 13 tunes against num and den, so the fourth-order model has to go.
R = pa_plant_reduce(A, B, slope, 20);

K  = R.K
T1 = R.T1
T2 = R.T2
L  = R.L + S5.tau_bsp         % patient's own delay + the EEG chain's
rmseFit = R.rmse

% build transfer function
num = K;
den = conv([T1 1], [T2 1]);
Gp_nodelay = tf(num, den);
disp(['num = ' num2str(num)])
disp(['den = ' num2str(den)])
[nd, dd] = pade(L, 3);
Gp = Gp_nodelay * tf(nd, dd);
Hfb = [1];
M = feedback(Gp, Hfb);
poles_open = roots(den)
dc_gain = dcgain(Gp_nodelay)
bw = bandwidth(Gp_nodelay)
[wn, zeta] = damp(Gp_nodelay);
wn = wn(1); zeta = zeta(1);
wn
zeta

figure;
[y1, t1] = step(Gp, 30);
[y2, t2] = step(M, 30);
plot(t1, y1); hold on;
plot(t2, y2);
grid on;
xlabel('time (minutes)');
ylabel('depth index change');
title('reduced plant: open loop and uncompensated closed loop');
legend('open loop (Gp)', 'closed loop, no controller (M)', 'Location', 'best');
pa_savefig_png(figDir, 6, 3, 'open and uncompensated closed loop');

si = stepinfo(M);
fprintf('rise time = %.4f min\n', si.RiseTime);
fprintf('settling time = %.4f min\n', si.SettlingTime);
fprintf('overshoot = %.2f %%\n', si.Overshoot);
disp('closed loop poles:')
disp(pole(M))
fprintf('stable? %d\n', isstable(M));

%% 6.5 THE THREE CARDIAC SEVERITY LEVELS
% A weaker heart clears the drug slower, so the same infusion lands harder.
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
