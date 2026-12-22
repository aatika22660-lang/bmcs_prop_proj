% PARAMS  Every tunable number for the project, in one place.
% Run this line at the top of every task script:  params_propofol;
%
% Closed-Loop Control of Propofol Anaesthesia in Patients with Heart Disease
% Ziauddin University, Faculty of Engineering, Science, Technology and Management

%% 0.1 folders
projDir = fileparts(mfilename('fullpath'));
if isempty(projDir), projDir = pwd; end
libDir  = fullfile(projDir, 'lib');
caseDir = fullfile(projDir, 'cases');
rawDir  = fullfile(caseDir, 'raw');
outDir  = fullfile(projDir, 'out');
figDir  = fullfile(projDir, 'figs');
addpath(libDir);
for d = {caseDir, rawDir, outDir, figDir}
    if ~exist(d{1}, 'dir'), mkdir(d{1}); end
end

%% 0.2 which recordings to use
nCases        = 5;      % raise to 25 once the chain runs clean
rngSeed       = 1;      % fixed so the same cases come back every time
minAneMinutes = 60;     % ignore anything shorter than this

%% 0.3 the EEG chain
fsDefault = 128;        % Hz, the rate the BIS monitor records EEG at
fMains    = 60;         % Hz. Korea runs 60. Pakistan runs 50 - say which in the report
notchBW   = 2;          % Hz, width of the notch
fHigh     = 0.5;        % Hz, high-pass corner, removes drift
fBandHigh = 45;         % Hz, low-pass corner of the band-pass
filtOrder = 4;
epochSec   = 2;         % one epoch = one controller sample
featWinSec = 20;        % EEG window each epoch's features are taken from
overlapFr  = 0.5;       % overlap between Welch sub-windows
subWinSec  = 1;         % Welch sub-window length

%% 0.4 EEG bands (Lab 11 of the BSP manual)
bands = struct( ...
    'delta', [0.5  4], ...
    'theta', [4    8], ...
    'alpha', [8   13], ...
    'beta',  [13  30], ...
    'gamma', [30  45]);
entropyBand = [0.8 32];  % band the spectral entropy is taken over
indexFeature = 'all';    % feature the 0-100 index is built from.
                         % 'SEF95', 'spectral entropy', or 'all' to fit every
                         % feature at once. task03 prints the correlation of
                         % each, so this is a measured choice, not a preference.
sefFrac     = 0.95;      % spectral edge frequency, 95 % of power below it

%% 0.5 depth classes, cut on the recorded reference index
classEdges = [0 40 60 85 100.1];
classNames = {'deep', 'adequate', 'light', 'awake'};

%% 0.6 what counts as a usable epoch
sqiMin = 50;    % signal quality index below this = artefact
srMax  = 10;    % suppression ratio above this = artefact
emgMax = 55;    % EMG power above this = artefact

%% 0.7 the index the controller sees
smoothN   = 8;      % epochs in the moving average
idxTarget = 50;     % the depth we hold

%% 0.8 patient, nominal
ageY = 60; weightKg = 75; heightCm = 170; sexMale = true;
MAP0 = 90;          % mmHg before any drug
cMAP = 6;           % mmHg lost per ug/mL of effect-site concentration
MAPfloor = 60;      % mmHg, must not go below

%% 0.9 cardiac severity levels (clearance scales with cardiac output)
tierNames = {'normal', 'mild-moderate', 'severe'};
tierCO    = [1.00, 0.75, 0.55];   % fraction of normal cardiac output

%% 0.10 pump and controller
Ts    = epochSec / 60;   % min, controller sample time
uMax  = 12;              % mg/min, pump ceiling
uMin  = 0;               % mg/min, pump floor
Tt    = 0.5;             % min, anti-windup back-calculation time
GMmin = 6;               % dB,  gain margin we insist on
PMmin = 60;              % deg, phase margin we insist on
wcMax = 0.4;             % rad/min, crossover we will not go above

%% 0.11 metrics
settleBand = 5;          % index units either side of target
tEnd       = 40;         % min, length of a simulated run
