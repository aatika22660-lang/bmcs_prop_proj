% MAKE_STUBS: write placeholder versions of s01_cases.mat and s05_index.mat so
% that task06 and task07 can be run and debugged before tasks 01 to 05 have
% been run on this machine.
%
% WHY THIS EXISTS
% task06 needs two things from the BSP half: a downloaded recording to fit the
% concentration-to-depth curve on, and the measurement delay tau_bsp from
% task05. Everything else in task06 and all of task07 is independent of the
% signal processing side. So one person can build the control half while
% another builds the signal half, and the two meet at task06.
%
% READ THIS BEFORE USING ANY NUMBER IT PRODUCES
% Every gain, margin and plant parameter that comes out of task06 and task07
% while these stubs are in place is PROVISIONAL. Two things change when the
% real data arrives:
%   - the Hill curve is fitted to a real patient instead of published values,
%     which moves the operating point and the slope, which moves K
%   - tau_bsp is measured instead of assumed, which moves the dead time L,
%     which moves every margin and therefore every gain
% So use this to get the code running and the figures drawn. Do NOT put any
% number from a stubbed run into the report. Re-run task06 to task09 once
% tasks 01 to 05 have produced the real .mat files.

clc; clear all; close all;
params_propofol;

%% S.1 Placeholder for s01_cases.mat
% An empty pick list is deliberate. task06 loops over it looking for downloaded
% recordings, finds none, and falls through to its published-values fallback
% for the Hill curve, which is exactly the behaviour we want here.
pick  = [];
good  = [];
hasCO = [];
need  = {'BIS/EEG1_WAV','BIS/BIS','Orchestra/PPF20_RATE', ...
         'Orchestra/PPF20_CE','Solar8000/ART_MBP'};
isStub = true;
save(fullfile(outDir,'s01_cases.mat'), 'pick','good','hasCO','need','isStub');

%% S.2 Placeholder for s05_index.mat
% tau_bsp is the delay the moving average in task05 adds to the measurement.
% A moving average of smoothN samples delays the signal by about (smoothN-1)/2
% samples, and each sample is one epoch. That is a hand-checkable estimate, not
% a measurement, which is why it is flagged as a stub.
tauSamples = round((smoothN - 1)/2);
tau_bsp    = tauSamples * epochSec / 60;      % minutes
Hlo = NaN; Hhi = NaN; r = NaN; rmse = NaN; bias = NaN;
idxSm = []; idxRaw = [];
isStub = true;
save(fullfile(outDir,'s05_index.mat'), 'Hlo','Hhi','smoothN','tau_bsp', ...
     'r','rmse','bias','idxSm','idxRaw','isStub');

%% S.3 Say plainly what was written
smoothN
tauSamples
tau_bsp
disp('Wrote PLACEHOLDER out/s01_cases.mat and out/s05_index.mat.')
disp('task06 and task07 will now run. Every number they produce is provisional.')
disp('Delete both files and run tasks 01 to 05 for real before writing the report.')
