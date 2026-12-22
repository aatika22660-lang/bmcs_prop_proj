% TASK 01: SELECT AND DOWNLOAD THE VITALDB CASES, THEN CHECK ONE
% Method follows BSP Lab 09 (load a real recording from a public database and
% read the waveform before processing it). This task is a gate.

clc; clear all; close all;
params_propofol;

%% 1.1 THE CASE AND TRACK INDEX TABLES
fprintf('Fetching the case and track lists...\n');
cases = pa_fetch_vitaldb('cases', rawDir);
trks  = pa_fetch_vitaldb('trks',  rawDir);
fprintf('%d cases in the database, %d tracks in total\n', height(cases), height(trks));

%% 1.2 CASES CARRYING EVERY TRACK WE NEED
need = {'BIS/EEG1_WAV', ...         % raw EEG
        'BIS/BIS', ...              % monitor depth value, our reference
        'Orchestra/PPF20_RATE', ... % infusion rate
        'Orchestra/PPF20_CE', ...   % pump concentration estimate
        'Solar8000/ART_MBP'};       % blood pressure
ok = true(height(cases),1);
for k = 1:numel(need)
    ok = ok & ismember(cases.caseid, trks.caseid(strcmp(trks.tname, need{k})));
end
good = cases(ok,:);
good = good(contains(string(good.ane_type), 'General'), :);
good = good((good.aneend - good.anestart) > minAneMinutes*60, :);
fprintf('%d cases have every track, are general anaesthesia, and run over %d minutes\n', ...
        height(good), minAneMinutes);

%% 1.3 HOW MANY ALSO MEASURE CARDIAC OUTPUT
coTracks = {'Vigileo/CO','EV1000/CO','Vigilance/CO'};
hasCO = ismember(good.caseid, trks.caseid(ismember(trks.tname, coTracks)));
fprintf('%d of those also carry a cardiac output track\n', sum(hasCO));

%% 1.4 PICK, WITH a FIXED SEED
rng(rngSeed);
pick = good.caseid(randperm(height(good), min(nCases, height(good))));
fprintf('\nUsing these cases: %s\n', mat2str(pick'));

%% 1.5 DOWNLOAD
for i = 1:numel(pick)
    f = fullfile(caseDir, sprintf('case_%05d.mat', pick(i)));
    if isfile(f)
        fprintf('case %d already here (%d of %d)\n', pick(i), i, numel(pick));
        continue
    end
    fprintf('downloading case %d (%d of %d)...\n', pick(i), i, numel(pick));
    D = pa_load_case(pick(i), cases, trks, rawDir);
    save(f, 'D');
end

%% 1.6 LOOK AT ONE CASE
S = load(fullfile(caseDir, sprintf('case_%05d.mat', pick(1))));  D = S.D;
t0 = D.info.anestart;  t1 = D.info.aneend;
tg  = (t0:epochSec:t1)';
bis = pa_to_grid(D.bis_ref,  tg);
u   = pa_to_grid(D.u_real,   tg);
MAP = pa_to_grid(D.MAP_real, tg);
mid = round((t0+t1)/2);
i0  = round((mid - D.eeg_t0)*D.fs) + 1;
seg = D.eeg(i0 : min(numel(D.eeg), i0 + 10*D.fs - 1));

figure;
subplot(3,1,1); plot((0:numel(seg)-1)/D.fs, seg); grid on;
xlabel('time (s)'); ylabel('EEG (uV)');
title(sprintf('case %d: ten seconds of raw EEG, fs = %d Hz', D.caseid, D.fs));
subplot(3,1,2);
yyaxis left;  plot((tg-t0)/60, bis); ylabel('depth index (monitor)');
yyaxis right; plot((tg-t0)/60, u);   ylabel('infusion (mL/h)');
grid on; xlabel('time (min)'); legend('depth','infusion','Location','best');
subplot(3,1,3); plot((tg-t0)/60, MAP); grid on;
xlabel('time (min)'); ylabel('MAP (mmHg)');
pa_savefig_png(figDir, 1, 1, 'one case, raw');

fprintf('\nDepth should FALL as infusion RISES.\n');

save(fullfile(outDir,'s01_cases.mat'), 'pick', 'good', 'hasCO', 'need');
