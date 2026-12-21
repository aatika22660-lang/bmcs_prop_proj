% TASK 01: Select the VitalDB cases that carry every signal the project needs,
% download them, and check that what arrived makes sense before anything is
% built on it.
%
% Same method as BSP Lab 09 (load a real recording from a public database, plot
% it, and read the waveform before processing it). This task is a gate: nothing
% downstream is worth starting until the figure at the end looks right.

clc; clear all; close all;
params_propofol;

%% 1.1 The two index tables
% Neither of these is a recording. One lists every case with its clinical
% details, the other lists every signal track in every case. They are cached,
% so this is slow once and instant afterwards.
fprintf('Fetching the case and track lists...\n');
cases = pa_fetch_vitaldb('cases', rawDir);
trks  = pa_fetch_vitaldb('trks',  rawDir);
fprintf('%d cases in the database, %d tracks in total\n', height(cases), height(trks));

%% 1.2 Which cases carry everything we need
need = {'BIS/EEG1_WAV', ...        % the raw EEG, what the BSP half works on
        'BIS/BIS', ...             % the monitor's own depth value, our reference
        'Orchestra/PPF20_RATE', ...% what went into the patient
        'Orchestra/PPF20_CE', ...  % the pump's own concentration estimate
        'Solar8000/ART_MBP'};      % blood pressure, for the safety limit
ok = true(height(cases),1);
for k = 1:numel(need)
    ok = ok & ismember(cases.caseid, trks.caseid(strcmp(trks.tname, need{k})));
end
good = cases(ok,:);
good = good(contains(string(good.ane_type), 'General'), :);
good = good((good.aneend - good.anestart) > minAneMinutes*60, :);
fprintf('%d cases have every track, are general anaesthesia, and run over %d minutes\n', ...
        height(good), minAneMinutes);

%% 1.3 How many of them also measure cardiac output
% This decides whether the three severity levels are measured or assumed.
coTracks = {'Vigileo/CO','EV1000/CO','Vigilance/CO'};
hasCO = ismember(good.caseid, trks.caseid(ismember(trks.tname, coTracks)));
fprintf('%d of those also carry a cardiac output track\n', sum(hasCO));
if sum(hasCO) < 5
    fprintf('   -> too few. The severity levels stay as stated assumptions.\n');
else
    fprintf('   -> enough to measure the severity levels from data.\n');
end

%% 1.4 Pick, with a fixed seed so the same cases come back every time
rng(rngSeed);
pick = good.caseid(randperm(height(good), min(nCases, height(good))));
fprintf('\nUsing these cases: %s\n', mat2str(pick'));

%% 1.5 Download them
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

%% 1.6 Look at one, and check three things
% - is the sample rate what we think it is
% - do the three clocks line up
% - does the depth value fall when the infusion rate rises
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
xlabel('Time (s)'); ylabel('EEG (uV)');
title(sprintf('Case %d: ten seconds of raw EEG, fs = %d Hz', D.caseid, D.fs));
subplot(3,1,2);
yyaxis left;  plot((tg-t0)/60, bis); ylabel('Depth index (monitor)');
yyaxis right; plot((tg-t0)/60, u);   ylabel('Infusion (mL/h)');
grid on; xlabel('Time (min)'); legend('depth','infusion','Location','best');
subplot(3,1,3); plot((tg-t0)/60, MAP); grid on;
xlabel('Time (min)'); ylabel('MAP (mmHg)');
pa_savefig_png(figDir, 1, 1, 'one case, raw');

fprintf('\nCheck the figure: EEG should look like EEG, depth should FALL as\n');
fprintf('infusion RISES, and pressure should sag after induction.\n');

%% save for the next task
save(fullfile(outDir,'s01_cases.mat'), 'pick', 'good', 'hasCO', 'need');
