% TASK 03: EPOCH THE EEG, EXTRACT FEATURES, ATTACH LABELS
% Method follows BSP Lab 12. Labels come from the recording's own reference tracks.

clc; clear all; close all;
params_propofol;
S1 = load(fullfile(outDir,'s01_cases.mat'));  pick = S1.pick;
S2 = load(fullfile(outDir,'s02_clean.mat'));  pfilt = S2.p;

X = []; y = []; caseOf = []; tOf = []; bisOf = [];
good = false(0,1);          % logical, so X(good,:) indexes correctly
featNames = {};

for ci = 1:numel(pick)
    f = fullfile(caseDir, sprintf('case_%05d.mat', pick(ci)));
    if ~isfile(f), continue; end
    S = load(f); D = S.D;
    Fs = D.fs;
    F = pa_bsp_filters(Fs, pfilt);
    fprintf('case %d ... ', D.caseid);

    %% 3.1 CLEANING - TASK 02 CHAIN
    eeg = pa_bsp_clean(D.eeg, F);

    %% 3.2 EPOCH GRID AND REFERENCE TRACKS
    tg  = (D.info.anestart : epochSec : D.info.aneend-epochSec)';
    bis = pa_to_grid(D.bis_ref, tg);
    sqi = pa_to_grid(D.sqi,     tg);
    sr  = pa_to_grid(D.sr_ref,  tg);
    emg = pa_to_grid(D.emg_ref, tg);
    n = numel(tg); keep = false(n,1); Xc = [];

    %% 3.3 FEATURE EXTRACTION OF EACH EPOCH
    fp = struct('bands',bands,'entropyBand',entropyBand,'sefFrac',sefFrac, ...
                'subWinSec',subWinSec,'overlapFr',overlapFr);
    for a = 1:n
        % window ENDS at the grid time, so it only ever uses past samples
        i1 = round((tg(a) - D.eeg_t0)*Fs) + 1;
        i0 = i1 - round(featWinSec*Fs) + 1;
        if i0 < 1 || i1 > numel(eeg), continue; end
        seg = eeg(i0:i1);
        if any(~isfinite(seg)), continue; end
        [v, featNames] = pa_feat_extract(seg, Fs, fp);  % feature extraction
        % v = pa_feat_extract(x, Fs, p)
        Xc(end+1,:) = v';                   %#ok<SAGROW>
        keep(a) = true;
    end

    %% 3.4 DEPTH CLASS FROM THE REFERENCE, ARTEFACT FROM THE QUALITY TRACKS
    bk = bis(keep);
    cls = zeros(numel(bk),1);
    for c = 1:numel(classNames)
        cls(bk >= classEdges(c) & bk < classEdges(c+1)) = c;
    end
    sqk = sqi(keep); srk = sr(keep); emk = emg(keep);
    qual = (sqk >= sqiMin | isnan(sqk)) & (srk <= srMax | isnan(srk)) ...
         & (emk <= emgMax | isnan(emk)) & ~isnan(bk) & cls > 0;

    X = [X; Xc];  y = [y; cls];  good = [good; qual];           %#ok<AGROW>
    caseOf = [caseOf; repmat(D.caseid, numel(bk), 1)];          %#ok<AGROW>
    tOf = [tOf; tg(keep)];  bisOf = [bisOf; bk];                %#ok<AGROW>
    fprintf('%d epochs\n', numel(bk));
end
good = logical(good);

%% 3.5 ASSIGNING LABELS
featlabels = featNames
nFeat = numel(featlabels)

% Extract each variable
log_band_power = X(:, contains(featlabels,'log '));
band_fraction  = X(:, contains(featlabels,'fraction'));
alpha_beta     = X(:, strcmp(featlabels,'log alpha/beta'));
entropy        = X(:, strcmp(featlabels,'spectral entropy'));
edge_frequency = X(:, strcmp(featlabels,'SEF95'));

%% 3.6 EPOCH COUNTS
nEpochs = numel(y)
nUsable = sum(good)
for c = 1:numel(classNames)
    fprintf('%-14s %8d\n', classNames{c}, sum(y == c & good));
end
fprintf('artefact / poor quality: %d\n', sum(~good));

%% 3.7 DO THE FEATURES MOVE WITH DEPTH
figure;
subplot(2,1,1); plot(bisOf(good), entropy(good), '.'); grid on;
xlabel('reference depth index'); ylabel('spectral entropy');
title('spectral entropy against the monitor reference')
subplot(2,1,2); plot(bisOf(good), edge_frequency(good), '.'); grid on;
xlabel('reference depth index'); ylabel('SEF95 (Hz)');
title('spectral edge frequency against the monitor reference')
pa_savefig_png(figDir, 3, 1, 'features against reference');

r_entropy = corr(bisOf(good), entropy(good))
r_sef     = corr(bisOf(good), edge_frequency(good))

save(fullfile(outDir,'s03_features.mat'), 'X','y','good','caseOf','tOf','bisOf', ...
     'featNames','featlabels','entropy','edge_frequency','r_entropy','r_sef');
