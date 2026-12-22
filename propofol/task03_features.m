% TASK 03: Cut every recording into epochs, take a Welch spectrum of each, pull
% out the features, and attach a depth label and an artefact flag to each epoch.
%
% Same method as BSP Lab 12 (feature extraction from EEG, one row per segment,
% named feature labels, then each feature group pulled out as its own variable).
% Lab 12 names spectral entropy explicitly; it is the feature the controller
% ends up using.
%
% The labels are the part no lab in either manual provides. Every BSP lab works
% on a signal where the answer is known in advance or is not needed.
% Classification needs labels, so they come from the recording's own reference
% tracks (the monitor's index, the signal quality index, the suppression ratio).

clc; clear all; close all;
params_propofol;
S1 = load(fullfile(outDir,'s01_cases.mat'));  pick = S1.pick;
S2 = load(fullfile(outDir,'s02_clean.mat'));  pfilt = S2.p;

X = []; y = []; caseOf = []; tOf = []; bisOf = [];
good = false(0,1);      % must start logical, see the note at 3.5
featNames = {};

for ci = 1:numel(pick)
    f = fullfile(caseDir, sprintf('case_%05d.mat', pick(ci)));
    if ~isfile(f), continue; end
    S = load(f); D = S.D;
    Fs = D.fs;                              % sampling frequency
    F = pa_bsp_filters(Fs, pfilt);
    fprintf('case %d ... ', D.caseid);

    %% 3.1 Clean the whole recording once, with task 02's chain
    eeg = pa_bsp_clean(D.eeg, F);

    %% 3.2 The epoch grid, and the reference tracks on the same grid
    t0 = D.info.anestart; t1 = D.info.aneend;
    tg  = (t0:epochSec:t1-epochSec)';
    bis = pa_to_grid(D.bis_ref,  tg);
    sqi = pa_to_grid(D.sqi,      tg);
    sr  = pa_to_grid(D.sr_ref,   tg);
    emg = pa_to_grid(D.emg_ref,  tg);

    n = numel(tg); keep = false(n,1);
    Xc = [];

    %% 3.3 Welch spectrum of each epoch, then its features
    % [v, names] = pa_feat_extract(Pxx, f, p)
    % [Pxx, f]   = pa_psd_welch(x, Fs, subWinSec, overlapFr)
    for a = 1:n
        i0 = round((tg(a) - D.eeg_t0)*Fs) + 1;
        i1 = i0 + round(epochSec*Fs) - 1;
        if i0 < 1 || i1 > numel(eeg), continue; end
        seg = eeg(i0:i1);
        if any(~isfinite(seg)), continue; end
        [Pxx, fr] = pa_psd_welch(seg, Fs, subWinSec, overlapFr);
        [v, nm]   = pa_feat_extract(Pxx, fr, struct('bands',bands, ...
                       'entropyBand',entropyBand,'sefFrac',sefFrac));
        if isempty(featNames), featNames = nm; end
        Xc(end+1,:) = v';                                      %#ok<SAGROW>
        keep(a) = true;
    end

    %% 3.4 Labels: depth class from the reference index, artefact from quality
    bk = bis(keep);
    cls = zeros(numel(bk),1);
    for c = 1:numel(classNames)
        cls(bk >= classEdges(c) & bk < classEdges(c+1)) = c;
    end
    qual = true(numel(bk),1);
    sqk = sqi(keep); srk = sr(keep); emk = emg(keep);
    if any(~isnan(sqk)), qual = qual & (sqk >= sqiMin | isnan(sqk)); end
    if any(~isnan(srk)), qual = qual & (srk <= srMax  | isnan(srk)); end
    if any(~isnan(emk)), qual = qual & (emk <= emgMax | isnan(emk)); end
    qual = qual & ~isnan(bk) & cls > 0;

    X      = [X; Xc];                %#ok<AGROW>
    y      = [y; cls];               %#ok<AGROW>
    good   = [good; qual];           %#ok<AGROW>
    caseOf = [caseOf; repmat(D.caseid, numel(bk), 1)];   %#ok<AGROW>
    tOf    = [tOf; tg(keep)];        %#ok<AGROW>
    bisOf  = [bisOf; bk];            %#ok<AGROW>
    fprintf('%d epochs\n', numel(bk));
end

%% 3.5 Assigning Labels
% good has to be a logical mask, because everything below indexes with it.
% Starting it as [] would make it double - [] is a double, and appending
% logicals to a double gives a double - so it would hold 1s and 0s instead of
% true and false, and X(good,:) would fail with "array indices must be positive
% integers". It is forced here as well as initialised above, so that stays true
% however the loop above is edited.
good = logical(good);

% featNames comes back from pa_feat_extract, so the list below is written out only
% to show what the columns are, in the order they sit in X.
featlabels = featNames
nFeat = numel(featlabels)

% Extract each variable
log_band_power  = X(:, ~cellfun(@isempty, strfind(featlabels,'log ')));
band_fraction   = X(:, ~cellfun(@isempty, strfind(featlabels,'fraction')));
alpha_beta      = X(:, strcmp(featlabels,'log alpha/beta'));
entropy         = X(:, strcmp(featlabels,'spectral entropy'));
edge_frequency  = X(:, strcmp(featlabels,'SEF95'));

%% 3.6 What we ended up with
nEpochs = numel(y)
nUsable = sum(good)
fprintf('%d epochs from %d cases, %d usable\n', numel(y), numel(unique(caseOf)), sum(good));
fprintf('%-14s %8s\n', 'class', 'epochs');
for c = 1:numel(classNames)
    fprintf('%-14s %8d\n', classNames{c}, sum(y == c & good));
end
fprintf('artefact / poor quality: %d\n', sum(~good));

%% 3.7 Does spectral entropy move with depth at all
% If this scatter has no slope, the whole BSP half is built on nothing and the
% rest of the project is not worth running.
figure;
subplot(2,1,1); plot(bisOf(good), entropy(good), '.');
grid on;
xlabel('Reference depth index');
ylabel('Spectral entropy');
title('Spectral Entropy Against the Monitor Reference')
subplot(2,1,2); plot(bisOf(good), edge_frequency(good), '.');
grid on;
xlabel('Reference depth index');
ylabel('SEF95 (Hz)');
title('Spectral Edge Frequency Against the Monitor Reference')
pa_savefig_png(figDir, 3, 1, 'features against reference');

r_entropy = corr(bisOf(good), entropy(good))
r_sef     = corr(bisOf(good), edge_frequency(good))

save(fullfile(outDir,'s03_features.mat'), 'X','y','good','caseOf','tOf','bisOf', ...
     'featNames','featlabels','entropy','edge_frequency','r_entropy','r_sef');
