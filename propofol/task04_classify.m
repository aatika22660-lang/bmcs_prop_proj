% TASK 04: Decide which of four depth classes each epoch belongs to, two ways,
% and measure what every part of the processing chain contributes.
%
% Neither manual has a classification lab, so the structure here is mine: a
% simple threshold rule first, a trained model second, then an ablation table
% that removes one feature group at a time. The threshold rule is the thing the
% trained model has to beat before the extra machinery is worth defending.
% This is the task the signal processing outcome is marked on.

clc; clear all; close all;
params_propofol;
load(fullfile(outDir,'s03_features.mat'));

X = X(good,:); y = y(good); caseOf = caseOf(good); bisOf = bisOf(good);
cases = unique(caseOf);
fprintf('%d usable epochs from %d cases\n', numel(y), numel(cases));

%% 4.1 Split by patient, never by epoch
% Epochs from one recording are not independent of each other. Mixing them
% across the split gives a flattering number that means nothing, because the
% model has already seen that patient's own EEG.
rng(rngSeed);
cases = cases(randperm(numel(cases)));
nTest = max(1, round(0.3*numel(cases)));
testCases  = cases(1:nTest);
trainCases = cases(nTest+1:end);
isTest  = ismember(caseOf, testCases);
isTrain = ~isTest;
fprintf('train on %d cases, test on %d held-out cases\n', numel(trainCases), numel(testCases));

%% 4.2 The baseline: one threshold on spectral entropy
% This is the simple method, and it is the thing the trained model has to beat
% before any of the extra machinery is worth defending.
ent = X(:, strcmp(featNames,'spectral entropy'));
edges = zeros(1, numel(classNames)-1);
for c = 1:numel(classNames)-1
    a = median(ent(isTrain & y == c));
    b = median(ent(isTrain & y == c+1));
    edges(c) = (a + b)/2;                 % cut halfway between the two classes
end
edges = sort(edges);
yRule = ones(size(ent));
for c = 1:numel(edges)
    yRule(ent > edges(c)) = c + 1;
end
[accRule, Crule] = pa_confusion_report(y(isTest), yRule(isTest), classNames, ...
                                    'THRESHOLD RULE on entropy alone');

%% 4.3 The trained model: a linear discriminant on all the features
M = pa_lda_train(X(isTrain,:), y(isTrain));
yLda = pa_lda_apply(M, X(isTest,:));
[accLda, Clda] = pa_confusion_report(y(isTest), yLda, classNames, ...
                                  'LINEAR DISCRIMINANT on every feature');

fprintf('\nThreshold rule %.1f %%, trained model %.1f %%, difference %+.1f points\n', ...
        100*accRule, 100*accLda, 100*(accLda - accRule));

%% 4.4 The ablation: what is each part of the chain actually worth
% One row per feature group taken away. If a step changes nothing, that is a
% result worth reporting, not a result worth hiding.
groups = {'all features', 1:numel(featNames)};
drop = { 'without entropy',      ~strcmp(featNames,'spectral entropy')
         'without band powers',  cellfun(@isempty, strfind(featNames,'log '))
         'without the fractions',cellfun(@isempty, strfind(featNames,'fraction'))
         'without SEF95',        ~strcmp(featNames,'SEF95')
         'without alpha/beta',   ~strcmp(featNames,'log alpha/beta') };

fprintf('\n%-26s %10s %10s\n', 'feature set', 'accuracy', 'change');
fprintf('%-26s %9.1f%% %10s\n', 'all features', 100*accLda, '-');
rows = {'all features', 100*accLda, 0};
for r = 1:size(drop,1)
    cols = drop{r,2};
    if ~any(cols), continue; end
    Mr = pa_lda_train(X(isTrain,cols), y(isTrain));
    yr = pa_lda_apply(Mr, X(isTest,cols));
    a  = mean(yr == y(isTest));
    fprintf('%-26s %9.1f%% %+9.1f\n', drop{r,1}, 100*a, 100*(a - accLda));
    rows(end+1,:) = {drop{r,1}, 100*a, 100*(a-accLda)};        %#ok<SAGROW>
end
fprintf('\nA row near zero means that feature group is carrying nothing on its own.\n');
fprintf('Say so in the report. Removing it, or keeping it with a reason, are both\n');
fprintf('good answers. Saying nothing is not.\n');

%% 4.5 Note for the report
% The filter ablation - rebuilding the chain without the notch, without the
% high-pass - is run by changing params_propofol.m and re-running tasks 02 to 04. Record
% the accuracy each time in the same table.

figure;
imagesc(Clda); colorbar; axis square;
set(gca,'XTick',1:numel(classNames),'XTickLabel',classNames, ...
        'YTick',1:numel(classNames),'YTickLabel',classNames);
xlabel('Classified as'); ylabel('Actually');
title(sprintf('Held-out patients, %.1f %% correct', 100*accLda));
pa_savefig_png(figDir, 4, 1, 'confusion matrix');

save(fullfile(outDir,'s04_classify.mat'), 'M','edges','accRule','accLda', ...
     'Crule','Clda','rows','testCases','trainCases','featNames','classNames');
