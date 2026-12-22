% TASK 04: CLASSIFY EACH EPOCH INTO ONE OF FOUR DEPTH CLASSES
% A threshold rule first, a trained model second, then an ablation table.
% Neither manual has a classification lab, so the structure here is mine.

clc; clear all; close all;
params_propofol;
load(fullfile(outDir,'s03_features.mat'));

X = X(good,:); y = y(good); caseOf = caseOf(good); bisOf = bisOf(good);
cases = unique(caseOf);
fprintf('%d usable epochs from %d cases\n', numel(y), numel(cases));

%% 4.1 SPLIT BY PATIENT, NEVER BY EPOCH
rng(rngSeed);
cases = cases(randperm(numel(cases)));
nTest = max(1, round(0.3*numel(cases)));
testCases  = cases(1:nTest);
trainCases = cases(nTest+1:end);
isTest  = ismember(caseOf, testCases);
isTrain = ~isTest;
fprintf('train on %d cases, test on %d held-out cases\n', numel(trainCases), numel(testCases));

%% 4.2 BASELINE - ONE THRESHOLD ON SPECTRAL ENTROPY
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

%% 4.3 TRAINED MODEL - LINEAR DISCRIMINANT ON EVERY FEATURE
% M = pa_lda_train(X, y)
M = pa_lda_train(X(isTrain,:), y(isTrain));
yLda = pa_lda_apply(M, X(isTest,:));
[accLda, Clda] = pa_confusion_report(y(isTest), yLda, classNames, ...
                                  'LINEAR DISCRIMINANT on every feature');

% the number both of them actually have to beat: always guessing the
% commonest class in the test set
nPer = zeros(1, numel(classNames));
for c = 1:numel(classNames)
    nPer(c) = sum(y(isTest) == c);
end
accMaj = max(nPer) / sum(isTest);

fprintf('\nmajority class baseline %.1f %%\n', 100*accMaj);
fprintf('threshold rule %.1f %%, trained model %.1f %%, difference %+.1f points\n', ...
        100*accRule, 100*accLda, 100*(accLda - accRule));
fprintf('trained model beats the majority baseline by %+.1f points\n', ...
        100*(accLda - accMaj));

%% 4.4 ABLATION - ONE FEATURE GROUP REMOVED PER ROW
drop = { 'without entropy',      ~strcmp(featNames,'spectral entropy')
         'without band powers',  ~contains(featNames,'log ')
         'without the fractions',~contains(featNames,'fraction')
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

%% 4.5 CONFUSION MATRIX ON THE HELD-OUT PATIENTS
figure;
imagesc(Clda); colorbar; axis square;
set(gca,'XTick',1:numel(classNames),'XTickLabel',classNames, ...
        'YTick',1:numel(classNames),'YTickLabel',classNames);
xlabel('classified as'); ylabel('actually');
title(sprintf('held-out patients, %.1f %% correct', 100*accLda));
pa_savefig_png(figDir, 4, 1, 'confusion matrix');

save(fullfile(outDir,'s04_classify.mat'), 'M','edges','accRule','accLda', ...
     'Crule','Clda','rows','testCases','trainCases','featNames','classNames','accMaj');
