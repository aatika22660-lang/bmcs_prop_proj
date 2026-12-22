% TASK 05: CALIBRATE ENTROPY INTO A 0-100 INDEX AND MEASURE ITS DELAY
% The feature comes from BSP Lab 12. The calibration, smoothing and delay
% measurement are mine. tau_bsp is the number task 07 is tuned against.

clc; clear all; close all;
params_propofol;
load(fullfile(outDir,'s03_features.mat'));

fprintf('building the index from: %s\n', indexFeature);
m    = good & ~isnan(bisOf);

%% 5.1 CALIBRATE ENTROPY ONTO THE CLINICAL SCALE
% the least squares fit of the feature onto the monitor's own scale. fitting
% is what keeps the index on the right scale: a two point calibration has to
% guess what the two points mean, and guessing wrong shifts everything.
if strcmpi(indexFeature, 'all')
    % every feature at once, which is what task04 showed carries the
    % information. the trailing column of ones is the intercept.
    % log alpha/beta is dropped because it is exactly log alpha minus log
    % beta, so keeping all three makes the fit rank deficient. it carries
    % nothing the other two do not, which is also why the task04 ablation
    % showed removing it changed the accuracy by 0.0 points.
    calCols = ~strcmp(featNames, 'log alpha/beta');
    A = [X(:,calCols), ones(size(X,1),1)];
    cal = A(m,:) \ bisOf(m);
    idxRaw = A * cal;
    fprintf('calibration: least squares on %d features\n', sum(calCols));
else
    calCols = strcmp(featNames, indexFeature);
    ent = X(:, calCols);
    cal = polyfit(ent(m), bisOf(m), 1)
    idxRaw = polyval(cal, ent);
    fprintf('calibration: index = %.4f * %s %+.4f\n', cal(1), indexFeature, cal(2));
end
idxRaw = min(100, max(0, idxRaw));

%% 5.2 SMOOTH, ONE CASE AT a TIME
idxSm = idxRaw;
for c = unique(caseOf)'
    k = caseOf == c;
    idxSm(k) = movmean(idxRaw(k), smoothN);
end

%% 5.3 DELAY COST OF THE SMOOTHING
% Found as the lag that best lines the smoothed index up with the raw one.
lags = 0:round(smoothN*1.5);
best = -inf; tauSamples = 0;
c1 = caseOf == caseOf(1);
a = idxRaw(c1); b = idxSm(c1);
for L = lags
    if L >= numel(a)-10, break; end
    r = corr(a(1:end-L), b(1+L:end));
    if r > best, best = r; tauSamples = L; end
end
% The feature window ends at the epoch time, so it represents the middle of
% that window: half its length is dead time too, on top of the smoothing.
tau_smooth = tauSamples * epochSec / 60;
tau_win    = (featWinSec/2) / 60;
tau_bsp    = tau_smooth + tau_win;        % minutes
fprintf('Smoothing %d epochs = %.3f min, %g s window = %.3f min, total %.3f min\n', ...
    smoothN, tau_smooth, featWinSec, tau_win, tau_bsp);

%% 5.4 AGREEMENT WITH THE MONITOR
r    = corr(idxSm(m), bisOf(m));
rmse = sqrt(mean((idxSm(m) - bisOf(m)).^2));
bias = mean(idxSm(m) - bisOf(m));
fprintf('\nAgainst the monitor: r = %.3f, RMSE = %.1f index units, bias = %+.1f\n', r, rmse, bias);

figure;
subplot(1,2,1);
plot(bisOf(m), idxSm(m), '.'); hold on; plot([0 100],[0 100],'k--'); grid on;
axis square; xlim([0 100]); ylim([0 100]);
xlabel('monitor index'); ylabel('our index');
title(sprintf('r = %.3f, RMSE = %.1f', r, rmse));
subplot(1,2,2);
k = caseOf == caseOf(1);
tm = (tOf(k) - min(tOf(k)))/60;
plot(tm, bisOf(k), 'k'); hold on;
plot(tm, idxRaw(k), 'c');
plot(tm, idxSm(k),  'r', 'LineWidth', 1.2);
grid on; xlabel('time (min)'); ylabel('index');
legend('monitor','ours, raw','ours, smoothed','Location','best');
title('one case through the whole operation');
pa_savefig_png(figDir, 5, 1, 'index against monitor');

save(fullfile(outDir,'s05_index.mat'), 'cal','calCols','indexFeature','smoothN','tau_bsp', ...
    'r','rmse','bias','idxSm','idxRaw');
