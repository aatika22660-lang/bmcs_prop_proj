% TASK 05: CALIBRATE ENTROPY INTO A 0-100 INDEX AND MEASURE ITS DELAY
% The feature comes from BSP Lab 12. The calibration, smoothing and delay
% measurement are mine. tau_bsp is the number task 07 is tuned against.

clc; clear all; close all;
params_propofol;
load(fullfile(outDir,'s03_features.mat'));

ent  = X(:, strcmp(featNames, indexFeature));
fprintf('building the index from: %s\n', indexFeature);
m    = good & ~isnan(bisOf);

%% 5.1 CALIBRATE ENTROPY ONTO THE CLINICAL SCALE
nDeep  = sum(m & bisOf < 40);
nLight = sum(m & bisOf > 75);
fprintf('Anchor epochs: %d deep (index < 40), %d light (index > 75)\n', nDeep, nLight);
Hlo = prctile(ent(m & bisOf < 40), 50);     % deep
Hhi = prctile(ent(m & bisOf > 75), 50);     % light
spread = prctile(ent(m),95) - prctile(ent(m),5);
if isnan(Hlo) || isnan(Hhi) || Hhi <= Hlo || (Hhi - Hlo) < 0.2*spread
    % the two anchors sit almost on top of each other, so this feature barely
    % separates deep from light. calibrating on them would stretch the gap
    % between two nearly equal numbers across the whole 0-100 scale and turn
    % noise into swings. fall back to the spread of the data instead.
    fprintf('anchors %.4f and %.4f are too close (spread %.4f)\n', Hlo, Hhi, spread);
    Hlo = prctile(ent(m), 5); Hhi = prctile(ent(m), 95);
    disp('calibrating on percentiles instead.')
end
idxRaw = 100*(ent - Hlo)/(Hhi - Hlo);
idxRaw = min(100, max(0, idxRaw));
fprintf('Calibration: entropy %.3f -> index 0,  entropy %.3f -> index 100\n', Hlo, Hhi);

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

save(fullfile(outDir,'s05_index.mat'), 'Hlo','Hhi','smoothN','tau_bsp', ...
     'r','rmse','bias','idxSm','idxRaw');
