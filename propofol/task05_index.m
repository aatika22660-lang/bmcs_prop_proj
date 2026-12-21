% TASK 05: Turn spectral entropy into an index on the same 0 to 100 scale as the
% target, smooth it, measure the delay the smoothing costs, and check the result
% against the monitor's own value.
%
% The feature comes from BSP Lab 12. The calibration, the smoothing and the
% delay measurement are mine: this is the handover from the signal processing
% half to the control half, and the delay measured here is the single number
% that limits the control design in task 07.

clc; clear all; close all;
params_propofol;
load(fullfile(outDir,'s03_features.mat'));

ent  = X(:, strcmp(featNames,'spectral entropy'));
m    = good & ~isnan(bisOf);

%% 5.1 Calibrate entropy onto the clinical scale
% Entropy comes out in arbitrary units. The controller subtracts the measurement
% from a target of 50, so both have to be on the same scale or the gains have no
% physical meaning. Two anchors do it: deep at one end, awake at the other.
Hlo = prctile(ent(m & bisOf < 40),  50);    % deep
Hhi = prctile(ent(m & bisOf > 85),  50);    % awake
if isnan(Hlo) || isnan(Hhi) || Hhi <= Hlo
    Hlo = prctile(ent(m), 5); Hhi = prctile(ent(m), 95);
    fprintf('Not enough epochs at the extremes - calibrating on percentiles instead.\n');
end
idxRaw = 100*(ent - Hlo)/(Hhi - Hlo);
idxRaw = min(100, max(0, idxRaw));
fprintf('Calibration: entropy %.3f -> index 0,  entropy %.3f -> index 100\n', Hlo, Hhi);

%% 5.2 Smooth it, one case at a time so the averages never run across patients
idxSm = idxRaw;
for c = unique(caseOf)'
    k = caseOf == c;
    idxSm(k) = movmean(idxRaw(k), smoothN);
end

%% 5.3 How much delay did that cost
% A moving average of n samples delays the signal by about (n-1)/2 samples.
% Measured here by finding the lag that best lines the smoothed index up with
% the raw one, because that is the number the control design has to live with.
lags = 0:round(smoothN*1.5);
best = -inf; tauSamples = 0;
c1 = caseOf == caseOf(1);
a = idxRaw(c1); b = idxSm(c1);
for L = lags
    if L >= numel(a)-10, break; end
    r = corr(a(1:end-L), b(1+L:end));
    if r > best, best = r; tauSamples = L; end
end
tau_bsp = tauSamples * epochSec / 60;     % minutes
fprintf('Smoothing over %d epochs delays the index by %d epochs = %.3f min\n', ...
        smoothN, tauSamples, tau_bsp);
fprintf('That number goes straight into the dead time the controller is tuned against.\n');

%% 5.4 Does our index agree with the monitor
r    = corr(idxSm(m), bisOf(m));
rmse = sqrt(mean((idxSm(m) - bisOf(m)).^2));
bias = mean(idxSm(m) - bisOf(m));
fprintf('\nAgainst the monitor: r = %.3f, RMSE = %.1f index units, bias = %+.1f\n', r, rmse, bias);
fprintf('We are not trying to beat the monitor. We are reproducing it with a\n');
fprintf('method that can be opened up and explained, which is the point.\n');

figure;
subplot(1,2,1);
plot(bisOf(m), idxSm(m), '.'); hold on; plot([0 100],[0 100],'k--'); grid on;
axis square; xlim([0 100]); ylim([0 100]);
xlabel('Monitor index'); ylabel('Our index');
title(sprintf('r = %.3f, RMSE = %.1f', r, rmse));
subplot(1,2,2);
k = caseOf == caseOf(1);
tm = (tOf(k) - min(tOf(k)))/60;
plot(tm, bisOf(k), 'k'); hold on;
plot(tm, idxRaw(k), 'c');
plot(tm, idxSm(k),  'r', 'LineWidth', 1.2);
grid on; xlabel('Time (min)'); ylabel('Index');
legend('Monitor','Ours, raw','Ours, smoothed','Location','best');
title('One case through the whole operation');
pa_savefig_png(figDir, 5, 1, 'index against monitor');

save(fullfile(outDir,'s05_index.mat'), 'Hlo','Hhi','smoothN','tau_bsp', ...
     'r','rmse','bias','idxSm','idxRaw');
