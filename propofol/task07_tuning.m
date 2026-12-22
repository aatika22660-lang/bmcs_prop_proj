% TASK 07: TUNE P, PI, PD AND PID FOR THE REDUCED PLANT
% Method follows Lab 13 (kp, ki, kd, pid), Lab 11 (Bode), Lab 12 (margin)
% and Lab 14 (root locus). Ziegler-Nichols in 7.2 is NOT in the manual.

clc; clear all; close all;
params_propofol;
load(fullfile(outDir,'s06_plant.mat'));

if exist('isStub','var') && isStub
    disp('*********************************************************')
    disp('*  STUBBED RUN. The plant came from placeholder inputs.  *')
    disp('*  These gains are PROVISIONAL. Re-tune once tasks 01 to *')
    disp('*  05 have produced the real s01 and s05 files.          *')
    disp('*********************************************************')
end

%% 7.1 THE PLANT WE ARE DESIGNING AGAINST
% build transfer function
Gp = tf(num, den);
disp(['num = ' num2str(num)])
disp(['den = ' num2str(den)])
[nd, dd] = pade(L, 3);
Gpd = Gp * tf(nd, dd);
H = [1];
M = feedback(Gpd, H);

%% 7.2 ZIEGLER-NICHOLS, STARTING POINT ONLY
% Raise a pure gain to the edge of oscillation. Ku is that gain, Tu its period.
Ku = NaN; Tu = NaN;
for k = 0.01:0.01:50
    [Gm, Pm, Wcg, Wcp] = margin(k*Gpd);
    if Gm <= 1.0
        Ku = k; Tu = 2*pi/Wcg; break
    end
end
Ku
Tu

zn.P   = [0.50*Ku,            0,                 0];
zn.PI  = [0.45*Ku, 0.45*Ku/(Tu/1.2),             0];
zn.PD  = [0.80*Ku,            0, 0.80*Ku*(Tu/8)];
zn.PID = [0.60*Ku, 0.60*Ku/(Tu/2), 0.60*Ku*(Tu/8)];

tn = fieldnames(zn);
disp('Ziegler-Nichols starting points')
disp('type      kp       ki       kd')
for i = 1:numel(tn)
    g = zn.(tn{i});
    disp(sprintf('%-6s %8.3f %8.3f %8.3f', tn{i}, g(1), g(2), g(3)))
end

%% 7.3 REFINE UNTIL THE MARGINS ARE ACCEPTABLE
% Scale all three gains down together until GM >= GMmin, PM >= PMmin, wc <= wcMax.
ctrl = struct([]);
disp('Refined gains')
disp('type      kp       ki       kd     GM dB   PM deg      wc')
for i = 1:numel(tn)
    g = zn.(tn{i});
    for s = 1:0.02:40
        gs = g/s;
        kp = gs(1); ki = gs(2); kd = gs(3);
        Gc = pid(kp, ki, kd, 0);
        [Gm, Pm, Wcg, Wcp] = margin(Gc*Gpd);
        GmdB = 20*log10(Gm);
        if GmdB >= GMmin && Pm >= PMmin && (isnan(Wcp) || Wcp <= wcMax)
            break
        end
    end
    ctrl(i).name = tn{i};
    ctrl(i).kp = kp; ctrl(i).ki = ki; ctrl(i).kd = kd;
    ctrl(i).GM = GmdB; ctrl(i).PM = Pm; ctrl(i).wc = Wcp;
    disp(sprintf('%-6s %8.3f %8.3f %8.3f %7.2f %8.2f %7.3f', ...
         tn{i}, kp, ki, kd, GmdB, Pm, Wcp))
end

%% 7.4 BODE, ROOT LOCUS AND CLOSED LOOP STEP
labels = {};
figure;
for i = 1:numel(ctrl)
    Gc = pid(ctrl(i).kp, ctrl(i).ki, ctrl(i).kd, 0);
    bode(Gc*Gpd); hold on;
    labels{end+1} = sprintf('%s: kp = %.2f, ki = %.3f, kd = %.2f', ...
                            ctrl(i).name, ctrl(i).kp, ctrl(i).ki, ctrl(i).kd);
end
grid on;
title('open loop frequency response with each controller');
legend(labels, 'location', 'best');
pa_savefig_png(figDir, 7, 1, 'bode of each controller');

figure;
rlocus(Gpd);
grid on;
title('root locus of the reduced plant');
pa_savefig_png(figDir, 7, 2, 'root locus');

figure;
[y0, t0] = step(M, 40);
plot(t0, y0); hold on;
labels = {'uncompensated (M)'};
for i = 1:numel(ctrl)
    Gc = pid(ctrl(i).kp, ctrl(i).ki, ctrl(i).kd, 0);
    Mc = feedback(Gc*Gpd, H);
    [yc, tc] = step(Mc, 40);
    plot(tc, yc); hold on;
    labels{end+1} = sprintf('%s: kp = %.2f, ki = %.3f, kd = %.2f', ...
                            ctrl(i).name, ctrl(i).kp, ctrl(i).ki, ctrl(i).kd);
end
grid on;
xlabel('time (minutes)');
ylabel('depth index change');
title('closed loop step response, linear model, no pump limit');
legend(labels, 'location', 'best');
pa_savefig_png(figDir, 7, 3, 'closed loop step');

%% 7.5 TIME DOMAIN SPECIFICATION OF EACH CLOSED LOOP
for i = 1:numel(ctrl)
    Gc = pid(ctrl(i).kp, ctrl(i).ki, ctrl(i).kd, 0);
    Mc = feedback(Gc*Gpd, H);
    fprintf('\n--- %s ---\n', ctrl(i).name);
    si = stepinfo(Mc);
    fprintf('rise time = %.4f min\n', si.RiseTime);
    fprintf('settling time = %.4f min\n', si.SettlingTime);
    fprintf('overshoot = %.2f %%\n', si.Overshoot);
    fprintf('peak time = %.4f min\n', si.PeakTime);
    fprintf('steady state value = %.4f\n', dcgain(Mc));
    fprintf('stable? %d\n', isstable(Mc));
end

save(fullfile(outDir,'s07_gains.mat'), 'ctrl','Ku','Tu','zn');
