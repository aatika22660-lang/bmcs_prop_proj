% TASK 07: Tune P, PI, PD and PID for the reduced plant, refine the gains until
% the gain and phase margins are acceptable, and look at the result on a Bode
% plot, a root locus and a closed-loop step.
%
% Same method as Lab 13 (kp, ki, kd and pid()), Lab 11 (Bode, bandwidth),
% Lab 12 (margin) and Lab 14 (root locus). The starting point uses
% Ziegler-Nichols, which is NOT in the manual - it is here only because it gives
% a repeatable number from one experiment that can go in a table, where
% controlSystemDesigner is interactive and leaves nothing behind in a script.
% If that is not acceptable, delete section 7.2 and tune in controlSystemDesigner
% instead; everything from 7.3 on is unchanged.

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

%% 7.1 The plant we are designing against
% build transfer function
Gp = tf(num, den)
[nd, dd] = pade(L, 3);
Gpd = Gp * tf(nd, dd);
H = [1];
M = feedback(Gpd, H)

%% 7.2 Ziegler-Nichols, starting point only
% Raise a pure gain until the loop sits on the edge of oscillation. Ku is that
% gain, Tu is the period it oscillates at.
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

%% 7.3 Refine until the margins are acceptable
% Rule: gain margin at least GMmin dB, phase margin at least PMmin degrees, and
% crossover no faster than wcMax. Scale all three gains down together until the
% loop meets all three conditions.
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

%% 7.4 Bode, root locus and closed-loop step
labels = {};
figure;
for i = 1:numel(ctrl)
    Gc = pid(ctrl(i).kp, ctrl(i).ki, ctrl(i).kd, 0);
    bode(Gc*Gpd); hold on;
    labels{end+1} = sprintf('%s: kp = %.2f, ki = %.3f, kd = %.2f', ...
                            ctrl(i).name, ctrl(i).kp, ctrl(i).ki, ctrl(i).kd);
end
grid on;
title('Open Loop Frequency Response With Each Controller');
legend(labels, 'Location', 'best');
pa_savefig_png(figDir, 7, 1, 'bode of each controller');

figure;
rlocus(Gpd);
grid on;
title('Root Locus of the Reduced Plant');
pa_savefig_png(figDir, 7, 2, 'root locus');

figure;
step(M, 40); hold on;
labels = {'Uncompensated (M)'};
for i = 1:numel(ctrl)
    Gc = pid(ctrl(i).kp, ctrl(i).ki, ctrl(i).kd, 0);
    Mc = feedback(Gc*Gpd, H);
    step(Mc, 40); hold on;
    labels{end+1} = sprintf('%s: kp = %.2f, ki = %.3f, kd = %.2f', ...
                            ctrl(i).name, ctrl(i).kp, ctrl(i).ki, ctrl(i).kd);
end
grid on;
xlabel('Time (minutes)');
ylabel('Depth index change');
title('Closed Loop Step Response, Linear Model, No Pump Limit');
legend(labels, 'Location', 'best');
pa_savefig_png(figDir, 7, 3, 'closed loop step');

%% 7.5 Time domain specification of each closed loop
% Lab 11's TASK 05 reads these off with stepinfo. Lab 12's TASK 01 confirms the
% stability result with feedback and pole, so both are done here.
for i = 1:numel(ctrl)
    Gc = pid(ctrl(i).kp, ctrl(i).ki, ctrl(i).kd, 0);
    Mc = feedback(Gc*Gpd, H);
    fprintf('\n--- %s ---\n', ctrl(i).name);
    si = stepinfo(Mc);
    fprintf('Rise time = %.4f min\n', si.RiseTime);
    fprintf('Settling time = %.4f min\n', si.SettlingTime);
    fprintf('Overshoot = %.2f %%\n', si.Overshoot);
    fprintf('Peak time = %.4f min\n', si.PeakTime);
    fprintf('Steady state value = %.4f\n', dcgain(Mc));
    fprintf('stable? %d\n', isstable(Mc));
end

disp('These are linear responses with no pump limit. Task 08 adds the limit')
disp('and the anti-windup, and the ranking can change there.')

save(fullfile(outDir,'s07_gains.mat'), 'ctrl','Ku','Tu','zn');
