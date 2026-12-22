% TASK 08: Run the real loop - controller, pump limits, anti-windup, patient,
% and a sensor that sometimes cannot be trusted - for four controllers against
% three cardiac severity levels, with the classifier supervising and without.
%
% BMCS Lab 13 TASK 08 already puts a Saturation block in the loop and clips the
% control signal. What it does not say is what the integrator should do while
% the pump is stuck at its limit, or what the loop should do when the
% measurement is rubbish. Both are handled here, and both are mine.

clc; clear all; close all;
params_propofol;
load(fullfile(outDir,'s06_plant.mat'));
load(fullfile(outDir,'s07_gains.mat'));

p = struct('Ts',Ts,'tEnd',tEnd,'uMax',uMax,'uMin',uMin,'Tt',Tt, ...
           'MAP0',MAP0,'cMAP',cMAP,'MAPfloor',MAPfloor, ...
           'idxTarget',idxTarget,'settleBand',settleBand);

%% 8.1 the induction scenario: asleep from awake, nothing else happening
scen = struct( ...
    'target',   @(t) idxTarget, ...
    'noise',    @(t) 0, ...
    'artefact', @(t) false);

fprintf('%-6s %-14s %7s %8s %8s %8s %8s %8s\n', ...
        'ctrl','severity','rise','settle','over','MAE','drug mg','jitter');
res = struct([]); n = 0;
for ci = 1:numel(ctrl)
    for ti = 1:3
        S = pa_sim_loop(Ptier{ti}, H, ctrl(ci), p, scen, struct('on',false));
        Mt = pa_metrics(S, p);
        n = n + 1;
        res(n).ctrl = ctrl(ci).name; res(n).tier = tierNames{ti};
        res(n).m = Mt; res(n).S = S;
        fprintf('%-6s %-14s %7.2f %8.2f %8.2f %8.2f %8.1f %8.3f\n', ...
                ctrl(ci).name, tierNames{ti}, Mt.rise, Mt.settle, Mt.over, ...
                Mt.mae, Mt.drug, Mt.jitter);
    end
end

figure;
for ci = 1:numel(ctrl)
    k = find(strcmp({res.ctrl},ctrl(ci).name) & strcmp({res.tier},'normal'));
    plot(res(k).S.t, res(k).S.idx); hold on;
end
yline(idxTarget,'k--'); grid on;
xlabel('time (min)'); ylabel('depth index');
legend([{ctrl.name}, {'target'}], 'Location','best');
title('induction, normal heart');
pa_savefig_png(figDir, 8, 1, 'induction all controllers');

%% 8.2 the experiment that needs both halves of the project
% An arousal - the patient lightens suddenly - with a burst of artefact sitting
% on top of it, exactly when the loop most needs to believe its sensor.
% Run it twice: with the classifier supervising, and without.
scen2 = struct( ...
    'target',   @(t) idxTarget, ...
    'noise',    @(t) 8*sin(2*pi*t/3) * (t > 15 && t < 22) + 2*randn*(t>15 && t<22), ...
    'artefact', @(t) (t > 16 && t < 20));

fprintf('\nArousal with an artefact burst, normal heart\n');
fprintf('%-6s %-14s %8s %8s %8s %8s\n','ctrl','supervisor','MAE','drug mg','jitter','min idx');
sup_res = struct([]); n = 0;
for ci = 1:numel(ctrl)
    for onoff = [false true]
        rng(rngSeed);
        S = pa_sim_loop(Ptier{1}, H, ctrl(ci), p, scen2, struct('on',onoff));
        Mt = pa_metrics(S, p);
        n = n + 1;
        sup_res(n).ctrl = ctrl(ci).name; sup_res(n).on = onoff;
        sup_res(n).m = Mt; sup_res(n).S = S;
        if onoff, lbl = 'on'; else, lbl = 'off'; end
        fprintf('%-6s %-14s %8.2f %8.1f %8.3f %8.1f\n', ctrl(ci).name, ...
                lbl, Mt.mae, Mt.drug, Mt.jitter, Mt.minIdx);
    end
end

figure;
k1 = find(strcmp({sup_res.ctrl},'PID') & ~[sup_res.on]);
k2 = find(strcmp({sup_res.ctrl},'PID') &  [sup_res.on]);
k3 = find(strcmp({sup_res.ctrl},'PI')  & ~[sup_res.on]);
subplot(2,1,1);
plot(sup_res(k1).S.t, sup_res(k1).S.idx, 'r'); hold on;
plot(sup_res(k2).S.t, sup_res(k2).S.idx, 'b');
plot(sup_res(k3).S.t, sup_res(k3).S.idx, 'g');
yline(idxTarget,'k--'); grid on; ylabel('depth index');
legend('PID, gate off','PID, gate on','PI, gate off','Location','best');
title('what the artefact gate is worth');
subplot(2,1,2);
plot(sup_res(k1).S.t, sup_res(k1).S.u, 'r'); hold on;
plot(sup_res(k2).S.t, sup_res(k2).S.u, 'b');
grid on; xlabel('time (min)'); ylabel('infusion (mg/min)');
legend('gate off','gate on','Location','best');
pa_savefig_png(figDir, 8, 2, 'supervisor on and off');

fprintf('\nThe derivative term reacts to the slope of the measurement, so it is\n');
fprintf('the part that suffers most when the measurement is corrupted. That is\n');
fprintf('why the PID case is the one to show here.\n');

save(fullfile(outDir,'s08_loop.mat'), 'res','sup_res','p');
