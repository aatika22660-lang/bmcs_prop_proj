% TASK 09: Run every controller against every severity level across four
% scenarios, build the two tables the project is marked on, and set out the
% argument for which controller to use.
%
% Same shape as BMCS Lab 13: sweep something, put every result on one figure
% with a legend, then say what the effect was. The difference is that this
% sweeps controllers against conditions rather than one gain against itself,
% because the outcome asks for an argument across different applications.

clc; clear all; close all;
params_propofol;
load(fullfile(outDir,'s06_plant.mat'));
load(fullfile(outDir,'s07_gains.mat'));
load(fullfile(outDir,'s08_loop.mat'));

p = struct('Ts',Ts,'tEnd',tEnd,'uMax',uMax,'uMin',uMin,'Tt',Tt, ...
           'MAP0',MAP0,'cMAP',cMAP,'MAPfloor',MAPfloor, ...
           'idxTarget',idxTarget,'settleBand',settleBand);

%% 9.1 four scenarios
scen = struct('name',{},'s',{});
scen(1).name = 'induction';
scen(1).s = struct('target',@(t) idxTarget, 'noise',@(t) 0, 'artefact',@(t) false);
scen(2).name = 'target change';
scen(2).s = struct('target',@(t) idxTarget + 10*(t>20), 'noise',@(t) 0, 'artefact',@(t) false);
scen(3).name = 'arousal';
scen(3).s = struct('target',@(t) idxTarget, ...
                   'noise',@(t) 12*(t>18 && t<24), 'artefact',@(t) false);
scen(4).name = 'noisy sensor';
scen(4).s = struct('target',@(t) idxTarget, ...
                   'noise',@(t) 3*randn, 'artefact',@(t) rand < 0.03);

%% 9.2 every combination, supervisor on
R = struct([]); n = 0;
for si = 1:numel(scen)
    for ci = 1:numel(ctrl)
        for ti = 1:3
            rng(rngSeed);
            S  = pa_sim_loop(Ptier{ti}, H, ctrl(ci), p, scen(si).s, struct('on',true));
            Mt = pa_metrics(S, p);
            n = n+1;
            R(n).scen = scen(si).name; R(n).ctrl = ctrl(ci).name;
            R(n).tier = tierNames{ti}; R(n).m = Mt;
        end
    end
end

%% 9.3 table one: who wins each scenario, at each severity level
fprintf('\n=== best controller by lowest tracking error ===\n');
fprintf('%-16s %-16s %-8s %8s\n','scenario','severity','best','MAE');
for si = 1:numel(scen)
    for ti = 1:3
        k = find(strcmp({R.scen},scen(si).name) & strcmp({R.tier},tierNames{ti}));
        maes = arrayfun(@(x) x.m.mae, R(k));
        [v,i] = min(maes);
        fprintf('%-16s %-16s %-8s %8.2f\n', scen(si).name, tierNames{ti}, R(k(i)).ctrl, v);
    end
end

%% 9.4 table two: one row per controller, averaged over everything
% This is the table the control outcome is argued from. The argument is not in
% any single column - it is in the tension between them.
fprintf('\n=== averaged over every scenario and severity level ===\n');
fprintf('%-6s %8s %8s %8s %9s %9s %9s %9s\n', ...
        'ctrl','MAE','SSE','over','drug mg','jitter','min idx','min MAP');
summary = struct([]);
for ci = 1:numel(ctrl)
    k = find(strcmp({R.ctrl},ctrl(ci).name));
    g = @(f) mean(arrayfun(@(x) x.m.(f), R(k)));
    summary(ci).name   = ctrl(ci).name;
    summary(ci).mae    = g('mae');    summary(ci).sse    = g('sse');
    summary(ci).over   = g('over');   summary(ci).drug   = g('drug');
    summary(ci).jitter = g('jitter'); summary(ci).minIdx = g('minIdx');
    summary(ci).minMAP = g('minMAP');
    fprintf('%-6s %8.2f %8.2f %8.2f %9.1f %9.3f %9.1f %9.1f\n', ...
            summary(ci).name, summary(ci).mae, summary(ci).sse, summary(ci).over, ...
            summary(ci).drug, summary(ci).jitter, summary(ci).minIdx, summary(ci).minMAP);
end

%% 9.5 the questions the report has to answer
[~,iBestMAE] = min([summary.mae]);
[~,iCalmest] = min([summary.jitter]);
fprintf('\nLowest tracking error: %s.  Calmest pump: %s.\n', ...
        summary(iBestMAE).name, summary(iCalmest).name);
if ~strcmp(summary(iBestMAE).name, summary(iCalmest).name)
    fprintf('Those are different controllers, and that tension IS the argument.\n');
    fprintf('Say which one you would put on a patient with a failing heart, and why.\n');
else
    fprintf('The same controller wins both, so say why the others were rejected.\n');
end
fprintf('\nAlso answer, in the report:\n');
fprintf('  - why integral action is necessary (look at what P and PD do)\n');
fprintf('  - whether the answer changes with cardiac severity, and why it would\n');
fprintf('  - what the derivative term costs when the measurement is corrupted (task 08)\n');

% every controller as one point: how well it tracked against how hard it
% worked the pump. the best controller sits nearest the bottom left corner.
figure;
for ci = 1:numel(summary)
    plot(summary(ci).jitter, summary(ci).mae, 'o', 'MarkerSize', 8, ...
         'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b'); hold on;
    text(summary(ci).jitter, summary(ci).mae, ['  ' summary(ci).name]);
end
grid on;
xl = xlim; yl = ylim;
xlim([xl(1) - 0.10*(xl(2)-xl(1)), xl(2) + 0.20*(xl(2)-xl(1))]);
ylim([yl(1) - 0.15*(yl(2)-yl(1)), yl(2) + 0.10*(yl(2)-yl(1))]);
xlabel('pump activity, mean change in infusion per sample (mg/min)');
ylabel('mean tracking error (index units)');
title('tracking error against pump activity - best is bottom left');
pa_savefig_png(figDir, 9, 1, 'error against pump activity');

save(fullfile(outDir,'s09_results.mat'), 'R','summary','scen');
