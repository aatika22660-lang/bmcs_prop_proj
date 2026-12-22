% TASK 10: A viewer over the results. Controller, severity level and supervisor
% switch on one screen, so the project can be shown rather than described.
%
% Neither manual has a GUI lab. ONE RULE: this file computes nothing. It loads
% what the tasks already saved and draws it. If it ever starts simulating, it
% becomes a second version of the project, and when the two disagree you will
% not know which is right.

function task10_gui()
% params_propofol is a script, and a function holding callbacks has a static
% workspace, so a script cannot create variables in it. What the viewer needs
% is read back from what task08 saved instead.
outDir = fullfile(fileparts(mfilename('fullpath')), 'out');
f8 = fullfile(outDir,'s08_loop.mat');
f9 = fullfile(outDir,'s09_results.mat');
if ~isfile(f8)
    error('run tasks 01 to 09 first - there is nothing to look at yet.');
end
S8 = load(f8);
S9 = []; if isfile(f9), S9 = load(f9); end
uMax     = S8.p.uMax;
MAPfloor = S8.p.MAPfloor;

ctrlNames = unique({S8.res.ctrl}, 'stable');
tierList  = unique({S8.res.tier}, 'stable');

fig = figure('Name','propofol closed loop - results viewer', ...
             'NumberTitle','off','Position',[100 100 900 620]);

uicontrol(fig,'Style','text','Position',[20 575 80 20],'String','controller');
hC = uicontrol(fig,'Style','popupmenu','Position',[100 575 100 22], ...
               'String',ctrlNames,'Callback',@redraw);
uicontrol(fig,'Style','text','Position',[220 575 80 20],'String','severity');
hT = uicontrol(fig,'Style','popupmenu','Position',[300 575 130 22], ...
               'String',tierList,'Callback',@redraw);
hS = uicontrol(fig,'Style','checkbox','Position',[450 575 160 22], ...
               'String','supervisor on','Callback',@redraw);
uicontrol(fig,'Style','pushbutton','Position',[630 575 120 22], ...
          'String','show tables','Callback',@showTables);

ax1 = axes(fig,'Position',[0.08 0.56 0.86 0.34]);
ax2 = axes(fig,'Position',[0.08 0.32 0.86 0.18]);
ax3 = axes(fig,'Position',[0.08 0.08 0.86 0.18]);
redraw();

    function redraw(~,~)
        c = ctrlNames{get(hC,'Value')};
        t = tierList{get(hT,'Value')};
        on = get(hS,'Value') == 1;
        if on && isfield(S8,'sup_res')
            k = find(strcmp({S8.sup_res.ctrl},c) & [S8.sup_res.on], 1);
            if isempty(k), k = find(strcmp({S8.sup_res.ctrl},c),1); end
            S = S8.sup_res(k).S;
            ttl = sprintf('%s, supervisor on (arousal with artefact)', c);
        else
            k = find(strcmp({S8.res.ctrl},c) & strcmp({S8.res.tier},t), 1);
            if isempty(k), return; end
            S = S8.res(k).S;
            ttl = sprintf('%s, %s heart, induction', c, t);
        end
        plot(ax1, S.t, S.idx, 'b'); hold(ax1,'on');
        plot(ax1, S.t, S.target, 'k--'); hold(ax1,'off');
        grid(ax1,'on'); ylabel(ax1,'depth index'); title(ax1, ttl);
        plot(ax2, S.t, S.u, 'r'); grid(ax2,'on'); ylabel(ax2,'mg/min');
        ylim(ax2,[0 uMax*1.1]);
        plot(ax3, S.t, S.MAP, 'g'); hold(ax3,'on');
        yline(ax3, MAPfloor, 'k--'); hold(ax3,'off');
        grid(ax3,'on'); ylabel(ax3,'MAP'); xlabel(ax3,'time (min)');
    end

    function showTables(~,~)
        if isempty(S9)
            msgbox('run task09 first.'); return
        end
        s = S9.summary;
        txt = sprintf('%-6s %8s %9s %9s\n','ctrl','MAE','jitter','drug mg');
        for i = 1:numel(s)
            txt = [txt sprintf('%-6s %8.2f %9.3f %9.1f\n', ...
                   s(i).name, s(i).mae, s(i).jitter, s(i).drug)]; %#ok<AGROW>
        end
        msgbox(txt, 'averaged over every scenario and severity level');
    end
end
