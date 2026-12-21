function pa_savefig_png(figDir, taskNo, figNo, name)
% PA_SAVEFIG_PNG  Save the current figure as fig_<task>_<n>.png, so the file name
% matches the section of the report the figure belongs to.
if ~exist(figDir,'dir'), mkdir(figDir); end
f = fullfile(figDir, sprintf('fig_%02d_%02d.png', taskNo, figNo));
try
    exportgraphics(gcf, f, 'Resolution', 150);
catch
    saveas(gcf, f);
end
fprintf('   saved %s  (%s)\n', f, name);
end
