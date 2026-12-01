function run_all(saveFigs)
%RUN_ALL  Run every notebook script in order and (optionally) save all figures as PNG.
%   run_all          runs all scripts, saves figures to matlab/figures/<script>_figN.png
%   run_all(false)   runs all scripts without saving
%   To look at one notebook's plots interactively, just open and run that script (F5).
if nargin < 1, saveFigs = true; end
here = fileparts(mfilename('fullpath'));
figDir = fullfile(here, 'figures');
if saveFigs && ~exist(figDir, 'dir'), mkdir(figDir); end
names = {'nb1_single_sensor', 'nb2_multi_sensor', 'nb3_network_story', 'nb4_extensions'};
for k = 1:numel(names)
    t0 = tic;
    try
        run_one(fullfile(here, [names{k} '.m']));
        status = 'ok';
    catch err
        status = ['FAILED: ' err.message];
    end
    figs = findall(groot, 'Type', 'figure');
    [~, ord] = sort([figs.Number]);  figs = figs(ord);    % creation order (findall's order is not)
    if saveFigs
        for j = 1:numel(figs)
            exportgraphics(figs(j), fullfile(figDir, sprintf('%s_fig%d.png', names{k}, j)), 'Resolution', 150);
        end
    end
    fprintf('\n>>> %-40s %3d figures  %6.1f s  %s\n', names{k}, numel(figs), toc(t0), status);
end
end

function run_one(file)
% Separate workspace so each script's "clear" cannot wipe run_all's loop variables.
run(file);
end
