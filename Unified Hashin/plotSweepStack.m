function f = plotSweepStack(sweeps, labels, opt)
% plotSweepStack  Final volume against start angle for several theta sweeps, one panel per sweep, in a 1 x N row.
%
%   plotSweepStack({'Results/theta_sweep_A.csv', 'Results/theta_sweep_B.csv'}, ["separated P=8", "smoothmax P=8"])
%   plotSweepStack(sweeps, labels, Layout="column", YLim=[0.33 0.42], Save=true)
%
% sweeps  : cell array (or string array) of CSV paths and/or tables with columns theta_deg, V, exitflag
% labels  : one title per sweep (default: the file name)
% Layout  : "row" = 1 x N (default), "column" = N x 1
% YLim    : common y-limits [lo hi] for every panel (default: the range of all data). Runs above hi are drawn on the
%           top edge as triangles, so a few stuck runs do not squash the rest.
% Save    : write File.pdf and File.png (File default "theta_sweep_stack")
% Filled markers = converged, hollow = hit the iteration limit.
arguments
    sweeps
    labels (1,:) string = string.empty
    opt.Layout (1,1) string {mustBeMember(opt.Layout, ["row", "column"])} = "column"
    opt.YLim (1,2) double = [NaN NaN]
    opt.Save (1,1) logical = false
    opt.File (1,1) string = "theta_sweep_stack"
end
if istable(sweeps) || ischar(sweeps), sweeps = {sweeps}; end
if isstring(sweeps), sweeps = cellstr(sweeps); end
N = numel(sweeps);

T = cell(1, N);  names = strings(1, N);
for i = 1:N
    t = sweeps{i};
    if ischar(t) || isstring(t)
        [~, names(i)] = fileparts(char(t));
        t = readtable(t);
    else
        names(i) = "sweep " + i;
    end
    need = {'theta_deg', 'V', 'exitflag'};
    miss = need(~ismember(need, t.Properties.VariableNames));
    if ~isempty(miss), error('plotSweepStack:columns', 'Sweep %d is missing column(s): %s', i, strjoin(miss, ', ')); end
    T{i} = sortrows(t, 'theta_deg');
end
if isempty(labels), labels = names; end
if numel(labels) ~= N, error('plotSweepStack:labels', 'Got %d labels for %d sweeps.', numel(labels), N); end

% common y-limits
yl = opt.YLim;
if any(isnan(yl))
    allV = cell2mat(cellfun(@(t) t.V(:), T(:), 'UniformOutput', false));
    yl = [min(allV), max(allV)];
    pad = 0.05 * diff(yl);  if pad == 0, pad = 0.01; end
    yl = yl + [-pad, pad];
end

blue = [0.000 0.447 0.698];  verm = [0.835 0.369 0.000];
if opt.Layout == "row"
    f = figure('Color', 'w', 'Position', [100 100 max(700, 280*N + 100) 400]);
    tl = tiledlayout(f, 1, N, 'TileSpacing', 'compact', 'Padding', 'compact');
else
    f = figure('Color', 'w', 'Position', [100 100 650 max(400, 240*N + 100)]);
    tl = tiledlayout(f, N, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
end
title(tl, 'Final volume fraction against initial fibre angle');
xlabel(tl, '\theta_0 [deg]');  ylabel(tl, 'V');

anyOver = false;
for i = 1:N
    t = T{i};
    th = t.theta_deg;  V = t.V;
    conv = lower(string(t.exitflag)) == "converged";
    over = V > yl(2);  anyOver = anyOver | any(over);
    Vc = min(max(V, yl(1)), yl(2));                      % clip to the panel

    ax = nexttile(tl);  hold(ax, 'on');  grid(ax, 'on');  box(ax, 'on');
    plot(ax, th, Vc, '-', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
    ok = ~over;
    plot(ax, th(ok & conv),  Vc(ok & conv),  'o', 'Color', blue, 'MarkerFaceColor', blue, 'MarkerSize', 6, 'HandleVisibility', 'off');
    plot(ax, th(ok & ~conv), Vc(ok & ~conv), 'o', 'Color', verm, 'MarkerFaceColor', 'w',  'MarkerSize', 6, 'LineWidth', 1.2, 'HandleVisibility', 'off');
    plot(ax, th(over),       Vc(over),       '^', 'Color', 'k',  'MarkerFaceColor', 'k',  'MarkerSize', 6, 'HandleVisibility', 'off');
    if any(over)
        text(ax, 0.97, 0.03, sprintf('off scale: V up to %.3f', max(V)), 'Units', 'normalized', ...
             'HorizontalAlignment', 'right', 'FontSize', 8, 'Color', [0.3 0.3 0.3]);
    end
    xlim(ax, [0 180]);  xticks(ax, 0:60:180);  ylim(ax, yl);
    title(ax, labels(i), 'FontWeight', 'normal', 'Interpreter', 'none');
    ax.TitleHorizontalAlignment = 'left';
    if opt.Layout == "row" && i > 1, ax.YTickLabel = {}; end        % shared y-axis
    if opt.Layout == "column" && i < N, ax.XTickLabel = {}; end      % shared x-axis

    if i == 1                                                         % legend entries via dummy handles
        hc = plot(ax, NaN, NaN, 'o', 'Color', blue, 'MarkerFaceColor', blue, 'MarkerSize', 6);
        hn = plot(ax, NaN, NaN, 'o', 'Color', verm, 'MarkerFaceColor', 'w', 'MarkerSize', 6, 'LineWidth', 1.2);
        axLeg = ax;
    end
end
h = [hc hn];  s = {'converged', 'hit iteration limit'};
if anyOver
    h(end+1) = plot(axLeg, NaN, NaN, '^', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 6);  s{end+1} = 'above y-range (drawn on edge)';
end
lgd = legend(axLeg, h, s, 'Orientation', 'horizontal', 'Box', 'off');
lgd.Layout.Tile = 'south';

if opt.Save
    exportgraphics(f, opt.File + ".pdf", 'ContentType', 'vector');
    exportgraphics(f, opt.File + ".png", 'Resolution', 200);
end
end