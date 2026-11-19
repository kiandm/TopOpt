function fig = plotSweepDesigns(T, folder, showFibres)
% PLOTSWEEPDESIGNS  Final density of every run in a theta sweep, one panel per initial angle, read from the results files.
%   plotSweepDesigns(T)                     T from thetaSweep.m or rebuildThetaSweep.m (needs columns theta_deg, V, exitflag, file)
%   plotSweepDesigns(T, 'Results', false)   without the fibre lines
% Saves Results/theta_sweep_designs_<time>.png.  Works from the saved files, so it can be re-run without re-optimising.
if nargin < 2 || isempty(folder), folder = 'Results'; end
if nargin < 3, showFibres = true; end
ok = find(~cellfun(@isempty, T.file));
if isempty(ok), error('plotSweepDesigns:none', 'No results files in the table (were the runs saved with save = true?).'); end
n  = numel(ok);  nc = ceil(sqrt(1.5*n));  nr = ceil(n/nc);
fig = figure('Color', 'w', 'Name', 'theta sweep: final densities', 'Position', [50 50 280*nc 260*nr]);
for j = 1:n
    k = ok(j);
    S = load(fullfile(folder, T.file{k}), 'xphy', 'coords', 'conn', 'numele');
    x = S.xphy(1:S.numele);  th = S.xphy(S.numele+1:end);
    subplot(nr, nc, j);
    patch('Faces', S.conn', 'Vertices', S.coords', 'FaceVertexCData', x, 'FaceColor', 'flat', 'EdgeColor', 'none');
    axis equal tight off;  colormap(gca, flipud(gray));  caxis([0 1]);
    if showFibres
        hold on
        xc = mean(reshape(S.coords(1, S.conn), size(S.conn)), 1)';
        yc = mean(reshape(S.coords(2, S.conn), size(S.conn)), 1)';
        h  = sqrt(polyarea(S.coords(1, S.conn(:,1)), S.coords(2, S.conn(:,1))));   % element size
        ind = find(x > 0.5);  hl = 0.4*h;
        xl = [xc(ind) - hl*cos(th(ind)), xc(ind) + hl*cos(th(ind)), nan(numel(ind),1)]';
        yl = [yc(ind) - hl*sin(th(ind)), yc(ind) + hl*sin(th(ind)), nan(numel(ind),1)]';
        line(xl(:), yl(:), 'Color', [0.85 0.1 0.1], 'LineWidth', 0.5);
    end
    title(sprintf('\\theta_0 = %g°   V = %.3f\n%s', T.theta_deg(k), T.V(k), T.exitflag{k}), 'FontSize', 9);
end
out = fullfile(folder, ['theta_sweep_designs_' datestr(now, 'yyyymmdd_HHMMSS') '.png']);
print(fig, out, '-dpng', '-r150');
fprintf('Saved %s\n', out);
end