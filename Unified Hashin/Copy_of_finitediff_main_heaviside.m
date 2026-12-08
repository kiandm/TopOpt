% Finite-difference check of the failure-constraint and compliance sensitivities, at a design produced by the
% SAME optimiser as main_heaviside.m (there is no second copy of the optimisation loop to drift out of date).
% Run this ONCE per formulation, e.g. after changing Hashin.m. Edit opts for the formulation to be checked.
clear; clc; close all;
opts = struct('agg', 'smoothmax_g', 'p', 8, 'ndiv', 50, 'maxiter', 175, 'plot', false, 'save', false);   % set 'agg' to 'separated' or 'smoothmax' and run once for each
main_heaviside;        % runs the optimiser. The workspace (xval, H, Hs, Ht, beta, eta, F, nHS, opts, ...) is shared with this script.
%%
% Finite difference checks
% Preallocate errors for plotting
rel_err_gx  = nan(numele,nHS);   % dg/dx,     columns = [ft fc mt mc]
rel_err_gth = nan(numele,nHS);   % dg/dtheta, columns = [ft fc mt mc]
rel_err_cx  = nan(numele,1);   % dc/dx
rel_err_cth = nan(numele,1);   % dc/dtheta
abs_err_gx  = nan(numele,nHS);
abs_err_gth = nan(numele,nHS);
abs_err_cx  = nan(numele,1);
abs_err_cth = nan(numele,1);
num_gx = nan(numele,nHS);  ana_gx = num_gx;  num_gth = num_gx;  ana_gth = num_gx;
num_cx = nan(numele,1);  ana_cx = num_cx;  num_cth = num_cx;  ana_cth = num_cx;      % compliance: numeric and analytic values
% Get filtered physical variables
x_tilde_fd = (H * xval(1:numele)) ./ Hs;
[x_proj_fd,dxphy_fd] = heavisideProjection(x_tilde_fd, beta, eta);
xphy_fd = xval;
xphy_fd(1:numele) = x_proj_fd;

% Apply theta filter
% p1 = cos(xval(numele+1:end)); p2 = sin(xval(numele+1:end));
% xphy_fd(numele+1:end) = atan2((H*p2)./Hs, (H*p1)./Hs);
% xphy_fd(numele+1:end) = 0.5*atan2((H*sin(2*xval(numele+1:end)))./Hs, (H*cos(2*xval(numele+1:end)))./Hs);
xphy_fd(numele+1:end) = filterTheta(xval(numele+1:end), H, Hs);


% Baseline quantities
[U_fd, K_fd, KE0_fd, dK_fd] = FE_analysis(xphy_fd, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref); % ADDED DPHI
[c_fd, dc_dx_raw_fd, dc_theta_fd] = objective_function(U_fd, xphy_fd, penal, numele, gs, edofMat, coords, conn, matprop, dphix_ref, dphiy_ref); % ADDED DPHI 
[g_hs_fd, dgh_dx_raw_fd, dgh_dtheta_fd, FailIdx_fd, vonMises_fd] = Hashin(U_fd, dK_fd, KE0_fd, xphy_fd, penal, numele, gs, edofMat, coords, conn, matprop, strength, freedofs, dphix_ref, dphiy_ref, opts);
% Filtered sensitivities (same chain as the main loop; adjoint filters use Ht = H')
th_fd      = xval(numele+1:end);
q1_fd      = (H*cos(2*th_fd))./Hs;   q2_fd = (H*sin(2*th_fd))./Hs;   R2_fd = max(q1_fd.^2 + q2_fd.^2, 1e-6);
dth_dq1_fd = -0.5*q2_fd./R2_fd;      dth_dq2_fd = 0.5*q1_fd./R2_fd;
sc_fd      = -2*sin(2*th_fd);        cc2_fd     = 2*cos(2*th_fd);
dc_dth_fd  = sc_fd.*(Ht*((dc_theta_fd  .*dth_dq1_fd)./Hs)) + cc2_fd.*(Ht*((dc_theta_fd  .*dth_dq2_fd)./Hs));
dgh_dth_fd = sc_fd.*(Ht*((dgh_dtheta_fd.*dth_dq1_fd)./Hs)) + cc2_fd.*(Ht*((dgh_dtheta_fd.*dth_dq2_fd)./Hs));
dc_dx_fd   = Ht*((dc_dx_raw_fd .*dxphy_fd)./Hs);
dgh_dx_fd  = Ht*((dgh_dx_raw_fd.*dxphy_fd)./Hs);

%% Directional (Taylor) test: ONE random direction checks all 2*numele gradient entries at once
rng(1);
dirv = randn(2*numele,1);
dirv(1:numele) = abs(dirv(1:numele)) .* (1 - 2*(xval(1:numele) > 0.5));  % density steps point away from the nearest bound
dirv = dirv / norm(dirv);
dd_c = [dc_dx_fd; dc_dth_fd]' * dirv;                    % analytic directional derivatives
dd_g = [dgh_dx_fd; dgh_dth_fd]' * dirv;                  % one per failure constraint
args = {H, Hs, beta, eta, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref, strength, opts};
[c0, g0] = fdValues(xval, args{:});
steps = 10.^(-1:-1:-7);
res0 = nan(numel(steps), 1+numel(g0));   res1 = res0;    % zeroth- and first-order Taylor residuals: [c, g_1, g_2, ...]
for i = 1:numel(steps)
    [cp, gp] = fdValues(xval + steps(i)*dirv, args{:});
    res0(i,:) = abs([cp; gp] - [c0; g0])';
    res1(i,:) = abs([cp; gp] - [c0; g0] - steps(i)*[dd_c; dd_g])';
end
% labels = [{'c'}, arrayfun(@(k) sprintf('g_%d', k), 1:numel(g0), 'UniformOutput', false)];
labels = [{'c'}, arrayfun(@(k) sprintf('g_%d', k), 1:numel(g0), 'UniformOutput', false)];
dd = [dd_c; dd_g];
implied = min(res1 ./ (steps(:) * abs(dd(:))'), [], 1);       % smallest res1/(eps*|grad.d|): bound on the relative error of grad.d
fprintf('implied relative error of grad.d (%s): %s\n', strjoin(labels, ' '), mat2str(implied, 2));
figure('Position', [100 100 1400 320]);
for j = 1:size(res1,2)
    subplot(1, size(res1,2), j);
    loglog(steps, res0(:,j), 'o-', steps, res1(:,j), 's-', steps, res0(1,j)*steps/steps(1), 'k:', steps, res1(1,j)*(steps/steps(1)).^2, 'k--');
    xlabel('\epsilon'); title(labels{j}); grid on
    if j == size(res1,2), legend('zeroth order', 'first order', 'slope 1', 'slope 2', 'Location', 'southeast'); end
end
%% 
h_fd = 1e-5;
filename = sprintf('finitediff_%s_P%g_h%g.txt', opts.agg, opts.p, h_fd);
fileID = fopen(filename, 'w');

nCheck = 1600;   % elements checked: 1600 = every element at 50 divisions (slow); use about 400 for a quick run
check_elems = unique([1, numele, round(linspace(1, numele, nCheck))]);
modeNames = {'ft','fc','mt','mc'};  if nHS == 1, modeNames = {'H'}; end

% Element loops to calculate perturbed values
% 1. dg_hs/dx
fprintf(fileID, '\n%s\n', '--- dgtw/dx: Hashin sensitivity w.r.t. density ---');
fprintf(fileID, '%s\n' ,'Element AnalyticValue Numericvalue Abs.Err Rel.Err');
for e = check_elems % 1:numele
   xval_pos = xval; xval_neg = xval;
   xval_pos(e) = xval(e) + h_fd;
   xval_neg(e) = xval(e) - h_fd;
   xphy_pos = apply_filter_and_projection(xval_pos, numele, H, Hs, beta, eta);
   xphy_neg =  apply_filter_and_projection(xval_neg, numele, H, Hs, beta, eta);
   [U_pos, K_pos, KE0_pos, dK_pos] = FE_analysis(xphy_pos, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref);
   [U_neg, K_neg, KE0_neg, dK_neg] = FE_analysis(xphy_neg, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref);
   [g_pos, ~, ~, ~, ~] = Hashin(U_pos, dK_pos, KE0_pos, xphy_pos, penal, numele, gs, edofMat, coords, conn, matprop, strength, freedofs, dphix_ref, dphiy_ref, opts);
   [g_neg, ~, ~, ~, ~] = Hashin(U_neg, dK_neg, KE0_neg, xphy_neg, penal, numele, gs, edofMat, coords, conn, matprop, strength, freedofs, dphix_ref, dphiy_ref, opts);
   dgh_dx_fd_num = (g_pos - g_neg) / (2 * h_fd);      % 4x1, one value per mode
   dgh_dx_analytic = dgh_dx_fd(e,:)';                 % 4x1
   abs_err = abs(dgh_dx_fd_num - dgh_dx_analytic);
   rel_err = abs_err ./ (abs(dgh_dx_analytic) + 1e-14);
   abs_err_gx(e,:) = abs_err';
   num_gx(e,:) = dgh_dx_fd_num';   ana_gx(e,:) = dgh_dx_analytic';
   rel_err_gx(e,:) = rel_err';
   % modeNames = {'ft','fc','mt','mc'};
   for m_idx = 1:nHS
       fprintf(fileID, '%-8d %-4s %-14.6e %-14.6e %-14.6e %-10.2e\n', e, modeNames{m_idx}, dgh_dx_analytic(m_idx), dgh_dx_fd_num(m_idx), abs_err(m_idx), rel_err(m_idx));
   end
end
% 2. dg_hs/dtheta
fprintf(fileID, '\n%s\n', '--- dgh/dtheta: Hashin sensitivity w.r.t. fibre angle ---');
fprintf(fileID, '%s\n' ,'Element ModeName AnalyticValue Numericvalue Abs.Err Rel.Err');
for e = check_elems % 1:numele
   xval_pos = xval; xval_neg = xval;
   xval_pos(numele + e) = xval(numele + e) + h_fd;
   xval_neg(numele + e) = xval(numele + e) - h_fd;
   xphy_pos = apply_filter_and_projection(xval_pos, numele, H, Hs, beta, eta);
   xphy_neg =  apply_filter_and_projection(xval_neg, numele, H, Hs, beta, eta);
   [U_pos, K_pos, KE0_pos, dK_pos] = FE_analysis(xphy_pos, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref);
   [U_neg, K_neg, KE0_neg, dK_neg] = FE_analysis(xphy_neg, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref);
   [g_pos, ~, ~, ~, ~] = Hashin(U_pos, dK_pos, KE0_pos, xphy_pos, penal, numele, gs, edofMat, coords, conn, matprop, strength, freedofs, dphix_ref, dphiy_ref, opts);
   [g_neg, ~, ~, ~, ~] = Hashin(U_neg, dK_neg, KE0_neg, xphy_neg, penal, numele, gs, edofMat, coords, conn, matprop, strength, freedofs, dphix_ref, dphiy_ref, opts);
   dgh_dth_fd_num = (g_pos - g_neg) / (2 * h_fd);
   dgh_dth_analytic = dgh_dth_fd(e,:)';                 % 4x1
   abs_err = abs(dgh_dth_fd_num - dgh_dth_analytic);
   rel_err = abs_err ./ (abs(dgh_dth_analytic) + 1e-14);
   abs_err_gth(e,:) = abs_err';
   num_gth(e,:) = dgh_dth_fd_num';   ana_gth(e,:) = dgh_dth_analytic';
   rel_err_gth(e,:) = rel_err';
   % modeNames = {'ft','fc','mt','mc'};
   for m_idx = 1:nHS
   fprintf(fileID, '%-8d %-4s %-14.6e %-14.6e %-14.6e %-10.2e\n', e, modeNames{m_idx}, dgh_dth_analytic(m_idx), dgh_dth_fd_num(m_idx), abs_err(m_idx), rel_err(m_idx));   end
end
% 3. dc/dx
fprintf(fileID, '\n%s\n', '--- dc/dx: Compliance sensitivity w.r.t. density ---');
fprintf(fileID, '%s\n' ,'Element AnalyticValue Numericvalue Abs.Err Rel.Err');
for e = check_elems % 1:numele
   xval_pos = xval; xval_neg = xval;
   xval_pos(e) = xval(e) + h_fd;
   xval_neg(e) = xval(e) - h_fd;
   xphy_pos = apply_filter_and_projection(xval_pos, numele, H, Hs, beta, eta);
   xphy_neg =  apply_filter_and_projection(xval_neg, numele, H, Hs, beta, eta);
   [U_pos, ~, ~,~] = FE_analysis(xphy_pos, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref);
   [U_neg, ~, ~,~] = FE_analysis(xphy_neg, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref);
   [c_pos, ~, ~] = objective_function(U_pos, xphy_pos, penal, numele, gs, edofMat, coords, conn, matprop, dphix_ref, dphiy_ref);
   [c_neg, ~, ~] = objective_function(U_neg, xphy_neg, penal, numele, gs, edofMat, coords, conn, matprop, dphix_ref, dphiy_ref);
   dc_dx_fd_num = (c_pos - c_neg) / (2 * h_fd);
   dc_dx_analytic = dc_dx_fd(e);
   abs_err = abs(dc_dx_fd_num - dc_dx_analytic);
   rel_err = abs_err / (abs(dc_dx_analytic) + 1e-14);
   abs_err_cx(e)  = abs_err;
   rel_err_cx(e) = rel_err;
   num_cx(e) = dc_dx_fd_num;  ana_cx(e) = dc_dx_analytic;
   fprintf(fileID,'%-8d %-14.6e %-14.6e %-14.6e %-10.2e\n', e, dc_dx_analytic, dc_dx_fd_num, abs_err, rel_err);
end
% 4. dc/dtheta
fprintf(fileID,'\n%s\n','--- dc/dtheta: Compliance sensitivity w.r.t. fibre angle ---');
fprintf(fileID, '%s\n' ,'Element AnalyticValue Numericvalue Abs.Err Rel.Err');
for e = check_elems % 1:numele
   xval_pos = xval; xval_neg = xval;
   xval_pos(numele + e) = xval(numele + e) + h_fd;
   xval_neg(numele + e) = xval(numele + e) - h_fd;
   xphy_pos = apply_filter_and_projection(xval_pos, numele, H, Hs, beta, eta);
   xphy_neg =  apply_filter_and_projection(xval_neg, numele, H, Hs, beta, eta);
   [U_pos, ~, ~,~] = FE_analysis(xphy_pos, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref);
   [U_neg, ~, ~,~] = FE_analysis(xphy_neg, penal, numnode, numele, gs, edofMat, coords, conn, freedofs, F, matprop, dphix_ref, dphiy_ref);
   [c_pos, ~, ~] = objective_function(U_pos, xphy_pos, penal, numele, gs, edofMat, coords, conn, matprop, dphix_ref, dphiy_ref);
   [c_neg, ~, ~] = objective_function(U_neg, xphy_neg, penal, numele, gs, edofMat, coords, conn, matprop, dphix_ref, dphiy_ref);
   dc_dth_fd_num = (c_pos - c_neg) / (2 * h_fd);
   dc_dth_analytic = dc_dth_fd(e);
   abs_err = abs(dc_dth_fd_num - dc_dth_analytic);
   rel_err = abs_err / (abs(dc_dth_analytic) + 1e-14);
   abs_err_cth(e) = abs_err;
   rel_err_cth(e) = rel_err;
   num_cth(e) = dc_dth_fd_num;  ana_cth(e) = dc_dth_analytic;
   fprintf(fileID, '%-8d %-14.6e %-14.6e %-14.6e %-10.2e\n', e, dc_dth_analytic, dc_dth_fd_num, abs_err, rel_err);
end
fclose(fileID);                      % flush the output file (it was never closed)
ck = check_elems(:);
l2 = @(num, ana) sqrt(sum((num(ck,:) - ana(ck,:)).^2, 1) ./ max(sum(num(ck,:).^2, 1), eps));
fprintf('\nRelative L2 error over the %d checked elements (one value per constraint: %s):\n', numel(ck), strjoin(modeNames, ' '));
fprintf('  dg/dx      %s\n  dg/dtheta  %s\n', mat2str(l2(num_gx, ana_gx), 3), mat2str(l2(num_gth, ana_gth), 3));

%% Table of error norms (paper): one row per constraint and quantity, over the checked elements
%   relL2   = ||num - ana||_2 / ||num||_2            (not distorted by near-zero entries)
%   relLinf = max|num - ana| / max|ana|
%   maxAbs  = max|num - ana|
%   medRel  = median of |num - ana| / |ana| over the entries with |ana| > 1e-3 * max|ana|
qs = {};                                                             % name, TeX name, numeric, analytic
for m = 1:nHS, qs(end+1,:) = {sprintf('dg_%s/dx', modeNames{m}),     sprintf('$\\partial g_{%s}/\\partial x$', modeNames{m}),      num_gx(ck,m),  ana_gx(ck,m)};  end %#ok<SAGROW>
for m = 1:nHS, qs(end+1,:) = {sprintf('dg_%s/dtheta', modeNames{m}), sprintf('$\\partial g_{%s}/\\partial \\theta$', modeNames{m}), num_gth(ck,m), ana_gth(ck,m)}; end %#ok<SAGROW>
qs(end+1,:) = {'dc/dx',     '$\partial c/\partial x$',      num_cx(ck),  ana_cx(ck)};
qs(end+1,:) = {'dc/dtheta', '$\partial c/\partial \theta$', num_cth(ck), ana_cth(ck)};
nq = size(qs, 1);  relL2 = nan(nq,1);  relLinf = relL2;  maxAbs = relL2;  medRel = relL2;
for i = 1:nq
    nu = qs{i,3};  an = qs{i,4};  er = abs(nu - an);
    relL2(i)   = norm(nu - an) / max(norm(nu), eps);
    relLinf(i) = max(er) / max(max(abs(an)), eps);
    maxAbs(i)  = max(er);
    big        = abs(an) > 1e-3 * max(abs(an));
    medRel(i)  = median(er(big) ./ abs(an(big)));
end
errTable = table(string(qs(:,1)), string(qs(:,2)), relL2, relLinf, maxAbs, medRel, 'VariableNames', {'quantity','tex','relL2','relLinf','maxAbs','medRel'});
fprintf('\nError norms: %s, P = %g, %d divisions, h = %g, %d elements checked, design after %d iterations\n', opts.agg, opts.p, opts.ndiv, h_fd, numel(ck), iter);
disp(errTable(:, {'quantity','relL2','relLinf','maxAbs','medRel'}))
tlab = [{'c'}, strcat('g_', modeNames)];                             % Taylor test (directional derivative over all design variables at once)
taylorTable = table(string(tlab(1:numel(implied))'), implied(:), 'VariableNames', {'function','impliedRelErr'});
disp(taylorTable)
tag = sprintf('%s_P%g_h%g', opts.agg, opts.p, h_fd);
writetable(errTable,    ['finitediff_table_'  tag '.csv']);
writetable(taylorTable, ['finitediff_taylor_' tag '.csv']);
fid = fopen(['finitediff_table_' tag '.tex'], 'w');
fprintf(fid, '%% %s, P=%g, ndiv=%d, %d elements checked, h=%g, design after %d iterations\n', opts.agg, opts.p, opts.ndiv, numel(ck), h_fd, iter);
fprintf(fid, '\\begin{tabular}{lcccc}\\toprule\n');
fprintf(fid, 'Quantity & rel.\\ $L_2$ & rel.\\ $L_\\infty$ & max abs. & median rel. \\\\ \\midrule\n');
for i = 1:nq
    fprintf(fid, '%s & %s & %s & %s & %s \\\\\n', qs{i,2}, texsci(relL2(i)), texsci(relLinf(i)), texsci(maxAbs(i)), texsci(medRel(i)));
end
fprintf(fid, '\\bottomrule\\end{tabular}\n');
fclose(fid);
fprintf('Wrote finitediff_table_%s.csv / .tex and finitediff_taylor_%s.csv\n', tag, tag);
%%
%% Plot FD validation relative errors spatially on the mesh
% Run this after the FD-check section, once rel_err_gx, rel_err_gth,
% rel_err_cx, rel_err_cth have been populated (see fd_error_storage_snippet.m).

outlier_thresh = 0.05;   % flag any element with rel_err above this
edge_col = [0.5 0.5 0.5]; % mesh outline color, shared by base and overlay

fields = {max(rel_err_gx,[],2), max(rel_err_gth,[],2), rel_err_cx, rel_err_cth};
titles = {'dg/dx  max rel. err (any mode)', 'dg/d\theta  max rel. err (any mode)', ...
          'dc/dx  rel. err', 'dc/d\theta  rel. err'};

figure(10); clf;
for k = 1:4
    subplot(2,2,k);
    err_k = fields{k};
    valid = ~isnan(err_k);

    % --- Base layer: full mesh, every element, light gray, edges on ---
    patch('Faces', conn', 'Vertices', coords', ...
          'FaceColor', [0.92 0.92 0.92], 'EdgeColor', edge_col, ...
          'LineWidth', 0.3);
    axis equal tight off;
    hold on;

    % --- Overlay: only elements that were actually FD-checked ---
    if any(valid)
        logerr = log10(err_k(valid) + 1e-12);
        patch('Faces', conn(:,valid)', 'Vertices', coords', ...
              'FaceVertexCData', logerr, ...
              'FaceColor', 'flat', 'EdgeColor', edge_col, ...
              'LineWidth', 0.3);
    end

    colormap(gca, parula);
    cb = colorbar;
    cb.Label.String = 'log_{10}(rel. err)';
    clim([-5 1]);   % adjust range to taste based on your data spread

    % outliers = find(err_k > outlier_thresh);
    % if ~isempty(outliers)
    %     plot(x_cen(outliers), y_cen(outliers), 'ro', ...
    %          'MarkerSize', 6, 'LineWidth', 1.2);
    % end

    title(titles{k});
    set(gcf, 'Color', 'white');
end
% sgtitle(sprintf('FD validation: elements with rel. err > %.2f circled in red (gray = not checked)', outlier_thresh)); 
% sgtitle(sprintf('FD validation: elements with rel. err > %.2f circled in red', outlier_thresh)); 
sgtitle('FD validation: rel. err')
%% Plot FD validation absolute errors spatially on the mesh
% Run this after the FD-check section, once abs_err_gx, abs_err_gth,
% abs_err_cx, abs_err_cth have been populated (see storage snippet).
%
% NOTE: unlike relative error, absolute error is NOT dimensionless -- the
% four sensitivities live on very different scales (Hashin ~1e-3, compliance
% ~1e0-1e1), so color limits and the outlier threshold are computed
% per-panel from that panel's own data, rather than shared across all four.

outlier_pct = 95;         % flag elements above this percentile of abs. err (per field)
edge_col = [0.5 0.5 0.5]; % mesh outline color, shared by base and overlay

fields = {max(abs_err_gx,[],2), max(abs_err_gth,[],2), abs_err_cx, abs_err_cth};
titles = {'dg/dx  max abs. err (any mode)', 'dg/d\theta  max abs. err (any mode)', ...
          'dc/dx  abs. err', 'dc/d\theta  abs. err'};

figure(11); clf;
for k = 1:4
    subplot(2,2,k);
    err_k = fields{k};
    valid = ~isnan(err_k);

    % --- Base layer: full mesh, every element, light gray, edges on ---
    patch('Faces', conn', 'Vertices', coords', ...
          'FaceColor', [0.92 0.92 0.92], 'EdgeColor', edge_col, ...
          'LineWidth', 0.3);
    axis equal tight off;
    hold on;

    % --- Overlay: only elements that were actually FD-checked ---
    if any(valid)
        logerr = log10(err_k(valid) + 1e-12);
        patch('Faces', conn(:,valid)', 'Vertices', coords', ...
              'FaceVertexCData', logerr, ...
              'FaceColor', 'flat', 'EdgeColor', edge_col, ...
              'LineWidth', 0.3);

        % per-panel color range, since scales differ across quantities
        clim([min(logerr) max(logerr)]);
    end

    colormap(gca, parula);
    cb = colorbar;
    cb.Label.String = 'log_{10}(abs. err)';

    % per-panel outlier threshold (percentile of this field's own errors)
    % if any(valid)
    %     thresh_k = prctile(err_k(valid), outlier_pct);
    %     outliers = find(err_k > thresh_k);
    %     if ~isempty(outliers)
    %         plot(x_cen(outliers), y_cen(outliers), 'ro', ...
    %              'MarkerSize', 6, 'LineWidth', 1.2);
    %     end
    % end

    title(titles{k});
    set(gcf, 'Color', 'white');
end
% sgtitle(sprintf('FD validation: elements above %dth percentile abs. err circled in red (per panel)', outlier_pct));
sgtitle('FD validation: abs. err')
% % Measure of non-discreteness
% x = xphy(1:numele);
% M = 100 * sum(4 * x .* (1 - x))/numele;
% disp(M) % percentage of average greyness (i.e. design is M2% grey )
% % Plot orientation
% theta_rad = xphy(numele+1:end);
% theta_deg = mod(rad2deg(theta_rad), 180); % Extract physical angles and convert from radians to degrees [0, 180]
% x_dens = xphy(1:numele);
% theta_plot = theta_deg;
% theta_plot(x_dens <= 0.5) = NaN; % Hide void elements
% figure(2); clf;
% patch('Faces', conn', ...
%       'Vertices', coords', ...
%       'FaceVertexCData', theta_plot, ...
%       'FaceColor', 'flat', ...
%       'EdgeColor', 'none');% Plot elements colored by fiber angle
% axis equal tight off;
% colormap(hsv);             % 'hsv' or 'jet' work well for periodic angles
% c = colorbar;
% c.Label.String = 'Fiber Angle (degrees)';
% clim([0 180]);             % Fixed scale from 0° to 180°
% set(gcf, 'Color', 'w');
% title('Fiber Orientation Field'); % Format colormap, limits, and colorbar
% hold on;
% barLength = 1;              % Set appropriate length relative to element size
% halfL = barLength / 2;
% ind = find(x_dens > 0.5);   % Solid elements index
% x_lines = [x_cen(ind) - halfL*cos(theta_rad(ind)), ...
%            x_cen(ind) + halfL*cos(theta_rad(ind)), ...
%            nan(length(ind),1)]';
% y_lines = [y_cen(ind) - halfL*sin(theta_rad(ind)), ... % Fixed: y_cen instead of x_cen
%            y_cen(ind) + halfL*sin(theta_rad(ind)), ...
%            nan(length(ind),1)]';
% line(x_lines(:), y_lines(:), 'Color', [0 0 0 0.5], 'LineWidth', 0.8); % Overlay fiber direction vector lines
% % Hashin failure plot
% figure(3); clf;
% mask = xphy(1:numele) < 0.3;
% field_plot2 = TW;
% field_plot2(mask) = NaN;
% patch('Faces', conn', ...
%       'Vertices', coords', ...
%       'FaceVertexCData', field_plot2, ...
%       'FaceColor', 'flat', ...
%       'EdgeColor', 'none');
% set(gcf, 'Color', 'white')
% axis equal off;
% colorbar;
% clim([0 1.2]);   % 1 = failure limit
% title(sprintf('Hashin Index (iteration %d)', iter));
% drawnow;
% % plot iteration convergence history
% figure(4); clf;
% yyaxis left
% plot(iterationHistory(1:iter, 1), iterationHistory(1:iter, 2), '-o');
% xlabel('Iteration');
% ylabel('Objective Function (Compliance)');
% yyaxis right
% plot(iterationHistory(1:iter, 1), iterationHistory(1:iter, 5), '-o', 'Color', 'r');
% ylabel('Hashin Index, g_{hs}');
% ax = gca;
% ax.YAxis(2).Color = 'r';
% title('Convergence History');
% grid on;

%% Plots from the file just written (use `filename`; a hard-coded name can silently read an old file)
fd = fdParse(filename);
figure;
if nHS == 1, plotFDdashboard(fd, x_cen, y_cen);              % smoothmax: one mode per element
else,        plotFDdashboard(fd, x_cen, y_cen, 1, 'mt');     % separated: section 1 = dg/dx, pick a mode (ft, fc, mt, mc)
end
for s = 1:numel(fd)                                          % table for the paper
    fprintf('%-10s relL2 %.1e   max|err|/max|ana| %.1e\n', strtok(fd(s).name, ':'), ...
        norm(fd(s).abs_err)/norm(fd(s).num), max(fd(s).abs_err ./ fd(s).scale));
end

fprintf('Finite-difference script finished after %.1f s (including the optimiser run).\n', toc(tStart));

function s = texsci(v)
% 1.2e-05 -> $1.2\times10^{-5}$
if ~isfinite(v), s = '--'; return; end
t = sprintf('%.1e', v);  k = strfind(t, 'e');
s = sprintf('$%s\\times10^{%d}$', t(1:k-1), str2double(t(k+1:end)));
end
