% thetaSweepArray  L-bracket start-angle sweep, one (P, theta_init) run per Slurm array task. Same options as thetaSweep.m and the earlier
% ndiv = 50 sweeps (rmin_phys 4, c_max 250, heaviside projection, default maxiter 1000), so the new runs sit beside the old ones.
%   tasks 1..nA = P(1) at th_deg(1..nA),  nA+1..2nA = P(2), ...   (edit agg / Ps / th_deg here and keep --array in step in the .sh)
%   Run without Slurm (SLURM_ARRAY_TASK_ID unset) and it loops over every run in order.
% Every run saves Results/opt_results_*.mat (save = true); afterwards rebuild one table per P:
%   rebuildThetaSweep('smoothmax_g', 50, 'Results', 0:10:180, 4)      % last argument = P
addpath('Functions');  if ~exist('Results','dir'), mkdir('Results'); end
agg    = 'smoothmax_g';
Ps     = [4 8 12];
th_deg = 0:10:180;                                  % 19 angles, as in the earlier sweeps
nA = numel(th_deg);  nJobs = numel(Ps) * nA;
task = str2double(getenv('SLURM_ARRAY_TASK_ID'));   % NaN when not running as a Slurm array
if isnan(task), jobs = 1:nJobs; else, jobs = task; end
if any(jobs < 1 | jobs > nJobs | jobs ~= round(jobs)), error('thetaSweepArray:task', 'task %g, but there are %d runs: use --array=1-%d', task, nJobs, nJobs); end
for j = jobs
    ip = ceil(j / nA);  ia = mod(j - 1, nA) + 1;
    o = struct('p', Ps(ip), 'agg', agg, 'projection', 'heaviside', 'rmin_phys', 4, 'ndiv', 50, 'plot', false, 'save', true);
    o.theta_init = deg2rad(th_deg(ia));
    r = runCase(o);
    fprintf('%s P = %g, theta_init %g deg: %s  V = %.4f  (%d iterations)\n', agg, Ps(ip), th_deg(ia), r.exitflag, r.V, r.iter);
end