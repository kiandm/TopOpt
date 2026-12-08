#!/bin/bash
# L-bracket start-angle sweep with the matched-gate smooth-max ('smoothmax_g') on Hamilton: one job-array task per (P, theta_init).
#   3 values of P (4, 8, 12) x 19 start angles (0:10:180 deg) = 57 tasks:   tasks 1-19 = P 4,  20-38 = P 8,  39-57 = P 12   (set in thetaSweepArray.m)
# Submit FROM the folder that holds thetaSweepArray.m and Functions/. logs/ must exist first or the task fails without a log:
#     mkdir -p logs
#     sbatch --array=1,20,39 hamilton_thetaSweep_smoothmax_g.sh     # test: theta = 0 deg at each P
#     sbatch hamilton_thetaSweep_smoothmax_g.sh                     # all 57, at most 19 at a time
# When they have finished, with Results/ in place (one table per P):
#     matlab -nodisplay -batch "for P = [4 8 12], rebuildThetaSweep('smoothmax_g', 50, 'Results', 0:10:180, P); end"
# Partition, module and one-thread flags are copied from hamilton_scenarioPairs.sh. Memory and walltime are estimates (one 1000-iteration run at
# ndiv = 50 took about 25 s per 175 iterations on a laptop): after the test read   sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,State
# and set them to about 1.3 x the slowest task (override without editing: sbatch --mem=4G -t 0-01:00:00 ...).

#SBATCH -J thetaSweep_smg
#SBATCH -p shared
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 0-01:00:00
#SBATCH --array=1-57%19
#SBATCH -o logs/%x_%A_%a.out

module load matlab/R2023a
cd "$SLURM_SUBMIT_DIR"           # thetaSweepArray finds Functions/ and Results/ relative to the working directory
echo "task $SLURM_ARRAY_TASK_ID on $(hostname), $SLURM_CPUS_PER_TASK cpu"
matlab -nodisplay -singleCompThread -batch "thetaSweepArray"