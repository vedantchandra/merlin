#!/bin/bash
# GPU refits of SDSS-V V0.40 stars under U[4,14] (99_mss_sdss5_refit.py fit), one array task per slice.
#   sbatch --array=0-7 slurm/99_mss_sdss5_refit_fit.sh V0.40U 8          (control: ... V0.40C 1 --control 1)
#SBATCH -J mss5fit
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 4:00:00
#SBATCH --mem 5000
#SBATCH -p gpu_requeue,gpu,itc_gpu_requeue,itc_gpu
#SBATCH --gres=gpu:1
#SBATCH --constraint="a100|h100|h200"
#SBATCH --requeue
#SBATCH -o /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/sdss5_mss/logs/%x_%A_%a.out
#SBATCH --open-mode=append
source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate speedup
export XLA_PYTHON_CLIENT_PREALLOCATE=false
VER=$1; NT=$2; shift 2
echo "== $(date) job $SLURM_JOB_ID task $SLURM_ARRAY_TASK_ID restart ${SLURM_RESTART_COUNT:-0} on $(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
python -u /n/home03/vchandra/outerhalo/08_mage/pipeline/99_mss_sdss5_refit.py fit --version $VER \
    --task $SLURM_ARRAY_TASK_ID --ntasks $NT "$@"
