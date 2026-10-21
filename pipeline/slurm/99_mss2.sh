#!/bin/bash
# CPU job for the MSS re-analysis scripts: sbatch slurm/99_mss2.sh <script.py> [args...]
#SBATCH -J mss2
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 8:00:00
#SBATCH --mem 48000
#SBATCH -p conroy,shared,sapphire
#SBATCH -o /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/plots/mss2/logs/%x_%j.out
source $HOME/miniforge3/etc/profile.d/conda.sh
conda activate outerhalo
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
cd /n/home03/vchandra/outerhalo/08_mage/pipeline
python -u "$@"
