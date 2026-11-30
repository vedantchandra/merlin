#!/bin/bash
# Telluric A/B-band shifts for every MagE exposure: sbatch --array=0-3 slurm/07_telluric_rv.sh
#SBATCH -J tellrv
#SBATCH -p sapphire,shared,conroy
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 0-00:30
#SBATCH -o /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/catalogs/rvtell/logs/%x_%A_%a.out
#SBATCH -e /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/catalogs/rvtell/logs/%x_%A_%a.err
source ~/miniforge3/etc/profile.d/conda.sh
conda activate outerhalo
export OMP_NUM_THREADS=1
cd /n/home03/vchandra/outerhalo/08_mage/pipeline
python -u 07_telluric_rv.py --measure --task $SLURM_ARRAY_TASK_ID --ntask $SLURM_ARRAY_TASK_COUNT
