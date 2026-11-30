#!/bin/bash
#SBATCH -J cp_V0.11_mage
#SBATCH -p sapphire,shared,conroy
#SBATCH -c 1
#SBATCH --mem=2000
#SBATCH -t 0-01:00
#SBATCH --array=0-173
#SBATCH -o /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/logs/calcpars_V0.11_mage_%A_%a.out
#SBATCH -e /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/logs/calcpars_V0.11_mage_%A_%a.err
source ~/miniforge3/etc/profile.d/conda.sh
conda activate outerhalo
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /n/home03/vchandra/outerhalo/08_mage/pipeline
python -u 05b_calcpars.py --catalog mage --version V0.11 --nper 5 --task $SLURM_ARRAY_TASK_ID
