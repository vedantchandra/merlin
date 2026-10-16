#!/bin/bash
#SBATCH -J MSpost
#SBATCH -n 1 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 03:00:00 # Runtime
#SBATCH --mem 6000 # Memory
#SBATCH -p conroy,shared,itc_cluster,sapphire # Partition to submit to
#SBATCH --constraint='intel'
#SBATCH -o /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/logs/cal/V0.09_single_s2/post_%A_%a.out
#SBATCH -e /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/logs/cal/V0.09_single_s2/post_%A_%a.err
#SBATCH --array=0-7%100

source /n/home03/vchandra/miniforge3/etc/profile.d/conda.sh
conda activate outerhalo
# one core per task: stop numpy/torch from spawning threads (on a shared node they oversubscribe
# the allocation; single-threaded genspec is ~20x faster than with contended threads)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

cd /n/home03/vchandra/outerhalo/08_mage/pipeline/
echo 'CPU USED: ' 
cat /proc/cpuinfo | grep 'model name' | head -n 1
echo 'QUEUE NAME:' 
echo $SLURM_JOB_PARTITION
echo 'NODE NAME:' 
echo $SLURMD_NODENAME 

# each array task runs NPER consecutive task-list entries, to keep the number of queued jobs small
NTASK=$(grep -vc '^#' /n/home03/vchandra/outerhalo/08_mage/pipeline/slurm/04_runms_cal_V0.09_single_s2_post.tasks)
for ((k=0; k<11; k++)); do
    T=$(( SLURM_ARRAY_TASK_ID * 11 + k ))
    if (( T >= NTASK )); then break; fi
    echo "=== task $T ($(date))"
    python -u 04_runms_star.py --catalog=cal --version=V0.09_single_s2 --npoints=1000 --tasklist=/n/home03/vchandra/outerhalo/08_mage/pipeline/slurm/04_runms_cal_V0.09_single_s2_post.tasks --task=$T --mode=post
done
