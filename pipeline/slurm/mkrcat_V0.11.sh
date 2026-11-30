#!/bin/bash
# Build the V0.11 mage and cal rcats once the calcpars arrays end.
#SBATCH -J mkrcat_V0.11
#SBATCH -p sapphire,shared,conroy
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 0-00:30
#SBATCH -o /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/logs/mkrcat_V0.11_%j.out
#SBATCH -e /n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/logs/mkrcat_V0.11_%j.err
source ~/miniforge3/etc/profile.d/conda.sh
conda activate outerhalo
cd /n/home03/vchandra/outerhalo/08_mage/pipeline
python -u 06_mkrcat.py --catalog=mage --version=V0.11
python -u 06_mkrcat.py --catalog=cal --version=V0.11
