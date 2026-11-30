"""Re-run calcpars only (no fit, no plots) for every acat row, e.g. to build V0.11 from the V0.10 samples.

    python 05b_calcpars.py --catalog mage --version V0.11 --nper 5 --submit   # one array task per 5 stars
    python 05b_calcpars.py --catalog mage --version V0.11 --task 3 --nper 5   # what each task runs

Measured (2026-11-17): ~250 s and 1.3 GB per star (single core), so 5 stars per task is ~20 min.
"""
import os
import sys
import argparse
import subprocess

import numpy as np
from astropy.table import Table

DATADIR = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
HERE = os.path.dirname(os.path.abspath(__file__))

SLURM = """#!/bin/bash
#SBATCH -J cp_{VERSION}_{CATALOG}
#SBATCH -p sapphire,shared,conroy
#SBATCH -c 1
#SBATCH --mem=2000
#SBATCH -t 0-01:00
#SBATCH --array=0-{NLAST}
#SBATCH -o {DATADIR}logs/calcpars_{VERSION}_{CATALOG}_%A_%a.out
#SBATCH -e {DATADIR}logs/calcpars_{VERSION}_{CATALOG}_%A_%a.err
source ~/miniforge3/etc/profile.d/conda.sh
conda activate outerhalo
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd {HERE}
python -u 05b_calcpars.py --catalog {CATALOG} --version {VERSION} --nper {NPER} --task $SLURM_ARRAY_TASK_ID
"""


def rows(catalog):
    acat = Table.read(DATADIR + 'catalogs/%s_acat.fits' % catalog)
    return [(int(g), str(d).strip()) for g, d in zip(acat['GAIAEDR3_ID'], acat['date'])]


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--catalog', default='mage')
    ap.add_argument('--version', required=True)
    ap.add_argument('--nper', type=int, default=5)
    ap.add_argument('--task', type=int, default=None)
    ap.add_argument('--submit', action='store_true')
    a = ap.parse_args()
    R = rows(a.catalog)
    if a.submit:
        n = int(np.ceil(len(R) / a.nper))
        path = os.path.join(HERE, 'slurm', 'calcpars_%s_%s.sh' % (a.version, a.catalog))
        with open(path, 'w') as f:
            f.write(SLURM.format(VERSION=a.version, CATALOG=a.catalog, NLAST=n - 1, NPER=a.nper, DATADIR=DATADIR,
                                 HERE=HERE))
        print(subprocess.run(['sbatch', '--parsable', path], capture_output=True, text=True).stdout.strip())
        sys.exit()
    import calcpars
    import msconfig
    sver = msconfig.samples_version(a.version)
    for g, d in R[a.task * a.nper:(a.task + 1) * a.nper]:
        print('=== %d %s' % (g, d)); sys.stdout.flush()
        if sver != a.version and not os.path.exists(msconfig.parsfile_path(g, d, sver, a.catalog)):
            print('no %s .pars (never fitted, e.g. a white dwarf); skipping' % sver)
            continue
        try:
            calcpars.run(GaiaID=g, date=d, version=a.version, catalog=a.catalog)
        except Exception as err:
            print('FAILED %d %s: %s' % (g, d, err))
