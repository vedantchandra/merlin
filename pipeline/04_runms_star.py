from astropy.table import Table
import sys,argparse
import os

import msconfig

datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
outdir = datadir


def _row_by_acat_id(catalog, acat_id):
    mattab = Table.read(datadir + 'catalogs/' + catalog + '_acat.fits', format='fits')
    sel = mattab[mattab['ACAT_ID'] == acat_id]
    if len(sel) != 1:
        raise ValueError('ACAT_ID %s matches %i rows in %s_acat' % (acat_id, len(sel), catalog))
    return sel[0]


def _makedirs(catalog, version):
    for sub in ['plots', 'samples', 'pars']:
        os.makedirs(datadir + sub + '/' + catalog + '/' + version + '/', exist_ok=True)


def fit(catalog, version, gaiaID, date, stratum=None, npoints=None):
    import runMS
    samplefile = msconfig.samplefile_path(gaiaID, date, version, catalog, stratum)
    print('sample file is %s' % samplefile)
    # remove stale outputs so a partial old file (or its .gz, which readers fall back to) can't
    # be mistaken for this run
    for f in [samplefile, samplefile + '.gz', samplefile + '.done']:
        if os.path.exists(f):
            print('removing stale %s' % f)
            os.remove(f)
    print('running MS...')
    sys.stdout.flush()
    runMS.run(GaiaID=gaiaID, date=date, version=version, catalog=catalog, npoints=npoints, stratum=stratum)
    sys.stdout.flush()


def post(catalog, version, gaiaID, date):
    print('running calcpars...')
    import calcpars
    calcpars.run(GaiaID=gaiaID, date=date, version=version, catalog=catalog)
    sys.stdout.flush()
    pars = msconfig.parsfile_path(gaiaID, date, version, catalog)
    try:
        ok = int(Table.read(pars, format='ascii')['MS_STATUS'][0]) in (0, 1)
    except Exception:
        ok = False
    if not ok:
        print('fit status not ok; skipping plots')
        return
    print('running compmod...')
    import compmod
    compmod.run(GaiaID=gaiaID, date=date, version=version, catalog=catalog)
    sys.stdout.flush()
    print('running corner...')
    import corner
    corner.run(GaiaID=gaiaID, date=date, version=version, catalog=catalog)
    sys.stdout.flush()


def run(catalog=None, ind=None, version='V0.0', npoints=None, skipfit=0, task=None, tasklist=None, mode='all'):
    """Three entry points:
      --ind=<ACAT_ID>                      fit + postprocess one star (unstratified versions)
      --tasklist=<file> --task=<i>         one line of a task list: 'fit' lines are (GaiaID, date,
                                           stratum), 'post' lines are (GaiaID, date)
    """
    _makedirs(catalog, version)
    if tasklist is not None:
        t = Table.read(tasklist, format='ascii.commented_header')
        r = t[t['task'] == task][0]
        gaiaID, date, stratum = int(r['GAIAEDR3_ID']), str(r['date']), str(r['stratum'])
        print('task %i: %s %s stratum=%s mode=%s' % (task, gaiaID, date, stratum, mode))
        if mode == 'fit':
            fit(catalog, version, gaiaID, date, stratum=None if stratum == 'all' else stratum, npoints=npoints)
        elif mode == 'post':
            post(catalog, version, gaiaID, date)
        else:
            raise ValueError('mode must be fit or post with a tasklist')
        print('finished 04_runms_star!')
        return

    row = _row_by_acat_id(catalog, ind)
    gaiaID, date = int(row['GAIAEDR3_ID']), str(row['date'])
    cfg = msconfig.get_config(version)
    if skipfit == 0:
        if cfg['stratified']:
            raise ValueError('%s is stratified: submit through 05_runms_cat.py (task lists)' % version)
        fit(catalog, version, gaiaID, date, npoints=npoints)
    elif skipfit != 1:
        print('invalid skipfit value! must be 0 or 1')
        raise ValueError(skipfit)
    else:
        print('skipping MS fit...')
    post(catalog, version, gaiaID, date)
    print('finished 04_runms_star!')


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('--catalog',help='catalog to use as input',type=str,default=None)
    parser.add_argument('--ind',help='ACAT_ID of the star',type=int,default=None)
    parser.add_argument('--version',help='Version of run',type=str,default='V0.0')
    parser.add_argument('--npoints', help = "number of points (default: the version's)", type = int, default = None)
    parser.add_argument('--skipfit', help = 'skip MS fit', type = int, default = 0)
    parser.add_argument('--tasklist', help='task list written by 05_runms_cat.py', type=str, default=None)
    parser.add_argument('--task', help='task index in the task list', type=int, default=None)
    parser.add_argument('--mode', help='fit or post (with --tasklist)', type=str, default='all')
    args = parser.parse_args()

    run(catalog=args.catalog, ind=args.ind, version=args.version, npoints=args.npoints,
        skipfit=args.skipfit, task=args.task, tasklist=args.tasklist, mode=args.mode)
