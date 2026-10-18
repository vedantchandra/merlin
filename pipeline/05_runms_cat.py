from astropy.table import Table
import sys,argparse
import os
import glob
import json
import numpy as np

import msconfig

datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
pipedir = '/n/home03/vchandra/outerhalo/08_mage/pipeline/'


def fill_template(template, subs):
    with open(pipedir + 'slurm/' + template, 'r') as f:
        script = f.read()
    for k, v in subs.items():
        script = script.replace('{%s}' % k, str(v))
    return script


def submit(script, path, submit, dependency=None):
    with open(path, 'w') as f:
        f.write(script)
    if not submit:
        print('wrote %s (not submitted)' % path)
        return None
    cmd = 'sbatch --parsable %s%s' % ('--dependency=afterany:%s ' % dependency if dependency else '', path)
    jid = os.popen(cmd).read().strip()
    print('submitted %s -> job %s' % (path, jid))
    return jid


def array_spec(idx):
    """Compact SLURM array spec from a sorted list of ints (ranges where contiguous)."""
    idx = sorted(idx)
    out, start, prev = [], idx[0], idx[0]
    for i in idx[1:] + [None]:
        if i is not None and i == prev + 1:
            prev = i
            continue
        out.append('%i' % start if start == prev else '%i-%i' % (start, prev))
        if i is not None:
            start = prev = i
    return ','.join(out)


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('--catalog',help='catalog to use as input',type=str,default=None)
    parser.add_argument('--version',help='Version of run',type=str,default='V0.0')
    parser.add_argument('--npoints',help="number of live points (default: the version's)",type=int,default=None)
    parser.add_argument('--skipfit',help='skip MS fit',type=int,default=0)
    parser.add_argument('--overwrite',help='overwrite already-fitted stars',
                                type=int,default=0)
    parser.add_argument('--submit', action='store_true')
    parser.add_argument('--no-submit', dest='submit', action='store_false')
    parser.add_argument('--arr1', help='start array idx',type=int,default=0)
    parser.add_argument('--arr2', help='end array idx',type=int,default=None)
    parser.add_argument('--sel', help = 'fit only rows with this tdb_selection', type = str, default = None)
    parser.add_argument('--exclude_sel', help='comma-separated tdb_selections to skip (e.g. wdtiny: MIST has no white dwarfs)', type=str, default=None)
    parser.add_argument('--gaiaids', help='comma-separated Gaia EDR3 IDs: fit only these stars', type=str, default=None)
    parser.add_argument('--dates', help='comma-separated nights: fit only rows observed on these dates', type=str, default=None)
    parser.add_argument('--allstrata', help='skip the photometric screen and fit every stratum', type=int, default=0)
    parser.add_argument('--nper', help='fit tasks run serially per array job (keeps the queue small)', type=int, default=3)
    parser.add_argument('--nper_post', help='postprocessing tasks per array job', type=int, default=8)
    parser.add_argument('--maxrun', help='max simultaneously running array jobs (SLURM %%N throttle)', type=int, default=100)
    parser.set_defaults(submit=True)
    args = parser.parse_args()

    catalog = args.catalog
    version = args.version
    skipfit = args.skipfit
    submit_jobs = args.submit
    overwrite = bool(int(args.overwrite))
    cfg = msconfig.get_config(version)
    npoints = args.npoints if args.npoints is not None else cfg['npoints']

    if overwrite:
        print('overwriting past fits!')

    if catalog is None:
        print('please pass a valid catalog to use!')
        raise ValueError('catalog')

    acatpath = datadir + 'catalogs/' + catalog + '_acat.fits'
    print('reading %s...' % acatpath)
    print('version %s: base %s, stratified=%s, nlive=%i' % (version, cfg['base'], cfg['stratified'], npoints))

    tab = Table.read(acatpath)
    nstar = len(tab)

    os.makedirs(datadir + 'logs/' + catalog + '/' + version + '/', exist_ok=True)
    for sub in ['plots', 'samples', 'pars']:
        os.makedirs(datadir + sub + '/' + catalog + '/' + version + '/', exist_ok=True)

    sel = np.ones(nstar, dtype=bool)
    if args.sel is not None:
        tsel = np.array([str(x).strip() for x in tab['tdb_selection']])
        sel &= tsel == args.sel
        print('selection %s: %i rows' % (args.sel, sel.sum()))

    if args.exclude_sel is not None:
        tsel = np.array([str(x).strip() for x in tab['tdb_selection']])
        sel &= ~np.isin(tsel, args.exclude_sel.split(','))
        print('excluding selections %s: %i rows left' % (args.exclude_sel, sel.sum()))

    if args.gaiaids is not None:
        sel &= np.isin(np.array(tab['GAIAEDR3_ID'], dtype=np.int64), [int(x) for x in args.gaiaids.split(',')])
        print('gaiaids: %i rows' % sel.sum())

    if args.dates is not None:
        sel &= np.isin(np.array([str(x) for x in tab['date']]), args.dates.split(','))
        print('dates %s: %i rows' % (args.dates, sel.sum()))

    # a fit is identified by (Gaia ID, observation date): the same star observed on two nights
    # needs two fits
    if overwrite:
        arr2 = args.arr2 if args.arr2 is not None else nstar - 1
        sel &= (tab['ACAT_ID'] >= args.arr1) & (tab['ACAT_ID'] <= arr2)
        print('submitting %i stars to MINESWEEPER...' % sel.sum())
    else:
        print('skipping stars from version %s that have already been fitted...' % version)
        isdone = np.array([os.path.exists(msconfig.parsfile_path(g, d, version, catalog))
                           for g, d in zip(tab['GAIAEDR3_ID'], tab['date'])])
        print('%i (GaiaID, date) pairs already have .pars' % isdone.sum())
        sel &= ~isdone
    print('there are %i stars that need to be fit' % sel.sum())
    if sel.sum() == 0:
        sys.exit(0)

    if cfg['base'] == 'V0.08':
        # legacy path: one array task per star, indexed by ACAT_ID: fit + postprocess
        tofit = [int(x) for x in tab['ACAT_ID'][sel]]
        script = fill_template('runms_template.txt', dict(
            CATALOG=catalog, VERSION=version, NPOINTS=npoints, SKIPFIT=skipfit,
            ARRAY=array_spec(tofit)))
        submit(script, pipedir + 'slurm/04_runms_%s_%s.sh' % (catalog, version), submit_jobs)
        sys.exit(0)

    # ---------------- task lists: one fit task per (star, stratum) ('all' when unstratified),
    # then one postprocessing task per star once every fit task has ended
    import ms_screen
    fitrows, postrows = [], []
    nskip = {s: 0 for s in msconfig.STRATA_ORDER}
    for r in tab[sel]:
        g, d = int(r['GAIAEDR3_ID']), str(r['date'])
        print('%s %s %s' % (r['name'], d, str(r['tdb_selection']).strip()))
        if not cfg['stratified']:
            keep, info = ['all'], {}
        elif args.allstrata:
            keep, info = list(msconfig.STRATA_ORDER), {}
        else:
            keep, info = ms_screen.screen(r, cfg, selection=str(r['tdb_selection']).strip())
        for s in msconfig.STRATA_ORDER:
            nskip[s] += cfg['stratified'] and s not in keep
        with open(msconfig.strata_plan_path(g, d, version, catalog), 'w') as f:
            json.dump({'fit': keep, 'screen': {k: list(v) for k, v in info.items() if isinstance(v, tuple)}}, f)
        for s in keep:
            done = os.path.exists(msconfig.samplefile_path(g, d, version, catalog, None if s == 'all' else s) + '.done')
            if skipfit == 0 and not (done and not overwrite):
                fitrows.append((g, d, s))
        postrows.append((g, d, 'post'))
    print('strata skipped by the screen: %s' % nskip)
    print('%i fit tasks, %i postprocessing tasks' % (len(fitrows), len(postrows)))

    def write_tasks(rows, path):
        with open(path, 'w') as f:
            f.write('# task GAIAEDR3_ID date stratum\n')
            for i, (g, d, s) in enumerate(rows):
                f.write('%i %i %s %s\n' % (i, g, d, s))
        return path

    tagbase = pipedir + 'slurm/04_runms_%s_%s' % (catalog, version)
    jid = None
    if fitrows:
        tl = write_tasks(fitrows, tagbase + '_fit.tasks')
        njob = int(np.ceil(len(fitrows) / args.nper))
        script = fill_template('runms_task_template.txt', dict(
            CATALOG=catalog, VERSION=version, NPOINTS=npoints, TASKLIST=tl, MODE='fit', NPER=args.nper,
            ARRAY='0-%i%%%i' % (njob - 1, args.maxrun), TIME='%02i:00:00' % min(72, max(4, 3 * args.nper)),
            MEM='4000', JOBNAME='MSfit'))
        print('fit array: %i jobs x %i tasks' % (njob, args.nper))
        jid = submit(script, tagbase + '_fit.sh', submit_jobs)
    tl = write_tasks(postrows, tagbase + '_post.tasks')
    njob = int(np.ceil(len(postrows) / args.nper_post))
    script = fill_template('runms_task_template.txt', dict(
        CATALOG=catalog, VERSION=version, NPOINTS=npoints, TASKLIST=tl, MODE='post', NPER=args.nper_post,
        ARRAY='0-%i%%%i' % (njob - 1, args.maxrun), TIME='%02i:00:00' % max(2, int(np.ceil(args.nper_post * 0.15)) + 1),
        MEM='6000', JOBNAME='MSpost'))
    print('post array: %i jobs x %i tasks' % (njob, args.nper_post))
    submit(script, tagbase + '_post.sh', submit_jobs, dependency=jid)
