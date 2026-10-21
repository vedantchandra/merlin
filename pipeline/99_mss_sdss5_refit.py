"""
Refit SDSS-V (krieg V0.40) stars under the MagE V0.10 fit prior, a uniform age prior U[4,14] Gyr, for the MSS search.

krieg V0.40 fits every star under the GALAGE prior, whose age term beyond ~30 kpc is the halo component alone,
TruncN(12, 2) on [8, 14] Gyr: the posteriors have no support below 8 Gyr and cannot be reweighted to U[4,14].
So the candidates are refitted with the production GPU fitter (krieg pipeline/04j_fit.py, EEP-stratified SMC, the
same per-star seeds) on the production V0.40 problems with only the age prior changed: every GALAGE component
U[4, 14] and the Age window [4, 14]. The Galactic distance prior n(d) is kept (MagE uses a uniform distance prior;
`summarize` also gives the n(d)-divided distance as a check).

    prep        (outerhalo env)  select stars from the V0.40 rcat, write a runcat and modified problems
    fit         (speedup env)    run 04j_fit.py with fastms's GALAGE age parameters patched to match
    summarize   (outerhalo env)  posterior summaries -> <OUT>/catalogs/sdss5_V0.40U_summary.fits

    python 99_mss_sdss5_refit.py prep [--version V0.40U] [--control 0]
    sbatch slurm/99_mss_sdss5_refit_fit.sh V0.40U NTASKS          (array; calls `fit --task K --ntasks N`)
    python 99_mss_sdss5_refit.py summarize [--version V0.40U]

--control 1 (version V0.40C) writes the production problems unchanged for the MagE-overlap stars: the fit must
reproduce V0.40, which checks this driver.
"""
import argparse
import copy
import os
import pickle
import sys

import numpy as np

KRIEG = '/n/home03/vchandra/outerhalo/09_sdss5/pipeline/'
SDSS5 = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/sdss5/'
MAGE = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
OUT = MAGE + 'sdss5_mss/'                          # SDSS5_OUTROOT for the refits (krieg's tree is left untouched)
RCAT = SDSS5 + 'catalogs/mwmhalo_clean_rcat_V0.40.0_MSG.fits'
CAT, PRODVER = 'mwmhalo_clean', 'V0.40'
AGE_U = (4.0, 14.0)
UNIFORM_AGEPARS = {k: {'min': AGE_U[0], 'max': AGE_U[1]} for k in ['thin', 'thick', 'halo']}
# refit selection: everything that could reach the MSS cuts once the distance moves out under U (MagE: +9% for old
# giants), plus the field around it for the figures
D_MIN_REFIT, LMS_MAX_REFIT = 35.0, -5.0


def stem(row, version):
    return 'mwm_gaiaID_{G}_fieldID_{F}_mjd_{M}_catID_{C}_{V}'.format(
        G=row['GAIAEDR3_ID'], F=row['FIELD'], M=row['MJD'], C=row['CATALOGID'], V=version)


def select():
    from astropy.table import Table
    import importlib.util
    spec = importlib.util.spec_from_file_location('mssc', os.path.join(os.path.dirname(__file__),
                                                                       '99_mss_candidates.py'))
    mssc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mssc)
    t = Table.read(RCAT)
    lms, _ = mssc.lms(np.asarray(t['GAIAEDR3_RA'], float), np.asarray(t['GAIAEDR3_DEC'], float))
    far = (np.asarray(t['Dist'], float) > D_MIN_REFIT) & (lms < LMS_MAX_REFIT) & \
        np.isfinite(np.asarray(t['Vrad'], float))
    m = Table.read(MAGE + 'catalogs/mage_rcat_V0.10_MSG.fits')
    mage = np.isin(t['GAIAEDR3_ID'], m['GAIAEDR3_ID'][m['MS_STATUS'] == 0])
    print('%d stars beyond %.0f kpc with L_MS < %.0f and an RV, %d in MagE V0.10 (%d both)' % (
        far.sum(), D_MIN_REFIT, LMS_MAX_REFIT, mage.sum(), (far & mage).sum()))
    return t, far, mage


def prep(args):
    from astropy.table import Table
    t, far, mage = select()
    pick = mage if args.control else (far | mage)
    rc = Table.read(SDSS5 + 'catalogs/runcat/%s_runcat_v6_2_1_%s.fits' % (CAT, PRODVER))
    rc = rc[np.isin(rc['GAIAEDR3_ID'], t['GAIAEDR3_ID'][pick])]
    pdir = OUT + 'problems/%s/%s/' % (CAT, args.version)
    os.makedirs(pdir, exist_ok=True)
    os.makedirs(OUT + 'catalogs/runcat/', exist_ok=True)
    keep, nmiss = [], 0
    for i, row in enumerate(rc):
        src = SDSS5 + 'problems/%s/%s/%s.pkl' % (CAT, PRODVER, stem(row, PRODVER))
        if not os.path.exists(src):
            nmiss += 1
            continue
        p = pickle.load(open(src, 'rb'))
        if not args.control:
            p['agepars'] = copy.deepcopy(UNIFORM_AGEPARS)
            p['addprior']['Age'] = {'uniform': list(AGE_U)}
            p['priordict_in']['Age'] = {'uniform': list(AGE_U)}
            p['priordict_in']['GALAGE']['pars'] = copy.deepcopy(UNIFORM_AGEPARS)
        p['version'] = args.version
        p['stem'] = stem(row, args.version)
        with open(pdir + p['stem'] + '.pkl.tmp', 'wb') as f:
            pickle.dump(p, f)
        os.replace(pdir + p['stem'] + '.pkl.tmp', pdir + p['stem'] + '.pkl')
        keep.append(i)
    rc = rc[keep]
    rc.write(OUT + 'catalogs/runcat/%s_runcat_v6_2_1_%s.fits' % (CAT, args.version), overwrite=True)
    print('%s: %d problems written (%d without a production problem)' % (args.version, len(rc), nmiss))


def fit(args):
    """Run krieg's 04j_fit.py unchanged, with fastms's module-level GALAGE age parameters patched in place (the
    likelihood closures read them at trace time, and batch.star_data asserts the problem matches them)."""
    os.environ['SDSS5_OUTROOT'] = OUT
    sys.path.insert(0, KRIEG)
    import jaxconfig as JC
    assert JC.OUTROOT == OUT, JC.OUTROOT
    sys.path.insert(0, JC.SPEEDUP)
    from fastms import batch as FB
    if not args.control:
        FB.AGEPARS.clear()
        FB.AGEPARS.update(copy.deepcopy(UNIFORM_AGEPARS))
    print('fastms AGEPARS:', FB.AGEPARS, flush=True)
    import runpy
    sys.argv = ['04j_fit.py', '--catalog', CAT, '--version', args.version, '--task', str(args.task),
                '--ntasks', str(args.ntasks), '--overwrite', str(args.overwrite)]
    os.chdir(KRIEG)
    runpy.run_path(KRIEG + '04j_fit.py', run_name='__main__')


# ---------------------------------------------------------------- posterior summaries
SUMPARS = {'Dist': 'Dist', 'log(Age)': 'Age', 'EEP': 'EEP', 'Teff': 'Teff', 'log(g)': 'logg', '[Fe/H]': 'FeH',
           '[a/Fe]': 'aFe', 'initial_Mass': 'initMass'}
STRATA = (100., 454., 605., 808.)


def wquant(x, w, q):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return np.interp(np.asarray(q) * c[-1], c, x[o])


def halo_age_lnprior(age):
    """The V0.40 GALAGE age term beyond ~30 kpc (halo component only): TruncN(12, 2) on [8, 14] Gyr."""
    return np.where((age >= 8.0) & (age <= 14.0), -0.5 * ((age - 12.0) / 2.0) ** 2, -np.inf)


def summarize_star(fs, prob):
    from astropy.table import Table
    s = Table.read(fs, format='ascii.basic')
    lw = np.asarray(s['log(wt)'], float)
    w = np.exp(lw - lw.max())
    out = {}
    cols = {k: np.asarray(s[k], float) for k in SUMPARS}
    cols['Dist'] = cols['Dist'] / 1000.0
    cols['log(Age)'] = 10.0 ** (cols['log(Age)'] - 9.0)
    for wt, suf in [(w, '_U'), (None, '_rwh'), (None, '_nod')]:
        if suf == '_rwh':                # reweight U[4,14] -> the V0.40 halo age prior (check: reproduces V0.40)
            lr = halo_age_lnprior(cols['log(Age)'])
            if not np.isfinite(lr).any():
                out['ess_rwh'] = 0.0
                continue
            wt = w * np.exp(lr - np.nanmax(lr[np.isfinite(lr)]))
        if suf == '_nod':                # divide out the Galactic distance prior n(d) (MagE: uniform distance)
            # (galfix: the transform density is distw * d on the log grid distarr, as in fastms.batch.star_data)
            x, dw = np.asarray(prob['distarr'], float), np.asarray(prob['distw'], float)
            nd = np.interp(cols['Dist'], x, dw * x)
            wt = np.where(nd > 0, w / np.where(nd > 0, nd, 1), 0.0)
        wt = wt / wt.sum()
        ess = 1.0 / np.sum(wt ** 2)
        out['ess' + suf] = ess
        keys = SUMPARS.items() if suf == '_U' else [('Dist', 'Dist'), ('log(Age)', 'Age')]
        for k, name in keys:
            q = wquant(cols[k], wt, [0.05, 0.16, 0.5, 0.84, 0.95])
            out[name + suf] = q[2]
            out[name + suf + '_lerr'], out[name + suf + '_uerr'] = q[2] - q[1], q[3] - q[2]
            if k == 'Dist':
                out[name + suf + '_q05'], out[name + suf + '_q95'] = q[0], q[4]
    eep = cols['EEP']
    for k, nm in enumerate(['MS', 'RGB', 'CHeB_AGB']):
        out['pw_%s_U' % nm] = float(np.sum(w[(eep >= STRATA[k]) & (eep < STRATA[k + 1])]) / w.sum())
    return out


def summarize(args):
    import json
    from astropy.table import Table
    rc = Table.read(OUT + 'catalogs/runcat/%s_runcat_v6_2_1_%s.fits' % (CAT, args.version))
    rows = []
    for row in rc:
        st = stem(row, args.version)
        fs = OUT + 'samples/%s/%s/%s_samp.dat' % (CAT, args.version, st)
        if not os.path.exists(fs):
            continue
        prob = pickle.load(open(OUT + 'problems/%s/%s/%s.pkl' % (CAT, args.version, st), 'rb'))
        info = json.load(open(fs.replace('_samp.dat', '_smc.json')))
        r = dict(GAIAEDR3_ID=int(row['GAIAEDR3_ID']), smc_conv_U=int(info['converged']),
                 smc_vrad_edge_U=int(info['vrad_edge']))
        r.update(summarize_star(fs, prob))
        rows.append(r)
    t = Table(rows=rows)
    fn = OUT + 'catalogs/sdss5_%s_summary.fits' % args.version
    t.write(fn, overwrite=True)
    print('%d of %d stars summarised -> %s' % (len(t), len(rc), fn))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('step', choices=['prep', 'fit', 'summarize'])
    ap.add_argument('--version', default=None)
    ap.add_argument('--control', type=int, default=0)
    ap.add_argument('--task', type=int, default=0)
    ap.add_argument('--ntasks', type=int, default=1)
    ap.add_argument('--overwrite', type=int, default=0)
    a = ap.parse_args()
    a.version = a.version or ('V0.40C' if a.control else 'V0.40U')
    {'prep': prep, 'fit': fit, 'summarize': summarize}[a.step](a)
