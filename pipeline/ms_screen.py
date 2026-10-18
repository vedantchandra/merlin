"""
Photometry + parallax pre-screen that decides which EEP strata are worth fitting for a star.

Stratified fits (msconfig.STRATA) are exact but cost one dynesty run per stratum. Most strata can
be ruled out before sampling:
  - a hot star (blue colours) has no RGB/AGB solution at any metallicity or age;
  - a faint star with a near-zero parallax cannot be a nearby main-sequence dwarf;
  - an old-population age prior removes young/massive solutions.
This module makes those arguments quantitative. For every point of a MIST library (EEP, mass,
[Fe/H], [a/Fe], age) it fits the observed SED for distance modulus and Av (linear least squares,
with the run's Av prior) and adds the parallax chi^2 at that distance. The best chi^2 within each
stratum is a profile likelihood for that stratum. A stratum is skipped only if it is worse than
the best stratum by more than DCHI2_SKIP, i.e. if it is excluded at >6 sigma by the photometry and
parallax alone. The spectrum is ignored, so the screen is conservative: the spectrum can only
disfavour strata further, and the evidence-weighted combination handles everything kept.

Build the library once (outerhalo env, ~10 min):
    python ms_screen.py --build
"""
import os, sys, argparse, time
import numpy as np
import h5py

import msconfig

datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
LIBFILE = datadir + 'catalogs/ms_screen_lib.npz'
MISTgrid = '/n/home03/vchandra/software/MS_files/MIST_2.0_spot_EEPtrk_small.h5'
photNN = '/n/home03/vchandra/software/MS_files/VARRV/'

DCHI2_SKIP = 36.0

# acat column -> MINESweeper filter, with the same floors / bright limits as runMS
BANDS = [
    ('GAIAEDR3_G_CORRECTED', 'GAIAEDR3_G_ERR', 'GaiaEDR3_G', 0.05, None),
    ('GAIAEDR3_BP', 'GAIAEDR3_BP_ERR', 'GaiaEDR3_BP', 0.05, None),
    ('GAIAEDR3_RP', 'GAIAEDR3_RP_ERR', 'GaiaEDR3_RP', 0.05, None),
    ('PS_G', 'PS_G_ERR', 'PS_g', 0.02, 14.0),
    ('PS_R', 'PS_R_ERR', 'PS_r', 0.02, 14.0),
    ('PS_I', 'PS_I_ERR', 'PS_i', 0.02, 14.0),
    ('PS_Z', 'PS_Z_ERR', 'PS_z', 0.02, 14.0),
    ('PS_Y', 'PS_Y_ERR', 'PS_y', 0.02, 14.0),
    ('TMASS_J', 'TMASS_J_ERR', '2MASS_J', 0.05, 5.0),
    ('TMASS_H', 'TMASS_H_ERR', '2MASS_H', 0.05, 5.0),
    ('TMASS_K', 'TMASS_K_ERR', '2MASS_Ks', 0.05, 5.0),
    ('UNWISE_W1', 'UNWISE_W1_ERR', 'WISE_W1', 0.05, 8.0),
    ('UNWISE_W2', 'UNWISE_W2_ERR', 'WISE_W2', 0.05, 8.0),
]
# SDSS is left out of the screen: gall2's SDSS columns are suspect (krieg) and the bands are
# redundant with PS1 for this purpose


def build_library(afe_list=(0.0, 0.2, 0.4), age_range=(1.0, 14.5), thin=1):
    from minesweeper import genmod
    GM = genmod.GenMod()
    filters = [b[2] for b in BANDS]
    GM._initphotnn(filters, nnpath=photNN)
    out = {k: [] for k in ['EEP', 'mass', 'feh', 'afe', 'age', 'teff', 'logg', 'logR']}
    with h5py.File(MISTgrid, 'r') as f:
        for key in f['index'][:]:
            feh_s, afe_s, vv = key.decode().split('/')
            if float(afe_s) not in afe_list:
                continue
            t = f[feh_s][afe_s][vv][:]
            age = 10 ** (t['log_age'] - 9.0)
            sel = (age >= age_range[0]) & (age <= age_range[1]) & (t['EEP'] >= msconfig.EEP_RANGE[0]) & (t['EEP'] <= msconfig.EEP_RANGE[1])
            t = t[sel][::thin]
            out['EEP'].append(t['EEP']); out['mass'].append(t['initial_mass'])
            out['feh'].append(t['[Fe/H]']); out['afe'].append(t['[a/Fe]'])
            out['age'].append(10 ** (t['log_age'] - 9.0)); out['teff'].append(10 ** t['log_Teff'])
            out['logg'].append(t['log_g']); out['logR'].append(t['log_R'])
            print('  %s/%s: %i points' % (feh_s, afe_s, len(t))); sys.stdout.flush()
    lib = {k: np.concatenate(v).astype(np.float32) for k, v in out.items()}
    n = len(lib['EEP'])
    print('library: %i points; evaluating photometric NN...' % n); sys.stdout.flush()
    M0 = np.zeros((n, len(filters)), dtype=np.float32)
    M1 = np.zeros((n, len(filters)), dtype=np.float32)
    t0 = time.time()
    for i in range(n):
        p = [float(lib['teff'][i]), float(lib['logg'][i]), float(lib['feh'][i]), float(lib['afe'][i]), float(lib['logR'][i]), 10.0]
        s0 = GM.genphot(p + [0.0]); s1 = GM.genphot(p + [1.0])
        M0[i] = [s0[ff] for ff in filters]; M1[i] = [s1[ff] for ff in filters]
        if i % 100000 == 0:
            print('   %i / %i (%.0f s)' % (i, n, time.time() - t0)); sys.stdout.flush()
    np.savez_compressed(LIBFILE, M=M0, k=M1 - M0, filters=np.array(filters), **lib)
    print('wrote %s' % LIBFILE)


_lib = None
def load_library():
    global _lib
    if _lib is None:
        d = np.load(LIBFILE)
        _lib = {k: d[k] for k in d.files}
    return _lib


def star_photometry(row):
    """Observed magnitudes / errors (with floors) and a band mask matching the library columns."""
    m = np.full(len(BANDS), np.nan); e = np.full(len(BANDS), np.nan)
    for j, (col, ecol, _, floor, bright) in enumerate(BANDS):
        try:
            v, ev = float(row[col]), float(row[ecol])
        except (KeyError, ValueError, TypeError):
            continue
        if not (np.isfinite(v) and np.isfinite(ev) and 5.0 < v < 90.0 and abs(ev) < 90.0):
            continue
        if bright is not None and v <= bright:
            continue
        m[j], e[j] = v, np.sqrt(ev ** 2 + floor ** 2)
    return m, e


def screen(row, cfg, selection='', dchi2=DCHI2_SKIP, verbose=True):
    """Profile chi^2 per stratum and the list of strata to fit, for one acat row.

    Returns (keep, info) where keep is the list of stratum names to fit and info holds the
    per-stratum minimum chi^2 and the best-fit distance at that minimum."""
    lib = load_library()
    m, e = star_photometry(row)
    good = np.isfinite(m)
    if good.sum() < 3:
        return list(msconfig.STRATA_ORDER), {'reason': 'fewer than 3 usable bands; fitting all strata'}

    # population cuts that the run's priors impose anyway
    age_p = msconfig.age_prior(cfg, selection)
    lo, hi = list(age_p.values())[0][:2]
    sel = (lib['age'] >= lo) & (lib['age'] <= hi)
    M = lib['M'][sel][:, good].astype(float); k = lib['k'][sel][:, good].astype(float)
    eep = lib['EEP'][sel]
    w = 1.0 / e[good] ** 2
    y = m[good][None, :] - M                           # = mu + k * Av

    Av0 = 3.1 * 0.86 * float(row['EBV'])
    avp = msconfig.av_prior(cfg, Av0)['pv_tgaussian']
    av_hi, av_mu, av_sig = avp[1], avp[2], max(avp[3], 1e-3)

    # weighted linear least squares for (mu, Av) with a Gaussian prior on Av, per library point
    S1 = w.sum(); Sk = (w * k).sum(1); Skk = (w * k * k).sum(1)
    Sy = (w * y).sum(1); Sky = (w * k * y).sum(1)
    pa = 1.0 / av_sig ** 2
    det = S1 * (Skk + pa) - Sk ** 2
    Av = (S1 * (Sky + pa * av_mu) - Sk * Sy) / det
    Av = np.clip(Av, 0.0, av_hi)
    mu = (Sy - Sk * Av) / S1
    resid = y - mu[:, None] - k * Av[:, None]
    chi2 = (w * resid ** 2).sum(1) + pa * (Av - av_mu) ** 2

    plx = float(row['GAIAEDR3_PARALLAX_CORRECTED']); eplx = float(row['GAIAEDR3_PARALLAX_ERROR'])
    if np.isfinite(plx) and np.isfinite(eplx) and eplx > 0:
        eplx = np.sqrt(eplx ** 2 + cfg['parallax_floor'] ** 2)
        plx_mod = 10 ** (2.0 - mu / 5.0)                 # mas, for d = 10^(mu/5+1) pc
        chi2 = chi2 + ((plx - plx_mod) / eplx) ** 2

    def stratum_minima(win):
        out = {}
        for s in msconfig.STRATA_ORDER:
            a, b = msconfig.STRATA[s]
            ins = (eep >= a) & (eep < b) if s != 'AGB' else (eep >= a) & (eep <= b)
            ins &= win
            if ins.sum() == 0:
                out[s] = (np.inf, np.nan)
                continue
            i = np.argmin(np.where(ins, chi2, np.inf))
            out[s] = (float(chi2[i]), float(10 ** (mu[i] / 5.0 + 1) / 1000.0))
        return out

    def passing(mins):
        best = min(v[0] for v in mins.values())
        return {s for s in msconfig.STRATA_ORDER if mins[s][0] - best <= dchi2}

    info = stratum_minima(np.ones(len(eep), bool))
    kept = passing(info)
    # strata needed by the priors the samples will be reweighted to (V0.10+), each screened within its own age range
    age = lib['age'][sel]
    for name, p in cfg.get('reweight_priors', {}).items():
        tlo, thi = list(p.values())[0][:2]
        extra = passing(stratum_minima((age >= tlo) & (age <= thi))) - kept
        if extra and verbose:
            print('   ... kept for the %s prior: %s' % (name, ','.join(sorted(extra))))
        kept |= extra
    keep = [s for s in msconfig.STRATA_ORDER if s in kept]
    if verbose:
        print('   ... strata screen (min chi2 [phot+plx], d_kpc at min):')
        for s in msconfig.STRATA_ORDER:
            print('         %-4s chi2=%9.1f  d=%7.2f  %s' % (s, info[s][0], info[s][1], 'fit' if s in keep else 'skip'))
    return keep, info


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', action='store_true')
    ap.add_argument('--thin', type=int, default=1)
    a = ap.parse_args()
    if a.build:
        build_library(thin=a.thin)
