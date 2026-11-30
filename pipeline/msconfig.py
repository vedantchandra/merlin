"""
MINESweeper fit configurations, keyed by run version.

Every version-dependent choice (LSF convention, sampler, priors, EEP stratification) lives here
so that a version string fully determines how a star is fit, and so that old versions can be
reproduced after code or MINESweeper changes.

  get_config('V0.08')  -> the configuration V0.08 was run with (legacy LSF x 0.5, rwalk, one fit)
  get_config('V0.09')  -> EEP-stratified fits, instrumental LSF with a free Inst_R scale, Vrot = 0,
                          halo age prior, spectral error rescaling, CCF velocity prior, seed 1
  get_config('V0.10')  -> V0.09 with the broad U[4,14] Gyr age prior for every selection. Population age
                          priors (halo, Magellanic, ...) are applied afterwards by importance reweighting
                          the stratified samples (calcpars), so one fit serves every prior

Suffixes on a base version change one setting each, for the calibration tests:
  _s<N>      sampler seed N (default 1), e.g. V0.09_s2
  _single    one unstratified fit over the full EEP range (nlive scaled up to match the cost)
  _young     the broad YOUNG_AGE prior for every selection (age-prior sensitivity test)
e.g. V0.09_single_s2.
"""
import copy
import re

import numpy as np

DATADIR = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'

# EEP strata on MIST primary EEPs: [PMS/MS/turnoff | SGB/RGB | tip -> CHeB/HB | AGB]
STRATA = {
    'MS':   (100, 454),
    'RGB':  (454, 605),
    'CHeB': (605, 707),
    'AGB':  (707, 808),
}
STRATA_ORDER = ['MS', 'RGB', 'CHeB', 'AGB']
EEP_RANGE = (100, 808)

# MINESweeper commit the configurations below were validated with (dynesty3 branch, local fork)
MS_COMMIT = 'da6fdb8'

_BASE = {
    'V0.08': dict(
        lsf_mode='legacy',          # per-pixel sigma used directly as the smoothing kernel
        res_fac=0.5,                # sigma_arc x 0.5 (see audit: effective R ~8000, Vrot absorbs it)
        inst_r=None,                # fixed to the per-pixel array
        vrot={'pv_beta': [1.05, 1.5, 0.0, 250.0]},
        sampler=dict(samplertype='Static', samplemethod='rwalk', samplerbounds='multi',
                     walks=25, bootstrap=0, delta_logz_final=0.01, flushnum=1000),
        npoints=500,
        stratified=False,
        age={'tgaussian': [4.0, 14.0, 10.0, 4]},
        av_sigma=('frac', 0.15),
        blaze=[[1.0, 0.5], [0.0, 0.5], [0.0, 0.5], [0.0, 0.25]],
        parallax_floor=0.0,
        prefit=False,               # no CCF velocity or error rescaling
        rv_halfwidth=500.0,
        seed=None,
    ),
    'V0.09': dict(
        lsf_mode='instrumental',    # sigma_arc is the instrumental LSF; network resolution removed
        res_fac=1.0,
        # free scale on sigma_arc. Interior Gaussian prior, so (unlike Vrot, which can only broaden
        # and piles up at its 0 edge) it can sharpen or broaden the LSF without hitting a bound
        inst_r={'pv_tgaussian': [0.5, 1.5, 0.9, 0.15]},
        vrot={'fixed': 0.0},
        sampler=dict(samplertype='Static', samplemethod='rslice', samplerbounds='multi',
                     slices=5, bootstrap=0, delta_logz_final=0.1, flushnum=1000,
                     first_update={'min_ncall': 5000, 'min_eff': 10.0}),
        npoints=400,                # per stratum
        stratified=True,
        age={'tgaussian': [8.0, 14.0, 12.5, 1.5]},   # halo / stream / dwarf-galaxy targets
        av_sigma=('max', 0.03, 0.3),                 # sigma = max(0.03, 0.3 Av_SFD)
        blaze=[[1.0, 0.2], [0.0, 0.1], [0.0, 0.05], [0.0, 0.05]],
        parallax_floor=0.015,       # mas, added in quadrature
        prefit=True,                # CCF velocity + chi2_nu error rescaling before sampling
        rv_halfwidth=150.0,
        seed=1,
    ),
}

# selections that are not old populations get a broad age prior under V0.09. The floor is 4 Gyr because the MIST
# isochrones are unreliable for younger ages (2026-10-17; the calibration run used 1 Gyr, which affected one ylgr star)
YOUNG_SELECTIONS = ('rvs', 'tell', 'hvs', 'hvs_euclid', 'kd6', 'ylgr')
YOUNG_AGE = {'uniform': [4.0, 14.0]}

# V0.10: identical to V0.09 except the fit prior is U[4,14] for everyone (2026-10-18). Under the halo prior the
# sampler never visits < 8 Gyr, so no other age prior can be reached from those samples; U[4,14] covers them all
_BASE['V0.10'] = dict(copy.deepcopy(_BASE['V0.09']), age=dict(YOUNG_AGE))
# target priors the V0.10 samples are reweighted to. The strata screen keeps any stratum that survives under the fit
# prior OR under one of these (an old CHeB solution can lose to a young one under U[4,14] yet dominate under 'halo')
_BASE['V0.10']['reweight_priors'] = {'halo': dict(_BASE['V0.09']['age'])}
# V0.11 (2026-11-17): the V0.10 fits (samples are read from V0.10, no refit), with every RV corrected for its
# exposure's telluric O2 A/B-band shift (07_telluric_rv.py) and an empirical RV error model. The correction cuts
# MagE-Gaia scatter for cool standards from 3.5 to 1.7 km/s and the per-spectrum floor from 3.0 to 1.3 km/s
# (science/jet report, Appendix F). Vrad_err_tot = sqrt((s Vrad_err)^2 + f^2 + v_tell_err^2), s/f by Teff.
_BASE['V0.11'] = dict(copy.deepcopy(_BASE['V0.10']), samples_from='V0.10', telluric=True,
                      rv_err_model=dict(scale_cool=0.78, floor_cool=1.27, scale_hot=1.86, floor_hot=0.55,
                                        hot_teff=6500.0, tau_night=0.44))
TELLURIC_TABLE = DATADIR + 'catalogs/rvtell/spectra_tell.fits'


def get_config(version):
    """Return the fit configuration dict for a version string (see module docstring)."""
    m = re.match(r'^(V\d+\.\d+)((?:_single|_young|_s\d+)*)$', version)
    if m is None or m.group(1) not in _BASE:
        # unknown versions fall back to the V0.08 behaviour, which is what they were run with
        cfg = copy.deepcopy(_BASE['V0.08'])
        cfg['base'] = 'V0.08'
        return cfg
    cfg = copy.deepcopy(_BASE[m.group(1)])
    cfg['base'] = m.group(1)
    mods = m.group(2)
    if '_single' in mods:
        cfg['stratified'] = False
        cfg['npoints'] = 1000
    cfg['young_all'] = '_young' in mods
    s = re.search(r'_s(\d+)', mods)
    if s:
        cfg['seed'] = int(s.group(1))
    return cfg


def age_prior(cfg, selection):
    sel = selection.strip().lower() if isinstance(selection, str) else ''
    if cfg['base'] != 'V0.08' and (sel in YOUNG_SELECTIONS or cfg.get('young_all', False)):
        return dict(YOUNG_AGE)
    return dict(cfg['age'])


def report_age_prior(cfg, selection):
    """Age prior the default (unsuffixed) catalog columns are reported under. This is the fit prior, except for
    versions fitted under one broad prior and reweighted afterwards (V0.10), which report the V0.09 assignment:
    U[4,14] for YOUNG_SELECTIONS and the halo prior for everything else."""
    if 'reweight_priors' not in cfg:
        return age_prior(cfg, selection)
    sel = selection.strip().lower() if isinstance(selection, str) else ''
    if sel in YOUNG_SELECTIONS:
        return dict(YOUNG_AGE)
    return dict(cfg['reweight_priors']['halo'])


def lnprior_age(age, prior):
    """MINESweeper's (unnormalised) age prior at age [Gyr]; -inf outside its bounds."""
    age = np.asarray(age, float)
    if 'uniform' in prior:
        lo, hi = prior['uniform']
        return np.where((age >= lo) & (age <= hi), 0.0, -np.inf)
    lo, hi, mu, sig = prior['tgaussian']
    return np.where((age >= lo) & (age <= hi), -0.5 * ((age - mu) / sig) ** 2, -np.inf)


def av_prior(cfg, Av):
    """Truncated-Gaussian Av prior around the SFD value."""
    kind = cfg['av_sigma']
    if kind[0] == 'frac':
        return {'pv_tgaussian': [0.0, 3.0 * Av, Av, Av * kind[1]]}
    sig = max(kind[1], kind[2] * Av)
    return {'pv_tgaussian': [0.0, max(3.0 * Av, 0.1), Av, sig]}


def strata_list(cfg, strata=None):
    """(name, lo, hi) for each EEP range fitted under cfg; `strata` restricts the stratified case."""
    if not cfg['stratified']:
        return [('all', EEP_RANGE[0], EEP_RANGE[1])]
    names = STRATA_ORDER if strata is None else [s for s in STRATA_ORDER if s in strata]
    return [(s, STRATA[s][0], STRATA[s][1]) for s in names]


def samples_version(version):
    """Version whose sample files a version reads: V0.11 re-processes the V0.10 fits."""
    m = re.match(r'^(V\d+\.\d+)(.*)$', version)
    if m and m.group(1) in _BASE and _BASE[m.group(1)].get('samples_from'):
        return _BASE[m.group(1)]['samples_from'] + m.group(2)
    return version


def samplefile_path(gaiaid, date, version, catalog, stratum=None):
    """Sample file for one fit. Stratified versions write one file per EEP stratum
    (..._samp_<stratum>.dat); calcpars combines them into the unsuffixed file."""
    suffix = '' if stratum in (None, 'all') else '_' + stratum
    version = samples_version(version)
    return '{OUTDIR}samples/{CATALOG}/{VER}/mage_{GAIAID}_{MJD}_{VER}_samp{SUF}.dat'.format(
        OUTDIR=DATADIR, CATALOG=catalog, VER=version, GAIAID=gaiaid, MJD=date, SUF=suffix)


def prefit_cache_path(gaiaid, date, version, catalog):
    version = samples_version(version)
    return '{OUTDIR}samples/{CATALOG}/{VER}/mage_{GAIAID}_{MJD}_{VER}_prefit.json'.format(
        OUTDIR=DATADIR, CATALOG=catalog, VER=version, GAIAID=gaiaid, MJD=date)


def strata_plan_path(gaiaid, date, version, catalog):
    """Which strata the screen chose for this star (written at submission)."""
    version = samples_version(version)
    return '{OUTDIR}samples/{CATALOG}/{VER}/mage_{GAIAID}_{MJD}_{VER}_strata.json'.format(
        OUTDIR=DATADIR, CATALOG=catalog, VER=version, GAIAID=gaiaid, MJD=date)


def parsfile_path(gaiaid, date, version, catalog):
    return '{OUTDIR}pars/{CATALOG}/{VER}/mage_{GAIAID}_{MJD}_{VER}.pars'.format(
        OUTDIR=DATADIR, CATALOG=catalog, VER=version, GAIAID=gaiaid, MJD=date)


# MS_STATUS codes written to .pars / rcat
STATUS = {
    'ok': 0,
    'partial_strata': 1,     # some planned strata missing or unconverged; combined over the rest
    'not_converged': 2,
    'no_samples': 3,         # sample file(s) missing or unreadable
    'not_fitted': -1,        # set by 06_mkrcat when no .pars exists
}
