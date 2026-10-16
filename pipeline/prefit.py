"""
Quick deterministic spectral pre-fit, run before sampling (V0.09+):

  1. velocity from a chi^2 cross-correlation against a few NN templates (cool giant, warm giant,
     turnoff, dwarf, BHB), continuum-normalised by a running median;
  2. a least-squares fit of Teff, log(g), [Fe/H], [a/Fe], Vrad and the 4 blaze coefficients
     (Vrot = 0, LSF = sigma_arc x 0.9) starting from the best template.

Outputs the velocity used to centre the Vrad prior (replaces the flat +/-500 km/s prior, 11 V0.08
fits ended on its walls) and chi2_nu at the least-squares optimum, used to rescale the spectral
errors so that the sampled likelihood is not over-confident (V0.08 median chi2_nu = 2.1).
Results are cached per star, so every stratum of a star uses identical inputs.
"""
import os, json
import numpy as np
from scipy.ndimage import median_filter
from scipy.optimize import least_squares
from scipy import constants

ckms = constants.c / 1000.0

TEMPLATES = [  # Teff, logg, [Fe/H], [a/Fe]
    (4700., 1.5, -2.0, 0.4),
    (5300., 2.5, -1.5, 0.3),
    (6200., 4.0, -1.5, 0.3),
    (5600., 4.5, -0.3, 0.0),
    (7800., 3.2, -2.0, 0.4),
]


def _contnorm(f, width=101):
    c = median_filter(f, size=width, mode='nearest')
    return f / np.where(c > 0, c, np.nan)


def run(GM, wave, flux, ivar, wresl, cachefile=None, vgrid=(-1200.0, 1200.0, 2.0), verbose=True):
    if cachefile is not None and os.path.exists(cachefile):
        with open(cachefile) as f:
            res = json.load(f)
        if verbose:
            print('   ... prefit (cached): Vrad=%.1f chi2_nu=%.2f' % (res['vrad'], res['chi2nu']))
        return res

    lsf = 0.9 * wresl
    fn = _contnorm(flux)
    ivn = ivar * (flux / np.where(fn != 0, fn, np.nan)) ** 2
    ivn[~np.isfinite(ivn) | ~np.isfinite(fn)] = 0.0
    fn[~np.isfinite(fn)] = 1.0

    # 1. template chi^2 CCF: build each template on a padded grid at v=0 and shift by interpolation
    dl = np.median(np.diff(wave))
    pad = wave[0] * 1300.0 / ckms
    twave = np.arange(wave[0] - pad, wave[-1] + pad, dl)
    tlsf = np.interp(twave, wave, lsf)
    vels = np.arange(vgrid[0], vgrid[1] + vgrid[2], vgrid[2])
    best = (np.inf, None, None)
    for tp in TEMPLATES:
        m = GM.genspec(list(tp) + [0.0, 0.0, np.nan, tlsf], outwave=twave, modpoly=False)[1]
        mn = _contnorm(m)
        chis = np.array([np.sum(ivn * (fn - np.interp(wave / (1 + v / ckms), twave, mn)) ** 2) for v in vels])
        i = int(np.argmin(chis))
        if chis[i] < best[0]:
            best = (chis[i], tp, vels[i])
    _, tp0, v0 = best

    # 2. least squares on the un-normalised spectrum with the blaze polynomial
    err = 1.0 / np.sqrt(ivar)
    def resid(x):
        pars = [x[0], x[1], x[2], x[3], x[4], 0.0, np.nan, lsf] + list(x[5:])
        m = GM.genspec(pars, outwave=wave, modpoly=True)[1]
        r = (flux - m) / err
        r[~np.isfinite(r)] = 0.0
        return r
    x0 = [tp0[0], tp0[1], tp0[2], tp0[3], v0, 1.0, 0.0, 0.0, 0.0]
    lo = [3500., 0.0, -4.0, -0.2, v0 - 60., 0.3, -1.0, -1.0, -1.0]
    hi = [10000., 5.5, 0.5, 0.6, v0 + 60., 3.0, 1.0, 1.0, 1.0]
    x0 = np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6)
    try:
        sol = least_squares(resid, x0, bounds=(lo, hi), x_scale=[300., 0.3, 0.3, 0.1, 5., 0.05, 0.02, 0.02, 0.02],
                            diff_step=1e-3, max_nfev=400)
        x = sol.x
        chi2 = float(np.sum(sol.fun ** 2))
        ok = bool(sol.success)
    except Exception as e:
        print('   ... prefit least squares failed (%r); using template values' % (e,))
        x = x0; chi2 = float(np.sum(resid(x0) ** 2)); ok = False
    npix = int(np.sum(ivar > 0))
    chi2nu = chi2 / max(npix - len(x), 1)
    res = dict(vrad_ccf=float(v0), template=list(tp0), vrad=float(x[4]), teff=float(x[0]), logg=float(x[1]),
               feh=float(x[2]), afe=float(x[3]), chi2=chi2, npix=npix, chi2nu=float(chi2nu), success=ok)
    if verbose:
        print('   ... prefit: CCF Vrad=%.1f (template %s); LSQ Teff=%.0f logg=%.2f [Fe/H]=%.2f Vrad=%.1f chi2_nu=%.2f'
              % (v0, tp0, x[0], x[1], x[2], x[4], chi2nu))
    if cachefile is not None:
        tmp = cachefile + '.tmp%d' % os.getpid()
        with open(tmp, 'w') as f:
            json.dump(res, f)
        os.replace(tmp, cachefile)
    return res
