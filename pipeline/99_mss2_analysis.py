"""
MSS re-analysis: plausibility of Magellanic Stellar Stream membership for every MagE + SDSS-V star beyond 40 kpc,
scored separately on four axes, with several kinematic methods compared against each other.

Inputs: mss2_parent.fits (99_mss2_sample.py), mss2_orbits.fits + mss2_orbit_tracks.npz (99_mss2_orbits.py),
mock_lmc_debris.fits (99_mss2_mock.py), the Nidever+10 H I map (<datadir>/aux/ms_hi/), and the SDSS-V magcloud
(V0.35) and clean (V0.40) catalogs as chemical references.

Axes (each pass / fail, judged without the others):
  sky        trailing side (L_MS < -20) and clear of the Clouds' periphery (> 25 deg from the LMC, > 12 deg from the
             SMC), and either inside the 90% region of the mock LMC debris in (L_MS, B_MS) or within 15 deg of H I
             with log N_HI >= 19
  kinematics several methods (C23 L_X cut, tuned L_X cut, orbital-pole alignment with the LMC, LMC-bound fraction,
             mock-debris density in (L_MS, V_GSR, pm_L, pm_B)); evaluated by recovery of the C23 members against the
             pass rate of an off-stream control (stars outside the mock's 99% sky region). The adopted kinematic
             test is pole alignment AND (f_bound or mock kinematics) - see `kin_ok`
  distance   within 2 sigma (intrinsic + measurement) of the distance gradient d(L_MS) fitted to sky+kinematics
             stars with a mixture model
  chemistry  [alpha/Fe] offset from the star's own survey's halo sequence: the Clouds are alpha-poor relative to the
             halo above [Fe/H] ~ -1.8 (Nidever+20, Hasselquist+21), so a star there fails if it is > 1 sigma alpha-rich
             and supports membership if > 1 sigma alpha-poor; below -1.8 the test is uninformative (pass)
Gold: all four pass with the strong kinematic tier (pole-aligned and LMC-bound), not a satellite member or an
Orphan-Chenab match. Silver: plausible kinematics + two of the others.

    python 99_mss2_analysis.py
Outputs in <datadir>/plots/mss2/: mss2_members.fits, mss2_*.png, mss2_summary.json
"""
import importlib.util
import json
import os

import numpy as np
from astropy.table import Table, join
from scipy.optimize import minimize
from scipy.stats import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('mssc', os.path.join(HERE, '99_mss_candidates.py'))
mssc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mssc)
D = mssc.DATADIR
OUT = D + 'plots/mss2/'
HI = D + 'aux/ms_hi/ms_hi_grid.npz'
SDSS5 = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/sdss5/catalogs/'
# MagE -> SDSS-V abundance scale (77 stars in both, 99_mss_sdss5 overlap test: SDSS-V - MagE)
MAGE_TO_S5 = dict(FeH=-0.016, aFe=0.034)
LOG_NHI = 19.0
# mock-density bandwidths per feature
BW = dict(L_MS=4.0, B_MS=4.0, logd=0.04, V_gsr=15.0, pmL=0.04, pmB=0.04)
HDR_SKY, HDR_KIN = 0.10, 0.10          # inside the 90% highest-density region of the mock


def f(t, c):
    return np.asarray(t[c], float)


def strcols(t):
    """FITS round trips give bytes (and masked) string columns: make them plain str."""
    for c in t.colnames:
        if t[c].dtype.kind in 'SU':
            col = t[c].filled('') if hasattr(t[c], 'filled') else t[c]
            t[c] = np.char.strip(np.asarray(col).astype(str))
    return t


# ---------------------------------------------------------------- mock-debris densities
def mock_density(X, E, M, bw, chunk=200):
    """Mean over mock points M (k, p) of a Gaussian with variance bw^2 + E^2 at each star X (n, p)."""
    out = np.zeros(len(X))
    for i0 in range(0, len(X), chunk):
        x, e = X[i0:i0 + chunk, None, :], E[i0:i0 + chunk, None, :]
        var = bw[None, None, :] ** 2 + e ** 2
        lp = -0.5 * (((x - M[None]) ** 2) / var + np.log(2 * np.pi * var)).sum(-1)
        mx = lp.max(1, keepdims=True)
        out[i0:i0 + chunk] = (mx[:, 0] + np.log(np.exp(lp - mx).mean(1)))
    return out


def hdr_level(lp_star, lp_mock):
    """Fraction of mock points whose own density is below the star's (0 = outside all, 1 = at the peak)."""
    s = np.sort(lp_mock)
    return np.searchsorted(s, lp_star) / len(s)


def features(t, keys):
    X = np.column_stack([np.log10(f(t, 'Dist_U')) if k == 'logd' else f(t, k) for k in keys])
    E = np.zeros_like(X)
    for j, k in enumerate(keys):
        if k == 'logd':
            E[:, j] = 0.5 * (f(t, 'Dist_U_lerr') + f(t, 'Dist_U_uerr')) / f(t, 'Dist_U') / np.log(10)
        elif k in ['V_gsr', 'pmL', 'pmB']:
            E[:, j] = f(t, k + '_err')
    return X, E


def mock_features(m, keys):
    return np.column_stack([np.log10(f(m, 'dist')) if k == 'logd' else f(m, k) for k in keys])


# ---------------------------------------------------------------- H I
def hi_distance(t):
    """Angular distance [deg] to the nearest H I pixel with log N_HI >= LOG_NHI (Nidever+10 native pixels)."""
    from scipy.spatial import cKDTree
    z = np.load(HI)
    m = z['pts_logNHI'] >= LOG_NHI
    def xyz(ra, dec):
        ra, dec = np.radians(ra), np.radians(dec)
        return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    tree = cKDTree(xyz(z['pts_ra'][m], z['pts_dec'][m]))
    dch, _ = tree.query(xyz(f(t, 'ra'), f(t, 'dec')))
    return np.degrees(2 * np.arcsin(dch / 2))


# ---------------------------------------------------------------- chemistry
FEH_KNEE = -1.8     # below this the Clouds and the halo overlap in [alpha/Fe] (Cloud alpha-knee ~ -2.2; N20, H21)


def halo_sequence(feh, afe, bins=np.arange(-3.0, 0.01, 0.2), nmin=30):
    """Running median and robust scatter of [alpha/Fe] vs [Fe/H] (bin centres, median, sigma)."""
    c, med, sig = [], [], []
    for lo in bins[:-1]:
        m = (feh > lo) & (feh < lo + 0.2) & np.isfinite(afe)
        if m.sum() >= nmin:
            c.append(lo + 0.1)
            med.append(np.median(afe[m]))
            sig.append(1.4826 * np.median(np.abs(afe[m] - np.median(afe[m]))))
    return np.array(c), np.array(med), np.array(sig)


def chem_refs():
    """Halo [alpha/Fe] sequences on each survey's own scale: SDSS-V V0.40 clean giants beyond 15 kpc away from the
    Clouds' side of the sky, and MagE V0.10 (U columns) beyond 15 kpc. Also returns the SDSS-V magcloud V0.35
    Cloud giants, kept for comparison only: on that run the Clouds come out *more* alpha-rich than the halo
    below [Fe/H] = -1.5, opposite to APOGEE (Nidever+20, Hasselquist+21), so it is not used as a reference."""
    h = Table.read(SDSS5 + 'mwmhalo_clean_rcat_V0.40.0_MSG.fits')
    lm, _ = mssc.lms(f(h, 'RA'), f(h, 'DEC'))
    h = h[(h['FLAG'] == 0) & (f(h, 'Dist') > 15) & (f(h, 'logg') < 3.5) & (np.abs(lm) > 30)]
    m = Table.read(D + 'catalogs/mage_rcat_V0.10_MSG.fits')
    m = m[(m['MS_STATUS'] == 0) & (m['dup'] != 2) & (f(m, 'Dist_U') > 15)]
    mc = Table.read(SDSS5 + 'mwmhalo_magcloud_rcat_V0.35.0_MSG.fits')
    ra, vr, d = f(mc, 'RA'), f(mc, 'Vrad'), f(mc, 'Dist')
    mc = mc[(mc['FLAG'] == 0) & (f(mc, 'logg') < 3.5) & (d > 35) & (d < 80) &
            (((ra >= 45) & (np.abs(vr - 262) < 80)) | ((ra < 45) & (np.abs(vr - 146) < 60)))]
    return dict(SDSSV=halo_sequence(f(h, 'FeH'), f(h, 'aFe')), MagE=halo_sequence(f(m, 'FeH_U'), f(m, 'aFe_U')),
                clouds_v035=halo_sequence(f(mc, 'FeH'), f(mc, 'aFe')),
                raw=dict(SDSSV=np.column_stack([f(h, 'FeH'), f(h, 'aFe')]),
                         clouds_v035=np.column_stack([f(mc, 'FeH'), f(mc, 'aFe')])))


def chem_delta(t, refs):
    """[alpha/Fe] offset from the survey's own halo sequence, and its significance."""
    out_d, out_z = np.full(len(t), np.nan), np.full(len(t), np.nan)
    for sv, key in [('MagE', 'MagE'), ('SDSS-V', 'SDSSV')]:
        m = np.asarray(t['survey']) == sv
        c, med, sig = refs[key]
        fe, af = f(t, 'FeH')[m], f(t, 'aFe')[m]
        out_d[m] = af - np.interp(fe, c, med)
        out_z[m] = out_d[m] / np.hypot(f(t, 'aFe_err')[m], np.interp(fe, c, sig))
    return out_d, out_z


# ---------------------------------------------------------------- distance gradient
L0 = -50.0


def fit_gradient(L, d, e, dbg, dlo=40.0, nboot=300, seed=1):
    """Mixture model for distances along the stream:
        d ~ (1 - f) N_trunc(a + b (L - L0), s^2 + e^2; d > dlo) + f p_bg(d)
    where p_bg is the empirical distance distribution of field stars in the same sky region (dbg; the survey
    selection piles stars up at 40-55 kpc, which a uniform background would turn into a fake stream component).
    Returns the parameters and bootstrap errors."""
    kde = np.histogram(np.log(dbg), bins=np.linspace(np.log(dlo), np.log(250), 41), density=True)
    def lbg(x):
        i = np.clip(np.digitize(np.log(x), kde[1]) - 1, 0, len(kde[0]) - 1)
        return np.log(np.maximum(kde[0][i], 1e-4)) - np.log(x)
    def nll(p, L, d, e):
        a, b, ls, lf = p
        s2 = np.exp(2 * ls) + e ** 2
        fo = 1 / (1 + np.exp(-lf))
        mu = a + b * (L - L0)
        # the sample stops at dlo: normalise the stream Gaussian over [dlo, inf)
        ln = -0.5 * ((d - mu) ** 2 / s2 + np.log(2 * np.pi * s2)) - norm.logsf((dlo - mu) / np.sqrt(s2))
        return -np.sum(np.logaddexp(np.log(1 - fo) + ln, np.log(fo) + lbg(d)))
    starts = [[a0, -0.3, np.log(8.0), lf0] for a0 in [60, 75, 90] for lf0 in [-2.0, 0.0]]
    fits = [minimize(nll, p0, args=(L, d, e), method='Nelder-Mead', options=dict(maxiter=6000, xatol=1e-4))
            for p0 in starts]
    best = min(fits, key=lambda r: r.fun).x
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(nboot):
        i = rng.integers(0, len(L), len(L))
        boots.append(minimize(nll, best, args=(L[i], d[i], e[i]), method='Nelder-Mead',
                              options=dict(maxiter=4000)).x)
    boots = np.array(boots)
    out = dict(a=best[0], b=best[1], s=np.exp(best[2]), fout=1 / (1 + np.exp(-best[3])),
               a_err=np.std(boots[:, 0]), b_err=np.std(boots[:, 1]), s_err=np.std(np.exp(boots[:, 2])), n=len(L))
    return out


# ---------------------------------------------------------------- method evaluation
def rate(m, sel):
    return float(np.sum(m & sel)) / max(1, np.sum(sel))


def main():
    T = Table.read(OUT + 'mss2_parent.fits')
    O = Table.read(OUT + 'mss2_orbits.fits')
    T = strcols(join(T, O, keys='GAIAEDR3_ID', join_type='left'))
    T = T[np.argsort(f(T, 'L_MS'))]
    mage = np.asarray(T['survey']) == 'MagE'
    T['FeH_s5'] = f(T, 'FeH') + np.where(mage, MAGE_TO_S5['FeH'], 0)
    T['aFe_s5'] = f(T, 'aFe') + np.where(mage, MAGE_TO_S5['aFe'], 0)
    sat = np.asarray(T['satellite']) != ''
    T['sat'] = sat
    orph = np.asarray(T['orphan'], bool)
    c23 = np.asarray(T['c23'], bool)
    CLL = np.array([float(x) for x in T.meta['L_LMC'].split(',')])
    Ltot_lmc = np.linalg.norm(CLL)

    # mock debris
    mk = Table.read(OUT + 'mock_lmc_debris.fits')
    mk = mk[np.asarray(mk['stripped']) & (f(mk, 'dist') > 30)]
    rng = np.random.default_rng(2)
    mk = mk[rng.choice(len(mk), min(len(mk), 30000), replace=False)]
    msub = mk[rng.choice(len(mk), 4000, replace=False)]
    res = {}
    for name, keys in [('sky', ['L_MS', 'B_MS']), ('kin', ['L_MS', 'V_gsr', 'pmL', 'pmB']),
                       ('dist', ['L_MS', 'logd'])]:
        bw = np.array([BW[k] for k in keys])
        Mk = mock_features(mk, keys)
        X, E = features(T, keys)
        lp = mock_density(X, E, Mk, bw)
        lpm = mock_density(mock_features(msub, keys), np.zeros((len(msub), len(keys))), Mk, bw)
        T['mock_lp_' + name] = lp
        T['hdr_' + name] = hdr_level(lp, lpm)
        print('mock %s: C23 HDR levels %s' % (name, np.round(np.sort(f(T, 'hdr_' + name)[c23]), 2)))

    # ---- sky axis
    T['hi_dist'] = hi_distance(T)
    # stream region: trailing side, clear of the Clouds' periphery (C23 used L_MS < -15; the periphery reaches
    # ~20-30 deg from the LMC, Belokurov+17/Nidever+19)
    import astropy.units as u
    import astropy.coordinates as coord
    sc = coord.SkyCoord(ra=f(T, 'ra') * u.deg, dec=f(T, 'dec') * u.deg)
    sep_smc = sc.separation(coord.SkyCoord(ra=mssc.CLOUDS['SMC'][0] * u.deg, dec=mssc.CLOUDS['SMC'][1] * u.deg)).deg
    sep_lmc = sc.separation(coord.SkyCoord(ra=mssc.CLOUDS['LMC'][0] * u.deg, dec=mssc.CLOUDS['LMC'][1] * u.deg)).deg
    T['periphery'] = (sep_lmc < 25) | (sep_smc < 12)
    trailing = (f(T, 'L_MS') < -20) & ~T['periphery']
    T['sky_ok'] = ((f(T, 'hdr_sky') > HDR_SKY) & trailing) | (f(T, 'hi_dist') < 15) & trailing
    T['leading_region'] = (f(T, 'L_MS') > 10) & ((f(T, 'hdr_sky') > HDR_SKY) | (f(T, 'hi_dist') < 15))
    control = (f(T, 'hdr_sky') < 0.01) & ~sat
    print('sky: C23 pass %d/13; HI distance of C23 members: %s' % (np.sum(T['sky_ok'] & c23),
                                                                   np.round(np.sort(f(T, 'hi_dist')[c23]))))
    print('control (outside the mock 99%% sky region, no satellites): %d stars' % control.sum())

    # ---- kinematic methods
    lx, lxe, ly = f(T, 'LX'), f(T, 'LX_err'), f(T, 'LY')
    vg = f(T, 'V_gsr')
    th = f(T, 'theta_pole')
    lrat = f(T, 'Ltot') / Ltot_lmc
    meth = {
        'C23 stated (L_X - sig < -8.5)': (lx - lxe < mssc.LX_CUT),
        'C23 effective (+ L_Y < 2.5, V_GSR < 0)': (lx - lxe < mssc.LX_CUT) & (ly < mssc.LY_CUT) & (vg < 0),
        'C23 point estimate (L_X < -8.5, L_Y, V_GSR)': (lx < mssc.LX_CUT) & (ly < mssc.LY_CUT) & (vg < 0),
    }
    for tc in [20, 30, 40, 50]:
        meth['pole: theta < %d' % tc] = th < tc
        meth['pole: theta < %d, 0.4 < |L|/|L_LMC| < 2' % tc] = (th < tc) & (lrat > 0.4) & (lrat < 2)
    for fb in [0.1, 0.2, 0.3]:
        meth['f_bound > %.1f' % fb] = f(T, 'f_bound') > fb
    meth['f_bound2 > 0.2'] = f(T, 'f_bound2') > 0.2
    meth['f_close > 0.2'] = f(T, 'f_close') > 0.2
    meth['C23-like: r_peri,LMC < 60 kpc in > 30% draws'] = f(T, 'rLMC_min_84') < 60
    for h in [0.05, 0.1, 0.2]:
        meth['mock kinematics HDR > %.2f' % h] = f(T, 'hdr_kin') > h
    meth['pole < 40 & (f_bound > 0.1 | mock kin > 0.1)'] = (th < 40) & ((f(T, 'f_bound') > 0.1) |
                                                                       (f(T, 'hdr_kin') > 0.1))
    meth['pole < 40 & f_bound > 0.1 & mock kin > 0.05'] = (th < 40) & (f(T, 'f_bound') > 0.1) & \
        (f(T, 'hdr_kin') > 0.05)
    good = ~sat & ~orph
    ev = []
    for k, m in meth.items():
        ev.append(dict(method=k, tpr=rate(m, c23 & good), n_c23=int(np.sum(m & c23 & good)), fpr=rate(m, control),
                       n_ctrl=int(np.sum(m & control)), n_sky=int(np.sum(m & T['sky_ok'] & good))))
    print('\n%-50s %5s %6s %6s' % ('kinematic method', 'C23', 'ctrl%', 'n_sky'))
    for e in ev:
        print('%-50s %2d/%-2d %6.2f %6d' % (e['method'], e['n_c23'], np.sum(c23 & good), 100 * e['fpr'], e['n_sky']))

    # tuned L_X cut: scan thresholds, pick the one maximising TPR - 5 FPR (pure-sample preference, as C23)
    best = None
    for cut in np.arange(-20, -2, 0.5):
        for ymax in [1.0, 2.5, 5.0, 10.0]:
            m = (lx < cut) & (np.abs(ly) < ymax) & (vg < 0)
            sc = rate(m, c23 & good) - 5 * rate(m, control)
            if best is None or sc > best[0]:
                best = (sc, cut, ymax)
    _, LXT, LYT = best
    meth['tuned: L_X < %.1f, |L_Y| < %.1f, V_GSR < 0' % (LXT, LYT)] = (lx < LXT) & (np.abs(ly) < LYT) & (vg < 0)
    m = meth['tuned: L_X < %.1f, |L_Y| < %.1f, V_GSR < 0' % (LXT, LYT)]
    ev.append(dict(method='tuned: L_X < %.1f, |L_Y| < %.1f, V_GSR < 0' % (LXT, LYT), tpr=rate(m, c23 & good),
                   n_c23=int(np.sum(m & c23 & good)), fpr=rate(m, control), n_ctrl=int(np.sum(m & control)),
                   n_sky=int(np.sum(m & T['sky_ok'] & good))))
    print('tuned L_X cut: L_X < %.1f, |L_Y| < %.1f, V_GSR < 0 -> C23 %d, ctrl %.2f%%, n_sky %d' % (
        LXT, LYT, ev[-1]['n_c23'], 100 * ev[-1]['fpr'], ev[-1]['n_sky']))

    # adopted kinematic test
    T['kin_pole'] = th < 40
    T['kin_orbit'] = (f(T, 'f_bound') > 0.1) | (f(T, 'hdr_kin') > 0.1)
    T['kin_ok'] = T['kin_pole'] & T['kin_orbit'] & (vg < 50)
    # strong: orbit actually LMC-bound and the pole reasonably constrained
    T['kin_strong'] = T['kin_pole'] & (f(T, 'theta_pole_84') < 60) & (f(T, 'f_bound') > 0.1) & (vg < 50)
    T['kin_c23'] = meth['C23 effective (+ L_Y < 2.5, V_GSR < 0)']

    # ---- distance gradient: sky + strong-kinematics stars (distance is not a selection criterion, although
    # f_bound depends on it). The looser kinematic tier admits a 40-60 kpc group at L_MS ~ -50 (Pisces Plume
    # region) that is not LMC-bound; it is kept out of the fit and reported separately.
    # anchors: the purest kinematic combination (no off-stream control star passes it), away from the LMC
    # periphery, plus the C23 members
    anchor = T['sky_ok'] & good & (np.asarray(T['qual']) == 1) & (f(T, 'L_MS') < -25) & (th < 40) & \
        (f(T, 'f_bound') > 0.2) & (f(T, 'hdr_kin') > 0.05)
    T['anchor'] = anchor
    base = anchor | c23
    de = 0.5 * (f(T, 'Dist_U_lerr') + f(T, 'Dist_U_uerr'))
    dbg = f(T, 'Dist_U')[T['sky_ok'] & good & ~T['kin_ok']]
    G = fit_gradient(f(T, 'L_MS')[base], f(T, 'Dist_U')[base], de[base], dbg)
    print('\ndistance gradient (%d anchors + C23 members): d = %.1f +- %.1f + (%.2f +- %.2f)(L_MS + 50) kpc, intrinsic %.1f '
          '+- %.1f kpc, outlier fraction %.2f' % (G['n'], G['a'], G['a_err'], G['b'], G['b_err'], G['s'], G['s_err'],
                                                  G['fout']))
    dpred = G['a'] + G['b'] * (f(T, 'L_MS') - L0)
    T['d_resid_sig'] = (f(T, 'Dist_U') - dpred) / np.sqrt(G['s'] ** 2 + de ** 2)
    T['dist_ok'] = np.abs(f(T, 'd_resid_sig')) < 2
    grads = {'all': G}
    for nm, msk in [('metal-rich', f(T, 'FeH_s5') > -1.5), ('metal-poor', f(T, 'FeH_s5') <= -1.5),
                    ('C23 members', c23), ('anchors only', anchor)]:
        s = msk if nm in ['C23 members', 'anchors only'] else base & msk
        if s.sum() >= 5:
            grads[nm] = fit_gradient(f(T, 'L_MS')[s], f(T, 'Dist_U')[s], de[s], dbg, nboot=200)
            g = grads[nm]
            print('  %-12s n=%3d: b = %.2f +- %.2f kpc/deg, d(-50) = %.1f +- %.1f, s = %.1f' % (
                nm, g['n'], g['b'], g['b_err'], g['a'], g['a_err'], g['s']))

    # ---- chemistry (relative to each survey's own halo sequence)
    refs = chem_refs()
    T['d_aFe'], T['z_aFe'] = chem_delta(T, refs)
    informative = f(T, 'FeH') > FEH_KNEE
    T['chem_informative'] = informative
    T['chem_ok'] = ~informative | (f(T, 'z_aFe') < 1.0)
    T['chem_support'] = informative & (f(T, 'z_aFe') < -1.0)
    print('\nchemistry: halo [a/Fe] at [Fe/H] -1.0: SDSS-V %.3f, MagE %.3f; magcloud V0.35 %.3f (not used)' % tuple(
        np.interp(-1.0, *refs[k][:2]) for k in ['SDSSV', 'MagE', 'clouds_v035']))
    print('  C23 d[a/Fe] (informative): %s' % np.round(f(T, 'd_aFe')[c23 & informative], 3))

    # ---- classes
    axes = np.column_stack([T['sky_ok'], T['kin_ok'], T['dist_ok'], T['chem_ok']]).astype(int)
    T['n_axes'] = axes.sum(1)
    q = (np.asarray(T['qual']) == 1) & (f(T, 'SNR') > 3)
    T['gold'] = (T['n_axes'] == 4) & T['kin_strong'] & good & q
    # silver: LMC-bound kinematics with one other axis failing, or plausible (unbound) kinematics with every other
    # axis passing and chemistry actively supporting
    T['silver'] = ~T['gold'] & good & q & T['sky_ok'] & ((T['kin_strong'] & (T['n_axes'] >= 3)) |
                                                         (T['kin_ok'] & (T['n_axes'] == 4) & T['chem_support']))
    T['bronze'] = ~T['gold'] & ~T['silver'] & good & q & T['kin_ok'] & T['sky_ok'] & T['dist_ok']
    # Cloud periphery stars with LMC-bound kinematics (not stream; listed separately)
    T['periphery_bound'] = T['periphery'] & T['kin_strong'] & good & q
    # Leading Arm side: same kinematic test (the mock has leading debris too)
    T['leading_cand'] = T['leading_region'] & ~T['periphery'] & T['kin_strong'] & good & q
    print('Leading-side candidates (L_MS > 10, mock/H I sky region, LMC-bound kinematics): %d %s' % (
        T['leading_cand'].sum(), list(T['name'][T['leading_cand']])))
    # plausible kinematics (pole + mock) but never LMC-bound: dominated by a 40-60 kpc group near L_MS -50
    T['near_group'] = T['sky_ok'] & T['kin_ok'] & ~T['kin_strong'] & good
    print('kinematically plausible but unbound: %d stars, d %s, L_MS %s, B_MS %s' % (
        T['near_group'].sum(), np.round(np.percentile(f(T, 'Dist_U')[T['near_group']], [10, 50, 90])),
        np.round(np.percentile(f(T, 'L_MS')[T['near_group']], [10, 50, 90])),
        np.round(np.percentile(f(T, 'B_MS')[T['near_group']], [10, 50, 90]))))
    T['orphan_like'] = orph & ~sat
    # within 6 sigma of Orphan-Chenab in every quantity (but not the strict 3 sigma match): membership ambiguous
    T['orphan_ambig'] = ~orph & (f(T, 'oc_zmax') < 6) & (f(T, 'oc_phi1') > -95) & (f(T, 'oc_phi1') < 145)
    print('periphery (within 25 deg of the LMC / 12 deg of the SMC) with LMC-bound kinematics: %d' %
          T['periphery_bound'].sum())
    print('\ngold %d (C23 %d), silver %d (C23 %d), bronze %d; gold+silver by survey: MagE %d, SDSS-V %d' % (
        T['gold'].sum(), np.sum(T['gold'] & c23), T['silver'].sum(), np.sum(T['silver'] & c23), T['bronze'].sum(),
        np.sum((T['gold'] | T['silver']) & mage), np.sum((T['gold'] | T['silver']) & ~mage)))
    for c in ['sky_ok', 'kin_ok', 'kin_strong', 'dist_ok', 'chem_ok']:
        print('  C23 members passing %-8s %d/13' % (c, np.sum(T[c] & c23)))

    # C23: the metal-rich stars follow the H I, the metal-poor ones sit ~20 deg off it. Test on gold + silver.
    gs = T['gold'] | T['silver']
    for lab, msk in [('[Fe/H] > -1.5', gs & (f(T, 'FeH') > -1.5)), ('[Fe/H] < -1.5', gs & (f(T, 'FeH') <= -1.5))]:
        print('gold+silver %s: n=%d, median |B_MS| %.1f deg, median H I distance %.1f deg, median d %.0f kpc' % (
            lab, msk.sum(), np.median(np.abs(f(T, 'B_MS')[msk])), np.median(f(T, 'hi_dist')[msk]),
            np.median(f(T, 'Dist_U')[msk])))
    keep = T['gold'] | T['silver'] | T['bronze'] | c23 | (T['kin_ok'] & T['sky_ok']) | T['orphan_like']
    cols = ['name', 'survey', 'Dist_U', 'FeH', 'd_aFe', 'L_MS', 'B_MS', 'V_gsr', 'theta_pole', 'f_bound', 'hdr_kin',
            'hdr_sky', 'hi_dist', 'd_resid_sig']
    for lab, msk in [('GOLD', T['gold']), ('C23 not gold', c23 & ~T['gold'])]:
        print('\n' + lab)
        for r in T[msk]:
            print('  %-11s %-6s d %5.1f FeH %5.2f dA %+.2f L %4.0f B %4.0f Vg %5.0f th %3.0f fb %.2f hk %.2f hs %.2f '
                  'HI %4.1f dz %+.1f %s%s%s%s %s' % (*[r[c] for c in cols], 'S' if r['sky_ok'] else '-',
                                                    'K' if r['kin_strong'] else ('k' if r['kin_ok'] else '-'),
                                                    'D' if r['dist_ok'] else '-', 'C' if r['chem_ok'] else '-',
                                                    'O-C?' if r['orphan_ambig'] else ''))
    T.meta.update(dict(GRAD_A=G['a'], GRAD_B=G['b'], GRAD_S=G['s'], LXT=LXT, LYT=LYT))
    T.write(OUT + 'mss2_scored.fits', overwrite=True)
    T[keep].write(OUT + 'mss2_members.fits', overwrite=True)
    json.dump(dict(methods=ev, gradients={k: {kk: float(vv) for kk, vv in v.items()} for k, v in grads.items()},
                   n_parent=len(T), n_control=int(control.sum()), tuned_lx=[float(LXT), float(LYT)]),
              open(OUT + 'mss2_summary.json', 'w'), indent=1)
    print('wrote', OUT)


if __name__ == '__main__':
    main()
