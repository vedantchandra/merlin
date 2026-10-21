"""
Parent sample for the MSS re-analysis: MagE V0.10 (uniform-age-prior columns) + SDSS-V krieg V0.40 (distances x
U_SCALE, see 99_mss_sdss5.py), every clean star with d_U > D_MIN, one row per Gaia source (MagE kept for stars in
both; the SDSS-V values are stored as s5_*).

Per star, Monte Carlo over distance (split normal), proper motions (with their correlation) and RV gives
  - r_gal, L = (L_X, L_Y, L_Z) [1e3 kpc km/s], |L|
  - the orbital pole and its angle to the LMC's orbital pole (theta_pole, with 16/84 percentiles)
  - V_GSR and the reflex-corrected proper motions in Magellanic Stream coordinates (pmL, pmB) [mas/yr]
plus satellite membership (99_mss_sdss5.SATELLITES) and the Orphan-Chenab match (99_mss_orbits.orphan_match).

    python 99_mss2_sample.py [--dmin 40] [--ndraw 500]
Output: <datadir>/plots/mss2/mss2_parent.fits
"""
import argparse
import importlib.util
import os

import numpy as np
import astropy.units as u
import astropy.coordinates as coord
from astropy.table import Table, vstack


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(os.path.dirname(os.path.abspath(__file__)), fn))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


msd = _load('msd', '99_mss_sdss5.py')
msso, mssc = msd.msso, msd.mssc
OUT = mssc.DATADIR + 'plots/mss2/'


def f(t, c):
    return np.asarray(t[c], float)


def load_mage(dmin):
    t = Table.read(mssc.DATADIR + 'catalogs/mage_rcat_%s_MSG.fits' % msd.MAGE_VER)
    for c in ['name', 'tdb_selection']:
        t[c] = [mssc.s(x) for x in t[c]]
    t = t[(t['MS_STATUS'] == 0) & (t['dup'] != 2) & np.isfinite(f(t, 'Dist_U')) & np.isfinite(f(t, 'Vrad'))]
    t = t[f(t, 'Dist_U') > dmin]
    o = Table()
    o['name'], o['survey'], o['GAIAEDR3_ID'] = t['name'], 'MagE', t['GAIAEDR3_ID']
    o['ra'], o['dec'] = f(t, 'GAIAEDR3_RA'), f(t, 'GAIAEDR3_DEC')
    for a, b in [('pmra', 'GAIAEDR3_PMRA'), ('pmdec', 'GAIAEDR3_PMDEC'), ('pmra_err', 'GAIAEDR3_PMRA_ERROR'),
                 ('pmdec_err', 'GAIAEDR3_PMDEC_ERROR'), ('pm_corr', 'GAIAEDR3_PMRA_PMDEC_CORR'), ('Vrad', 'Vrad'),
                 ('Vrad_err', 'Vrad_err'), ('Dist_U', 'Dist_U'), ('Dist_U_lerr', 'Dist_U_lerr'),
                 ('Dist_U_uerr', 'Dist_U_uerr'), ('FeH', 'FeH_U'), ('aFe', 'aFe_U'), ('logg', 'logg_U'),
                 ('Teff', 'Teff_U'), ('SNR', 'spec_snr')]:
        o[a] = f(t, b)
    o['FeH_err'] = 0.5 * (f(t, 'FeH_U_lerr') + f(t, 'FeH_U_uerr'))
    o['aFe_err'] = 0.5 * (f(t, 'aFe_U_lerr') + f(t, 'aFe_U_uerr'))
    o['selection'] = t['tdb_selection']
    # quality: posterior not collapsed (bit 16). Bit 8 (high chi^2) is kept as a column but not cut: like krieg's
    # redchi at high S/N it mostly flags model systematics in bright stars (it flags C23 member j2357m3614, S/N 16)
    o['qual'] = ((np.asarray(t['FLAG']) & 16) == 0).astype(int)
    o['mage_flag'] = np.asarray(t['FLAG'])
    return o


def load_sdss5(dmin, scale):
    t = Table.read(msd.SDSS5_RCAT)
    t = t[(t['FLAG'] == 0) & np.isfinite(f(t, 'Vrad')) & (f(t, 'Dist') * scale > dmin)]
    o = Table()
    o['name'] = [msd.jname(r, d) for r, d in zip(f(t, 'GAIAEDR3_RA'), f(t, 'GAIAEDR3_DEC'))]
    o['survey'], o['GAIAEDR3_ID'] = 'SDSS-V', t['GAIAEDR3_ID']
    o['ra'], o['dec'] = f(t, 'GAIAEDR3_RA'), f(t, 'GAIAEDR3_DEC')
    for a, b in [('pmra', 'GAIAEDR3_PMRA'), ('pmdec', 'GAIAEDR3_PMDEC'), ('pmra_err', 'GAIAEDR3_PMRA_ERROR'),
                 ('pmdec_err', 'GAIAEDR3_PMDEC_ERROR'), ('pm_corr', 'GAIAEDR3_PMRA_PMDEC_CORR'), ('Vrad', 'Vrad'),
                 ('Vrad_err', 'Vrad_err'), ('FeH', 'FeH'), ('FeH_err', 'FeH_err'), ('aFe', 'aFe'),
                 ('aFe_err', 'aFe_err'), ('logg', 'logg'), ('Teff', 'Teff'), ('SNR', 'SNR')]:
        o[a] = f(t, b)
    for a, b in [('Dist_U', 'Dist'), ('Dist_U_lerr', 'Dist_lerr'), ('Dist_U_uerr', 'Dist_uerr')]:
        o[a] = scale * f(t, b)
    o['selection'] = [x.strip() for x in t['FIRSTCARTON']]
    o['qual'] = np.ones(len(o), int)
    o['mage_flag'] = np.full(len(o), -1)
    return o


def lmc_pole():
    out = {}
    for k, (ra, dec, d, pmra, pmdec, vr) in mssc.CLOUDS.items():
        _, L = mssc.angmom(np.array([ra]), np.array([dec]), np.array([d]), np.array([pmra]), np.array([pmdec]),
                           np.array([vr]))
        out[k] = L[:, 0]
    return out


def mc(t, ndraw, CL, chunk=400):
    """Monte Carlo derived quantities for every row of t."""
    import gala.coordinates as gc
    n = len(t)
    res = {k: np.full(n, np.nan) for k in
           ['rgal', 'rgal_err', 'LX', 'LX_err', 'LY', 'LY_err', 'LZ', 'LZ_err', 'Ltot', 'Ltot_err', 'theta_pole',
            'theta_pole_16', 'theta_pole_84', 'theta_pole_smc', 'V_gsr', 'V_gsr_err', 'pmL', 'pmL_err', 'pmB',
            'pmB_err', 'pole_l', 'pole_b']}
    nl = CL['LMC'] / np.linalg.norm(CL['LMC'])
    ns = CL['SMC'] / np.linalg.norm(CL['SMC'])
    rng = np.random.default_rng(7)
    for i0 in range(0, n, chunk):
        s = t[i0:i0 + chunk]
        m = len(s)
        z = rng.normal(size=(m, ndraw))
        d0, lo, hi = f(s, 'Dist_U')[:, None], f(s, 'Dist_U_lerr')[:, None], f(s, 'Dist_U_uerr')[:, None]
        d = np.clip(np.where(z < 0, d0 + z * lo, d0 + z * hi), 1.0, None)
        sa, sd = f(s, 'pmra_err')[:, None], f(s, 'pmdec_err')[:, None]
        rho = np.nan_to_num(f(s, 'pm_corr'))[:, None]
        z1, z2 = rng.normal(size=(m, ndraw)), rng.normal(size=(m, ndraw))
        pmra = f(s, 'pmra')[:, None] + sa * z1
        pmdec = f(s, 'pmdec')[:, None] + sd * (rho * z1 + np.sqrt(1 - rho ** 2) * z2)
        vr = f(s, 'Vrad')[:, None] + f(s, 'Vrad_err')[:, None] * rng.normal(size=(m, ndraw))
        ra = np.repeat(f(s, 'ra')[:, None], ndraw, 1)
        dec = np.repeat(f(s, 'dec')[:, None], ndraw, 1)
        c = coord.SkyCoord(ra=ra.ravel() * u.deg, dec=dec.ravel() * u.deg, distance=d.ravel() * u.kpc,
                           pm_ra_cosdec=pmra.ravel() * u.mas / u.yr, pm_dec=pmdec.ravel() * u.mas / u.yr,
                           radial_velocity=vr.ravel() * u.km / u.s)
        g = c.transform_to(mssc.GALCEN)
        x = np.array([g.x.to(u.kpc).value, g.y.to(u.kpc).value, g.z.to(u.kpc).value]).T
        v = np.array([g.v_x.to(u.km / u.s).value, g.v_y.to(u.km / u.s).value, g.v_z.to(u.km / u.s).value]).T
        L = np.cross(x, v) / 1e3
        mso = _mock().obs_from_galcen(g)
        R = lambda a: a.reshape(m, ndraw)
        rg = R(np.linalg.norm(x, axis=1))
        Lm = [R(L[:, k]) for k in range(3)]
        Lt = R(np.linalg.norm(L, axis=1))
        Lu = L / np.linalg.norm(L, axis=1)[:, None]
        th = R(np.degrees(np.arccos(np.clip(Lu @ nl, -1, 1))))
        ths = R(np.degrees(np.arccos(np.clip(Lu @ ns, -1, 1))))
        sl = slice(i0, i0 + m)
        res['rgal'][sl], res['rgal_err'][sl] = np.median(rg, 1), np.std(rg, 1)
        for k, nm in enumerate('XYZ'):
            res['L' + nm][sl], res['L' + nm + '_err'][sl] = np.median(Lm[k], 1), np.std(Lm[k], 1)
        res['Ltot'][sl], res['Ltot_err'][sl] = np.median(Lt, 1), np.std(Lt, 1)
        res['theta_pole'][sl] = np.median(th, 1)
        res['theta_pole_16'][sl], res['theta_pole_84'][sl] = np.percentile(th, 16, 1), np.percentile(th, 84, 1)
        res['theta_pole_smc'][sl] = np.median(ths, 1)
        # mean pole direction (Galactocentric, as l/b of the L vector)
        Lmean = np.stack([np.median(Lm[k], 1) for k in range(3)], 1)
        res['pole_l'][sl] = np.degrees(np.arctan2(Lmean[:, 1], Lmean[:, 0])) % 360
        res['pole_b'][sl] = np.degrees(np.arcsin(Lmean[:, 2] / np.linalg.norm(Lmean, axis=1)))
        for k in ['V_gsr', 'pmL', 'pmB']:
            # robust error: a long low-distance tail sends a few draws close to the Sun, where the reflex
            # correction (and so a standard deviation) blows up
            a = R(np.asarray(mso[k]))
            p16, p50, p84 = np.percentile(a, [16, 50, 84], axis=1)
            res[k][sl], res[k + '_err'][sl] = p50, 0.5 * (p84 - p16)
        print('  mc %d/%d' % (i0 + m, n), flush=True)
    return res


_MOCK = None


def _mock():
    global _MOCK
    if _MOCK is None:
        _MOCK = _load('mss2mock', '99_mss2_mock.py')
    return _MOCK


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--dmin', type=float, default=40.0)
    p.add_argument('--ndraw', type=int, default=500)
    a = p.parse_args()
    os.makedirs(OUT, exist_ok=True)
    scale, _, _ = msd.u_scale()
    M = load_mage(a.dmin)
    M = M[np.argsort(-np.nan_to_num(f(M, 'SNR'), nan=-1))]
    _, first = np.unique(np.asarray(M['GAIAEDR3_ID']), return_index=True)
    M = M[np.sort(first)]
    S = load_sdss5(a.dmin, scale)
    both = np.isin(S['GAIAEDR3_ID'], M['GAIAEDR3_ID'])
    s5 = S[both]
    T = vstack([M, S[~both]])
    lut = {g: i for i, g in enumerate(s5['GAIAEDR3_ID'])}
    for c in ['Dist_U', 'FeH', 'aFe', 'Vrad']:
        T['s5_' + c] = [s5[c][lut[g]] if g in lut else np.nan for g in T['GAIAEDR3_ID']]
    T['in_both'] = np.isin(T['GAIAEDR3_ID'], s5['GAIAEDR3_ID'])
    print('parent: %d MagE + %d SDSS-V-only = %d stars with d_U > %.0f kpc (%d in both); U_SCALE %.3f' % (
        len(M), (~both).sum(), len(T), a.dmin, both.sum(), scale))
    T['L_MS'], T['B_MS'] = mssc.lms(f(T, 'ra'), f(T, 'dec'))
    T['c23'] = np.isin(T['GAIAEDR3_ID'], mssc.C23_IDS)
    T['satellite'] = msd.satellite(f(T, 'ra'), f(T, 'dec'))
    CL = lmc_pole()
    R = mc(T, a.ndraw, CL)
    for k, v in R.items():
        T[k] = v
    # Orphan-Chenab (needs the 99_mss_candidates column names)
    tmp = Table({'GAIAEDR3_RA': T['ra'], 'GAIAEDR3_DEC': T['dec'], 'Dist_U': T['Dist_U'],
                 'Dist_U_lerr': T['Dist_U_lerr'], 'Dist_U_uerr': T['Dist_U_uerr'], 'GAIAEDR3_PMRA': T['pmra'],
                 'GAIAEDR3_PMDEC': T['pmdec'], 'GAIAEDR3_PMRA_ERROR': T['pmra_err'],
                 'GAIAEDR3_PMDEC_ERROR': T['pmdec_err'], 'Vrad': T['Vrad'], 'V_gsr': T['V_gsr']})
    OC = msso.orphan_match(tmp, msso.OrphanTrack())
    T['oc_zmax'], T['orphan'] = OC['oc_zmax'], np.asarray(OC['oc_consistent'], bool)
    T['oc_phi1'] = OC['phi1']
    T.meta['U_SCALE'] = scale
    for k in CL:
        T.meta['L_' + k] = ','.join('%.3f' % x for x in CL[k])
    T.write(OUT + 'mss2_parent.fits', overwrite=True)
    print('C23 members: %d; theta_pole of members: %s' % (T['c23'].sum(), np.round(np.sort(T['theta_pole'][T['c23']]))))
    print('wrote', OUT + 'mss2_parent.fits')


if __name__ == '__main__':
    main()
