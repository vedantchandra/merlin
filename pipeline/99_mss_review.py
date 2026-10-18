"""
Review the 13 Magellanic Stellar Stream (MSS) members of Chandra et al. 2023 (ApJ 956, 110; arXiv:2306.15719)
against the current MINESweeper catalogs.

For each member it compares the published Table 1 ([Fe/H], [a/Fe], distance) with V0.08 and V0.09, recomputes
r_gal, L_X and L_MS, and re-applies the C23 kinematic selection (L_X < -8.5e3 kpc km/s within 1 sigma, L_MS < -15 deg)
to the whole catalog, so new or lost candidates show up.

    python 99_mss_review.py [--new V0.09] [--old V0.08] [--outdir <datadir>/plots/mss]
"""
import argparse
import os
import warnings

import numpy as np
import astropy.units as u
import astropy.coordinates as coord
from astropy.table import Table
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
import gala.coordinates as gc

DATADIR = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'

# Chandra+23 Table 1: Gaia EDR3 ID, [Fe/H], err, [a/Fe], err, distance, err (kpc), f_bound,LMC
C23 = [
    (6611869850296545024, -2.45, 0.05, 0.25, 0.09, 64, 5, 0.11),
    (6619464348908375808, -2.25, 0.04, 0.40, 0.06, 80, 6, 0.01),
    (6465479360347429888, -1.99, 0.05, 0.28, 0.05, 71, 6, 0.80),
    (6568195388720305280, -1.87, 0.05, 0.17, 0.06, 72, 6, 0.40),
    (6544712569129986944, -1.84, 0.06, 0.37, 0.06, 70, 6, 0.59),
    (6477086664083654528, -1.73, 0.04, 0.15, 0.05, 71, 7, 0.49),
    (2633051523542392320, -1.20, 0.02, 0.12, 0.02, 107, 5, 0.09),
    (2601407505880573696, -1.19, 0.03, 0.12, 0.02, 105, 6, 0.01),
    (6495806880338282496, -0.80, 0.02, 0.05, 0.01, 80, 3, 0.16),
    (2392166457384504320, -0.71, 0.03, 0.06, 0.02, 113, 6, 0.33),
    (2311053770911989504, -0.64, 0.01, 0.15, 0.01, 79, 1, 0.83),
    (2661637550258741376, -0.64, 0.03, 0.07, 0.01, 84, 7, 0.23),
    (6499025043497382272, -0.51, 0.04, 0.14, 0.02, 61, 8, 0.03),
]
LX_CUT = -8.5  # 1e3 kpc km/s
LMS_CUT = -15.0  # deg

# same frame as phaseafy.py (and C23)
GALCEN = coord.Galactocentric(galcen_distance=8.122 * u.kpc, galcen_v_sun=(12.9, 245.6, 7.78) * u.km / u.s,
                              z_sun=20.8 * u.pc)


def s(x):
    return x.decode() if isinstance(x, bytes) else str(x)


def kinematics(ra, dec, dist, dist_err, pmra, pmdec, pmra_err, pmdec_err, vrad, vrad_err, n=2000, seed=0):
    """Monte Carlo r_gal and L_X (1e3 kpc km/s) for one star; Gaussian distance errors, truncated at 1 kpc."""
    rng = np.random.default_rng(seed)
    d = np.clip(rng.normal(dist, dist_err, n), 1, None)
    c = coord.SkyCoord(ra=np.full(n, ra) * u.deg, dec=np.full(n, dec) * u.deg, distance=d * u.kpc,
                       pm_ra_cosdec=rng.normal(pmra, pmra_err, n) * u.mas / u.yr,
                       pm_dec=rng.normal(pmdec, pmdec_err, n) * u.mas / u.yr,
                       radial_velocity=rng.normal(vrad, vrad_err, n) * u.km / u.s)
    g = c.transform_to(GALCEN)
    x = np.array([g.x.to(u.kpc).value, g.y.to(u.kpc).value, g.z.to(u.kpc).value])
    v = np.array([g.v_x.to(u.km / u.s).value, g.v_y.to(u.km / u.s).value, g.v_z.to(u.km / u.s).value])
    rgal = np.sqrt((x ** 2).sum(0))
    lx = (x[1] * v[2] - x[2] * v[1]) / 1e3
    return np.median(rgal), np.std(rgal), np.median(lx), np.std(lx)


def lms(ra, dec):
    c = coord.SkyCoord(ra=np.atleast_1d(ra) * u.deg, dec=np.atleast_1d(dec) * u.deg)
    m = c.transform_to(gc.MagellanicStreamNidever08())
    return m.L.wrap_at(180 * u.deg).deg, m.B.deg


def best_row(r, gid):
    """Highest-S/N good row of a catalog for a Gaia ID (or None)."""
    m = np.where(r['GAIAEDR3_ID'] == gid)[0]
    if len(m) == 0:
        return None
    snr = np.nan_to_num(np.array(r['spec_snr'][m], dtype=float), nan=-1)
    return r[m[np.argmax(snr)]]


def phase(row):
    if row is None or 'pw_RGB' not in row.colnames:
        return '-'
    k = ['MS', 'RGB', 'CHeB', 'AGB']
    w = np.nan_to_num([row['pw_' + p] for p in k], nan=-1)
    if np.max(w) < 0:
        return '-'
    return '%s %.2f' % (k[int(np.argmax(w))], np.max(w))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--new', default='V0.09')
    p.add_argument('--old', default='V0.08')
    p.add_argument('--outdir', default=DATADIR + 'plots/mss/')
    args = p.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    acat = Table.read(DATADIR + 'catalogs/mage_acat.fits')
    new = Table.read(DATADIR + 'catalogs/mage_rcat_%s_MSG.fits' % args.new)
    old = Table.read(DATADIR + 'catalogs/mage_rcat_%s_MSG.fits' % args.old)

    rows = []
    for gid, feh, feh_e, afe, afe_e, d, d_e, fb in C23:
        a = acat[np.where(acat['GAIAEDR3_ID'] == gid)[0][0]]
        n, o = best_row(new, gid), best_row(old, gid)
        if n is None:
            print('WARNING: %i not in %s rcat' % (gid, args.new))
            continue
        ra, dec = float(a['GAIAEDR3_RA']), float(a['GAIAEDR3_DEC'])
        astro = (float(a['GAIAEDR3_PMRA']), float(a['GAIAEDR3_PMDEC']),
                 float(a['GAIAEDR3_PMRA_ERROR']), float(a['GAIAEDR3_PMDEC_ERROR']))
        # the published kinematics use the published distance with the (stable) MINESweeper RV
        vr, vr_e = float(n['Vrad']), float(n['Vrad_err'])
        kp = kinematics(ra, dec, d, d_e, *astro[:2], *astro[2:], vr, vr_e)
        kn = kinematics(ra, dec, float(n['Dist']), float(n['Dist_err']), *astro[:2], *astro[2:], vr, vr_e)
        ko = kinematics(ra, dec, float(o['Dist']), float(o['Dist_err']), *astro[:2], *astro[2:],
                        float(o['Vrad']), float(o['Vrad_err'])) if o is not None else (np.nan,) * 4
        L, B = lms(ra, dec)
        rows.append(dict(
            name=s(a['name']), gid=gid, L_MS=L[0], B_MS=B[0], fbound=fb,
            d_pub=d, d_pub_err=d_e, feh_pub=feh, feh_pub_err=feh_e, afe_pub=afe, afe_pub_err=afe_e,
            d_old=float(o['Dist']) if o is not None else np.nan, feh_old=float(o['FeH']) if o is not None else np.nan,
            d_new=float(n['Dist']), d_new_err=float(n['Dist_err']),
            feh_new=float(n['FeH']), feh_new_err=float(n['FeH_err']),
            afe_new=float(n['aFe']), afe_new_err=float(n['aFe_err']),
            teff_old=float(o['Teff']) if o is not None else np.nan, teff_new=float(n['Teff']),
            logg_old=float(o['logg']) if o is not None else np.nan, logg_new=float(n['logg']),
            vrad_new=vr, snr=float(n['spec_snr']), flag=int(n['FLAG']), status=int(n['MS_STATUS']),
            phase_old=phase(o), phase_new=phase(n),
            rgal_pub=kp[0], rgal_pub_err=kp[1], lx_pub=kp[2], lx_pub_err=kp[3],
            rgal_old=ko[0], lx_old=ko[2],
            rgal_new=kn[0], rgal_new_err=kn[1], lx_new=kn[2], lx_new_err=kn[3]))
    T = Table(rows)
    T['sel_new'] = (T['lx_new'] - T['lx_new_err'] < LX_CUT) & (T['L_MS'] < LMS_CUT)
    T.write(args.outdir + 'mss_c23_review_%s.fits' % args.new, overwrite=True)

    # ---- printed summary
    print('%-11s %5s %4s | %5s %5s %5s (%5s) | %5s %5s %5s | %4s %4s | %5s %5s | %-9s %-9s | %3s %2s %s'
          % ('name', 'L_MS', 'S/N', 'Dpub', 'Dold', 'Dnew', 'err', 'Fpub', 'Fold', 'Fnew', 'apub', 'anew',
             'Lxpub', 'Lxnew', 'ph_old', 'ph_new', 'FLG', 'st', 'sel'))
    for t in T:
        print('%-11s %5.0f %4.0f | %5.0f %5.0f %5.0f (%5.1f) | %5.2f %5.2f %5.2f | %4.2f %4.2f | %5.1f %5.1f | '
              '%-9s %-9s | %3i %2i %s' % (t['name'], t['L_MS'], t['snr'], t['d_pub'], t['d_old'], t['d_new'],
                                          t['d_new_err'], t['feh_pub'], t['feh_old'], t['feh_new'], t['afe_pub'],
                                          t['afe_new'], t['lx_pub'], t['lx_new'], t['phase_old'], t['phase_new'],
                                          t['flag'], t['status'], 'Y' if t['sel_new'] else 'n'))
    rd = T['d_new'] / T['d_pub']
    print('\nD_new/D_pub: median %.3f, range %.2f-%.2f; D_new/D_old median %.3f'
          % (np.median(rd), rd.min(), rd.max(), np.nanmedian(T['d_new'] / T['d_old'])))
    print('dist change in published sigma: median |dD|/sig_pub %.2f'
          % np.median(np.abs(T['d_new'] - T['d_pub']) / T['d_pub_err']))
    print('d[Fe/H] new-pub: median %+.3f, max |.| %.2f; d[a/Fe] median %+.3f, max |.| %.2f'
          % (np.median(T['feh_new'] - T['feh_pub']), np.max(np.abs(T['feh_new'] - T['feh_pub'])),
             np.median(T['afe_new'] - T['afe_pub']), np.max(np.abs(T['afe_new'] - T['afe_pub']))))
    print('r_gal new: %.0f-%.0f kpc (published %.0f-%.0f)' % (T['rgal_new'].min(), T['rgal_new'].max(),
                                                             T['rgal_pub'].min(), T['rgal_pub'].max()))
    print('still pass C23 L_X/L_MS selection: %i/%i' % (T['sel_new'].sum(), len(T)))

    # ---- C23 selection applied to the whole new catalog (stars beyond 50 kpc, good fits)
    good = (new['MS_STATUS'] == 0) & ((new['FLAG'] & 1) == 0) & (new['Dist'] > 50)
    Lall, _ = lms(np.array(new['RA']), np.array(new['DEC']))
    lxall = np.array(new['Lx'], dtype=float) / 1e3
    lxe = np.array(new['Lx_err'], dtype=float) / 1e3
    # point-estimate L_X cut; C23 also applied L_Y/L_Z cuts (Fig. 2) whose boundaries are not given in the text, so
    # these are candidates for a closer look, not members
    cand = good & (lxall < LX_CUT) & (Lall < LMS_CUT)
    _, first = np.unique(np.array(new['GAIAEDR3_ID']), return_index=True)
    once = np.zeros(len(new), bool)
    once[first] = True
    cand &= once
    extra = cand & ~np.isin(new['GAIAEDR3_ID'], T['gid'])
    print('%s unique stars beyond 50 kpc with good fits: %i; pass L_X < %.1f and L_MS < %.0f: %i, not in C23: %i'
          % (args.new, (good & once).sum(), LX_CUT, LMS_CUT, cand.sum(), extra.sum()))
    for r_ in new[extra]:
        print('   new candidate %-11s %s D=%.0f [Fe/H]=%.2f Lx=%.1f L_MS=%.0f' % (
            s(r_['name']), s(r_['tdb_selection']), r_['Dist'], r_['FeH'], r_['Lx'] / 1e3,
            lms(r_['RA'], r_['DEC'])[0][0]))

    # ---- figure 1: L_MS vs r_gal
    fig, ax = plt.subplots(figsize=(7.5, 5))
    if good.sum():
        ax.scatter(Lall[good], np.array(new['R_gal'])[good], s=6, c='0.8', zorder=0,
                   label='all MagE, %s, $d>50$ kpc' % args.new)
        ax.scatter(Lall[extra], np.array(new['R_gal'])[extra], s=40, facecolor='none', edgecolor='k', marker='s',
                   zorder=1, label=r'not in C23, pass $L_X$ and $L_\mathrm{MS}$ cuts')
    for t in T:
        ax.plot([t['L_MS'], t['L_MS']], [t['rgal_pub'], t['rgal_new']], c='0.5', lw=1, zorder=1)
    ax.errorbar(T['L_MS'], T['rgal_pub'], T['rgal_pub_err'], fmt='o', mfc='w', mec='k', ecolor='0.6', ms=7,
                zorder=2, label='Chandra+23 (published)')
    sc = ax.scatter(T['L_MS'], T['rgal_new'], c=T['feh_new'], cmap='viridis', vmin=-2.5, vmax=-0.5, s=60,
                    edgecolor='k', zorder=3, label='%s refit' % args.new)
    ax.errorbar(T['L_MS'], T['rgal_new'], T['rgal_new_err'], fmt='none', ecolor='k', lw=1, zorder=2)
    plt.colorbar(sc, ax=ax, label='[Fe/H] (%s)' % args.new)
    ax.set_xlabel(r'$L_\mathrm{MS}$ [deg]')
    ax.set_ylabel(r'$r_\mathrm{gal}$ [kpc]')
    ax.set_xlim(-125, 0)
    ytop = max(T['rgal_new'].max() + T['rgal_new_err'].max(), T['rgal_pub'].max() + 10)
    if extra.sum():
        ytop = max(ytop, np.nanmax(np.array(new['R_gal'], float)[extra]))
    ax.set_ylim(40, 1.08 * ytop)
    ax.axvline(LMS_CUT, ls=':', c='0.5')
    ax.legend(fontsize=8, loc='upper left')
    ax.set_title('Magellanic Stellar Stream members of Chandra+23: %s vs published' % args.new, fontsize=10)
    fig.tight_layout()
    fig.savefig(args.outdir + 'mss_lms_rgal.png', dpi=150)

    # ---- figure 2: parameter changes
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.8))
    order = np.argsort(T['feh_pub'])
    xi = np.arange(len(T))
    ax = axs[0]
    ax.errorbar(xi, (T['d_new'] / T['d_pub'])[order], (T['d_new_err'] / T['d_pub'])[order], fmt='o', c='k',
                label=args.new)
    ax.scatter(xi, (T['d_old'] / T['d_pub'])[order], marker='x', c='C1', label=args.old, zorder=3)
    ax.axhline(1, c='0.5', ls='--')
    ax.set_xticks(xi)
    ax.set_xticklabels(T['name'][order], rotation=90, fontsize=7)
    ax.set_ylabel(r'$D / D_\mathrm{C23}$')
    ax.legend(fontsize=8)
    ax = axs[1]
    ax.errorbar(T['feh_pub'], T['feh_new'] - T['feh_pub'], np.hypot(T['feh_new_err'], T['feh_pub_err']),
                fmt='o', c='k')
    ax.scatter(T['feh_pub'], T['feh_old'] - T['feh_pub'], marker='x', c='C1', zorder=3)
    ax.axhline(0, c='0.5', ls='--')
    ax.set_xlabel('[Fe/H] (C23)')
    ax.set_ylabel(r'$\Delta$[Fe/H] (refit $-$ C23)')
    ax = axs[2]
    ax.errorbar(T['feh_new'], T['afe_new'], T['afe_new_err'], fmt='o', c='k', label=args.new, zorder=3)
    ax.errorbar(T['feh_pub'], T['afe_pub'], T['afe_pub_err'], fmt='o', mfc='w', mec='0.4', ecolor='0.6',
                label='C23')
    for t in T:
        ax.plot([t['feh_pub'], t['feh_new']], [t['afe_pub'], t['afe_new']], c='0.7', lw=0.8)
    ax.set_xlabel('[Fe/H]')
    ax.set_ylabel(r'[$\alpha$/Fe]')
    ax.legend(fontsize=8)
    ax = axs[3]
    ax.errorbar(T['L_MS'], T['lx_new'], T['lx_new_err'], fmt='o', c='k', label=args.new, zorder=3)
    ax.errorbar(T['L_MS'], T['lx_pub'], T['lx_pub_err'], fmt='o', mfc='w', mec='0.4', ecolor='0.6', label='C23')
    ax.axhline(LX_CUT, c='C3', ls='--', lw=1)
    ax.axvline(LMS_CUT, c='0.5', ls=':')
    ax.set_xlabel(r'$L_\mathrm{MS}$ [deg]')
    ax.set_ylabel(r'$L_X$ [$10^3$ kpc km s$^{-1}$]')
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(args.outdir + 'mss_param_changes.png', dpi=150)
    print('wrote', args.outdir)


if __name__ == '__main__':
    main()
