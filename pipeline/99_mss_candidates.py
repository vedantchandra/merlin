"""
Magellanic Stellar Stream (MSS) candidates in the full MagE catalog, following Chandra et al. 2023 (C23; ApJ 956,
110; arXiv:2306.15719) but with the current MINESweeper fits.

Parameters come from the V0.10 fit-prior columns (uniform age prior U[4,14] Gyr: Dist_U, FeH_U, aFe_U), and the
angular momenta are recomputed from Dist_U (the rcat Lx/Ly/Lz use the default, halo-prior distances).

Selection
  stated (C23 Sec. 3.1):   L_X < -8.5e3 kpc km/s within 1 sigma, L_MS < -15 deg, d > 50 kpc
  effective (C23 excisions, which the 13 members all satisfy):
      L_Y < 2.5e3 kpc km/s  (C23 removed a star with highly positive L_Y; the Clouds have L_Y <~ 1e3)
      V_GSR < 0             (C23 removed two stars with V_GSR >~ 0; members have -176 < V_GSR < -75 km/s)
  'promising' = point-estimate L_X < -8.5 and L_MS < -15 and the effective cuts, not a C23 member.
  'other'     = passes the stated cuts but not the effective ones.
C23 also removed one star (6538374163768839424) for very large angular-momentum errors; it is listed but not cut.

    python 99_mss_candidates.py [--version V0.10] [--outdir <datadir>/plots/mss/]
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
from adjustText import adjust_text

DATADIR = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
C23_IDS = [6611869850296545024, 6619464348908375808, 6465479360347429888, 6568195388720305280, 6544712569129986944,
           6477086664083654528, 2633051523542392320, 2601407505880573696, 6495806880338282496, 2392166457384504320,
           2311053770911989504, 2661637550258741376, 6499025043497382272]
C23_EXCISED = 6538374163768839424
C23_LAST_NIGHT = '2023_02_08'     # the C23 sample = survey nights through this one (224 stars, 193 beyond 50 kpc)
LX_CUT, LMS_CUT, LY_CUT, VGSR_CUT, D_MIN = -8.5, -15.0, 2.5, 0.0, 50.0

GALCEN = coord.Galactocentric(galcen_distance=8.122 * u.kpc, galcen_v_sun=(12.9, 245.6, 7.78) * u.km / u.s,
                              z_sun=20.8 * u.pc)
# present-day Clouds (LMC: Kallivayalil+13 / Pietrzynski+19; SMC: Zivick+18 / Graczyk+20), for reference markers
CLOUDS = {'LMC': (80.894, -69.756, 49.59, 1.910, 0.229, 262.2), 'SMC': (13.187, -72.829, 62.44, 0.797, -1.220, 145.6)}
FEH_LIM = (-2.5, -0.3)


def s(x):
    return x.decode().strip() if isinstance(x, bytes) else str(x).strip()


def lms(ra, dec):
    m = coord.SkyCoord(ra=np.atleast_1d(ra) * u.deg, dec=np.atleast_1d(dec) * u.deg).transform_to(
        gc.MagellanicStreamNidever08())
    return m.L.wrap_at(180 * u.deg).deg, m.B.deg


def angmom(ra, dec, d, pmra, pmdec, vrad):
    """Galactocentric r and (L_X, L_Y, L_Z) [1e3 kpc km/s] for arrays of draws."""
    c = coord.SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=d * u.kpc, pm_ra_cosdec=pmra * u.mas / u.yr,
                       pm_dec=pmdec * u.mas / u.yr, radial_velocity=vrad * u.km / u.s).transform_to(GALCEN)
    x = np.array([c.x.to(u.kpc).value, c.y.to(u.kpc).value, c.z.to(u.kpc).value])
    v = np.array([c.v_x.to(u.km / u.s).value, c.v_y.to(u.km / u.s).value, c.v_z.to(u.km / u.s).value])
    return np.sqrt((x ** 2).sum(0)), np.cross(x.T, v.T).T / 1e3


def kinematics(r, n=2000):
    """Monte Carlo r_gal and L (median, std) from the U-prior distance (split normal on Dist_U_lerr/uerr),
    Gaia proper motions with their covariance and the MINESweeper RV."""
    rng = np.random.default_rng(int(r['GAIAEDR3_ID']) % 2 ** 32)
    d0, lo, hi = float(r['Dist_U']), float(r['Dist_U_lerr']), float(r['Dist_U_uerr'])
    z = rng.normal(size=n)
    d = np.clip(np.where(z < 0, d0 + z * lo, d0 + z * hi), 1.0, None)
    sa, sd = float(r['GAIAEDR3_PMRA_ERROR']), float(r['GAIAEDR3_PMDEC_ERROR'])
    rho = float(r['GAIAEDR3_PMRA_PMDEC_CORR']) if 'GAIAEDR3_PMRA_PMDEC_CORR' in r.colnames else 0.0
    rho = rho if np.isfinite(rho) else 0.0
    pm = rng.multivariate_normal([float(r['GAIAEDR3_PMRA']), float(r['GAIAEDR3_PMDEC'])],
                                 [[sa ** 2, rho * sa * sd], [rho * sa * sd, sd ** 2]], size=n)
    vr = rng.normal(float(r['Vrad']), float(r['Vrad_err']), n)
    ra, dec = np.full(n, float(r['GAIAEDR3_RA'])), np.full(n, float(r['GAIAEDR3_DEC']))
    rg, L = angmom(ra, dec, d, pm[:, 0], pm[:, 1], vr)
    out = dict(rgal=np.median(rg), rgal_err=np.std(rg))
    for k, Lk in zip('XYZ', L):
        out['L' + k], out['L' + k + '_err'] = np.median(Lk), np.std(Lk)
    return out


def load(version):
    """One row per star (highest-S/N good epoch), fitted, d_U > 50 kpc, with U-prior kinematics."""
    t = Table.read(DATADIR + 'catalogs/mage_rcat_%s_MSG.fits' % version)
    for c in ['name', 'date', 'tdb_selection']:
        t[c] = [s(x) for x in t[c]]
    good = (t['MS_STATUS'] == 0) & ((t['FLAG'] & 1) == 0) & np.isfinite(np.asarray(t['Dist_U'], float))
    t = t[good]
    t = t[np.argsort(-np.nan_to_num(np.asarray(t['spec_snr'], float), nan=-1))]
    _, first = np.unique(np.asarray(t['GAIAEDR3_ID']), return_index=True)
    nights = {}
    for g, d in zip(t['GAIAEDR3_ID'], t['date']):
        nights.setdefault(int(g), []).append(d)
    t = t[np.sort(first)]
    t = t[np.asarray(t['Dist_U'], float) > D_MIN]
    t['L_MS'], t['B_MS'] = lms(np.asarray(t['GAIAEDR3_RA'], float), np.asarray(t['GAIAEDR3_DEC'], float))
    K = [kinematics(r) for r in t]
    for k in K[0]:
        t[k + '_U'] = [x[k] for x in K]
    # survey night ordering: 'b20..' Bonaca nights sort after the main survey nights, and all are after C23's sample
    t['first_night'] = [sorted(nights[int(g)], key=lambda d: d.lstrip('b'))[0] for g in t['GAIAEDR3_ID']]
    t['in_c23_sample'] = [min(d.lstrip('b') for d in nights[int(g)]) <= C23_LAST_NIGHT for g in t['GAIAEDR3_ID']]
    t['c23'] = np.isin(t['GAIAEDR3_ID'], C23_IDS)
    lx, lxe = np.asarray(t['LX_U']), np.asarray(t['LX_err_U'])
    stated = (lx - lxe < LX_CUT) & (np.asarray(t['L_MS']) < LMS_CUT)
    effective = (np.asarray(t['LY_U']) < LY_CUT) & (np.asarray(t['V_gsr'], float) < VGSR_CUT)
    t['stated'] = stated
    t['promising'] = (lx < LX_CUT) & (np.asarray(t['L_MS']) < LMS_CUT) & effective & ~t['c23']
    t['other'] = stated & ~t['promising'] & ~t['c23']
    return t


def clouds_L():
    out = {}
    for k, (ra, dec, d, pmra, pmdec, vr) in CLOUDS.items():
        _, L = angmom(np.array([ra]), np.array([dec]), np.array([d]), np.array([pmra]), np.array([pmdec]),
                      np.array([vr]))
        out[k] = dict(L=L[:, 0], L_MS=lms(ra, dec)[0][0], B_MS=lms(ra, dec)[1][0])
    return out


# ---------------------------------------------------------------- figures
STYLE = dict(field=dict(s=10, c='0.82', lw=0, zorder=0),
             c23=dict(marker='o', s=70, edgecolor='k', linewidth=0.9, zorder=4),
             prom=dict(marker='*', s=260, edgecolor='k', linewidth=0.9, zorder=5),
             other=dict(marker='s', s=34, facecolor='none', edgecolor='0.35', linewidth=0.9, zorder=2))


def legend_handles(ax, track=None):
    cm = plt.get_cmap('viridis')(0.6)
    h = [ax.scatter([], [], **STYLE['field'], label=r'MagE, $d_U > 50$ kpc'),
         ax.scatter([], [], c=[cm], **STYLE['c23'], label='Chandra+23 member'),
         ax.scatter([], [], c=[cm], **STYLE['prom'], label='new promising candidate'),
         ax.scatter([], [], **STYLE['other'], label='passes stated cuts only')]
    if track is not None:
        h += ax.plot([], [], label='Orphan-Chenab (Koposov+23)', **TRACK_STYLE)
    return h


def label_promising(ax, t, x, y):
    """Name the promising candidates; call after the axis limits are final (adjustText works in data space)."""
    pts = t[np.asarray(t['promising'])]
    texts = [ax.text(r[x], r[y], r['name'], fontsize=7.5, color='0.15', zorder=6) for r in pts]
    adjust_text(texts, x=np.asarray(pts[x], float), y=np.asarray(pts[y], float), ax=ax, ensure_inside_axes=True,
                expand=(1.4, 1.6), arrowprops=dict(arrowstyle='-', color='0.5', lw=0.6))


def plot_points(ax, t, x, y, xe=None, ye=None):
    f = ~t['c23'] & ~t['promising'] & ~t['other']
    ax.scatter(np.asarray(t[x])[f], np.asarray(t[y])[f], **STYLE['field'])
    o = np.asarray(t['other'])
    ax.scatter(np.asarray(t[x])[o], np.asarray(t[y])[o], **STYLE['other'])
    sc = None
    for m, st in [(np.asarray(t['c23']), 'c23'), (np.asarray(t['promising']), 'prom')]:
        if xe is not None or ye is not None:
            ax.errorbar(np.asarray(t[x])[m], np.asarray(t[y])[m], xerr=None if xe is None else np.asarray(t[xe])[m],
                        yerr=None if ye is None else np.asarray(t[ye])[m], fmt='none', ecolor='0.55', lw=0.8,
                        zorder=3)
        sc = ax.scatter(np.asarray(t[x])[m], np.asarray(t[y])[m], c=np.asarray(t['FeH_U'])[m], cmap='viridis',
                        vmin=FEH_LIM[0], vmax=FEH_LIM[1], **STYLE[st])
    return sc


TRACK_STYLE = dict(c='C3', lw=2.0, alpha=0.75, zorder=1)


def plot_track(ax, track, x, y, label=None):
    """Orphan-Chenab track (dict of arrays from 99_mss_orbits.py); dotted where extrapolated."""
    if track is None:
        return
    for m, ls in [(~track['extrap'], '-'), (track['extrap'], ':')]:
        xx, yy = np.where(m, track[x], np.nan), np.where(m, track[y], np.nan)
        ax.plot(xx, yy, ls=ls, label=label if ls == '-' else None, **TRACK_STYLE)


def fig_angmom(t, CL, path, track=None):
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.2), sharey=True)
    for ax, xk, xl in [(axs[0], 'LZ_U', r'$L_Z$'), (axs[1], 'LY_U', r'$L_Y$')]:
        sc = plot_points(ax, t, xk, 'LX_U', xe=xk.replace('_U', '_err_U'), ye='LX_err_U')
        plot_track(ax, track, xk, 'LX_U', label='Orphan-Chenab (Koposov+23)')
        ax.axhline(LX_CUT, c='C3', ls='--', lw=1.2)
        for k, mk in [('LMC', 'P'), ('SMC', 'X')]:
            ax.scatter(CL[k]['L'][{'LZ_U': 2, 'LY_U': 1}[xk]], CL[k]['L'][0], marker=mk, s=150, c='C1',
                       edgecolor='k', zorder=7)
            ax.annotate(k, (CL[k]['L'][{'LZ_U': 2, 'LY_U': 1}[xk]], CL[k]['L'][0]),
                        xytext=(-30, 12) if k == 'SMC' else (12, 8), textcoords='offset points', fontsize=8,
                        color='C1', weight='bold', zorder=8)
        ax.set_xlabel(xl + r' [$10^3$ kpc km s$^{-1}$]')
        ax.set_xlim(-30, 30)
        ax.axvline(0, c='0.85', lw=0.8, zorder=-1)
    axs[1].axvline(LY_CUT, c='C0', ls='--', lw=1.2)
    axs[1].text(LY_CUT + 0.6, 22, r'$L_Y < %.1f$' % LY_CUT, color='C0', fontsize=8)
    axs[0].text(-29, LX_CUT + 1.2, r'$L_X < %.1f$ (C23)' % LX_CUT, color='C3', fontsize=8)
    axs[0].set_ylabel(r'$L_X$ [$10^3$ kpc km s$^{-1}$]')
    axs[0].set_ylim(-45, 28)
    label_promising(axs[0], t, 'LZ_U', 'LX_U')      # names on one panel only; the L_Y panel is crowded
    axs[0].legend(handles=legend_handles(axs[0], track), fontsize=8, loc='upper left', framealpha=0.9)
    axs[0].set_title(r'candidates also need $L_\mathrm{MS} < %.0f^\circ$ and $V_\mathrm{GSR} < 0$; grey = all other stars'
                     % LMS_CUT, fontsize=9)
    cb = fig.colorbar(sc, ax=axs, pad=0.01, fraction=0.03)
    cb.set_label('[Fe/H] (V0.10, U[4,14] age prior)')
    fig.suptitle('Magellanic Stellar Stream selection in angular momentum (V0.10, uniform age prior)', fontsize=11)
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def fig_sky(t, CL, path, track=None):
    fig, axs = plt.subplots(2, 1, figsize=(11, 8), sharex=True, gridspec_kw=dict(height_ratios=[1.15, 1]))
    ax = axs[0]
    sc = plot_points(ax, t, 'L_MS', 'B_MS')
    plot_track(ax, track, 'L_MS', 'B_MS', label='Orphan-Chenab (Koposov+23)')
    for k, mk in [('LMC', 'P'), ('SMC', 'X')]:
        ax.scatter(CL[k]['L_MS'], CL[k]['B_MS'], marker=mk, s=150, c='C1', edgecolor='k', zorder=7)
        ax.annotate(k, (CL[k]['L_MS'], CL[k]['B_MS']), xytext=(7, 4) if k == 'LMC' else (6, -16),
                    textcoords='offset points', fontsize=8, color='C1', weight='bold')
    ax.axvline(LMS_CUT, c='0.5', ls=':')
    ax.axhline(0, c='0.85', lw=0.8, zorder=-1)
    ax.set_ylabel(r'$B_\mathrm{MS}$ [deg]')
    ax.set_ylim(-45, 75)
    ax.set_xlim(-150, 40)
    label_promising(ax, t, 'L_MS', 'B_MS')
    ax.legend(handles=legend_handles(ax, track), fontsize=8, loc='upper left', ncol=2, framealpha=0.9)
    ax.set_title(r'on-sky, Magellanic Stream coordinates (Nidever+08); $B_\mathrm{MS}=0$ is the H I stream axis',
                 fontsize=9)
    ax = axs[1]
    plot_points(ax, t, 'L_MS', 'Dist_U', ye=None)
    plot_track(ax, track, 'L_MS', 'Dist_U')
    for m in [np.asarray(t['c23']), np.asarray(t['promising'])]:
        ax.errorbar(np.asarray(t['L_MS'])[m], np.asarray(t['Dist_U'])[m],
                    yerr=[np.asarray(t['Dist_U_lerr'])[m], np.asarray(t['Dist_U_uerr'])[m]], fmt='none',
                    ecolor='0.55', lw=0.8, zorder=3)
    ax.axvline(LMS_CUT, c='0.5', ls=':')
    ax.set_xlim(-150, 40)
    ax.set_ylim(40, 185)
    label_promising(ax, t, 'L_MS', 'Dist_U')
    ax.set_xlabel(r'$L_\mathrm{MS}$ [deg]')
    ax.set_ylabel(r'heliocentric distance $d_U$ [kpc]')
    cb = fig.colorbar(sc, ax=axs, pad=0.01, fraction=0.03)
    cb.set_label('[Fe/H] (V0.10, U[4,14] age prior)')
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def fig_chem(t, path):
    fig, ax = plt.subplots(figsize=(7.5, 5.4))
    f = ~t['c23'] & ~t['promising']
    ax.errorbar(np.asarray(t['FeH_U'])[f], np.asarray(t['aFe_U'])[f],
                xerr=0.5 * (np.asarray(t['FeH_U_lerr']) + np.asarray(t['FeH_U_uerr']))[f],
                yerr=0.5 * (np.asarray(t['aFe_U_lerr']) + np.asarray(t['aFe_U_uerr']))[f],
                fmt='none', ecolor='0.92', lw=0.5, zorder=-1)
    sc = plot_points(ax, t, 'FeH_U', 'aFe_U')
    for m in [np.asarray(t['c23']), np.asarray(t['promising'])]:
        ax.errorbar(np.asarray(t['FeH_U'])[m], np.asarray(t['aFe_U'])[m],
                    xerr=[np.asarray(t['FeH_U_lerr'])[m], np.asarray(t['FeH_U_uerr'])[m]],
                    yerr=[np.asarray(t['aFe_U_lerr'])[m], np.asarray(t['aFe_U_uerr'])[m]],
                    fmt='none', ecolor='0.55', lw=0.8, zorder=3)
    ax.set_xlabel('[Fe/H]')
    ax.set_ylabel(r'[$\alpha$/Fe]')
    ax.set_xlim(-3.0, 0.1)
    ax.set_ylim(-0.15, 0.6)
    label_promising(ax, t, 'FeH_U', 'aFe_U')
    ax.legend(handles=legend_handles(ax), fontsize=8, loc='upper right', framealpha=0.9)
    ax.set_title(r'chemistry of the $d_U > 50$ kpc sample (V0.10, uniform age prior)', fontsize=10)
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label('[Fe/H]')
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--version', default='V0.10')
    p.add_argument('--outdir', default=DATADIR + 'plots/mss/')
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    t = load(a.version)
    CL = clouds_L()
    for k in CL:
        print('%s: L = (%.1f, %.1f, %.1f) 1e3 kpc km/s, L_MS %.1f B_MS %.1f' % (k, *CL[k]['L'], CL[k]['L_MS'],
                                                                             CL[k]['B_MS']))
    print('%s: %i unique stars with d_U > %.0f kpc; C23 members %i; pass stated cuts %i (C23 %i); promising %i; '
          'other %i' % (a.version, len(t), D_MIN, t['c23'].sum(), t['stated'].sum(), (t['stated'] & t['c23']).sum(),
                        t['promising'].sum(), t['other'].sum()))
    cols = ['name', 'GAIAEDR3_ID', 'first_night', 'in_c23_sample', 'tdb_selection', 'Dist_U', 'Dist_U_lerr',
            'Dist_U_uerr', 'FeH_U', 'aFe_U', 'logg', 'rgal_U', 'LX_U', 'LX_err_U', 'LY_U', 'LZ_U', 'V_gsr', 'L_MS',
            'B_MS', 'pw_MS_U', 'pw_RGB_U', 'pw_CHeB_U', 'pw_AGB_U', 'FLAG', 'spec_snr', 'c23', 'promising', 'other',
            'stated']
    T = t[cols]
    T.write(a.outdir + 'mss_candidates_%s_U.fits' % a.version, overwrite=True)
    fmt = '%-11s %-11s %-3s %6.0f %5.2f %5.2f %6.1f %5.1f %6.1f %6.1f %5.0f %5.0f %4.0f  %s'
    print('%-11s %-11s %-3s %6s %5s %5s %6s %5s %6s %6s %5s %5s %4s  %s' % (
        'name', 'first', 'C23', 'd_U', 'FeH', 'aFe', 'Lx', 'Lxe', 'Ly', 'Lz', 'Vgsr', 'L_MS', 'B_MS', 'class'))
    for r in T[np.argsort(T['L_MS'])]:
        if not (r['c23'] or r['promising'] or r['other']):
            continue
        cl = 'C23' if r['c23'] else ('PROMISING' if r['promising'] else 'other')
        if r['c23'] and not r['stated']:
            cl += ' (fails stated cuts under U)'
        if r['GAIAEDR3_ID'] == C23_EXCISED:
            cl += ' [C23-excised: large L errors]'
        print(fmt % (r['name'], r['first_night'], 'yes' if r['in_c23_sample'] else 'no', r['Dist_U'], r['FeH_U'],
                     r['aFe_U'], r['LX_U'], r['LX_err_U'], r['LY_U'], r['LZ_U'], r['V_gsr'], r['L_MS'], r['B_MS'],
                     cl))
    fig_angmom(t, CL, a.outdir + 'mss_angmom_%s_U.png' % a.version)
    fig_sky(t, CL, a.outdir + 'mss_sky_%s_U.png' % a.version)
    fig_chem(t, a.outdir + 'mss_feh_afe_%s_U.png' % a.version)
    print('wrote', a.outdir)


if __name__ == '__main__':
    main()
