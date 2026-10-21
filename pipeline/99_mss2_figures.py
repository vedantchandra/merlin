"""
Figures for the MSS re-analysis (99_mss2_analysis.py outputs).

  mss2_mollweide.png   all-sky Galactic Mollweide: Nidever+10 H I, Magellanic Stream coordinate grid, the LMC and SMC
                       past orbits, gold/silver members with their past orbits (last TORB Gyr), C23 members
  mss2_ms_panels.png   B_MS, distance (with the fitted gradient and C23's slope), V_GSR and proper motions against
                       L_MS, over the H I map and the mock LMC debris
  mss2_methods.png     kinematic methods: C23-member recovery vs off-stream control pass rate; pole angle vs f_bound
  mss2_chem.png        [alpha/Fe] vs [Fe/H] against the SDSS-V LMC/SMC and halo references

    python 99_mss2_figures.py [--torb 1.0]
"""
import argparse
import importlib.util
import json
import os

import numpy as np
import astropy.units as u
import astropy.coordinates as coord
from astropy.table import Table
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('mss2a', os.path.join(HERE, '99_mss2_analysis.py'))
A = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(A)
mssc, OUT, f = A.mssc, A.OUT, A.f
FEH_CMAP, FEH_LIM = 'viridis', (-2.6, -0.4)


def gal_of_galcen(xyz):
    s = xyz.shape
    c = coord.SkyCoord(x=xyz[..., 0].ravel() * u.kpc, y=xyz[..., 1].ravel() * u.kpc, z=xyz[..., 2].ravel() * u.kpc,
                       frame=mssc.GALCEN).transform_to(coord.Galactic())
    return c.l.deg.reshape(s[:-1]), c.b.deg.reshape(s[:-1])


def moll(l, b):
    """Galactic (deg) -> Mollweide axes coordinates (rad), l increasing to the left, l = 0 at the centre."""
    return -np.radians(((np.asarray(l) + 180) % 360) - 180), np.radians(b)


def plot_track(ax, l, b, **kw):
    x, y = moll(l, b)
    br = np.where(np.abs(np.diff(x)) > np.pi)[0]
    for seg_x, seg_y in zip(np.split(x, br + 1), np.split(y, br + 1)):
        ax.plot(seg_x, seg_y, **kw)


def ms_grid(ax, frame='gal'):
    import gala.coordinates as gc
    def line(L, B):
        ms = coord.SkyCoord(L=L * u.deg, B=B * u.deg, frame=gc.MagellanicStreamNidever08()).transform_to(
            coord.Galactic())
        return ms.l.deg, ms.b.deg
    for B0 in [-30, 0, 30]:
        L = np.linspace(-180, 180, 721)
        l, b = line(L, np.full_like(L, B0))
        plot_track(ax, l, b, c='C1', lw=1.3 if B0 == 0 else 0.7, ls='-' if B0 == 0 else '--', alpha=0.8, zorder=2)
    for L0 in range(-150, 91, 30):
        B = np.linspace(-60, 60, 121)
        l, b = line(np.full_like(B, L0), B)
        plot_track(ax, l, b, c='C1', lw=0.5, ls=':', alpha=0.7, zorder=2)
        lt, bt = line(np.array([L0]), np.array([62.0]))
        x, y = moll(lt, bt)
        ax.text(x[0], y[0], r'$%d^\circ$' % L0, color='C1', fontsize=6.5, ha='center', va='center', zorder=3)


def fig_mollweide(T, path, torb):
    z = np.load(A.HI)
    tr = np.load(OUT + 'mss2_orbit_tracks.npz')
    fig = plt.figure(figsize=(13, 7.2))
    ax = fig.add_subplot(111, projection='mollweide')
    m = z['pts_logNHI'] >= 18.5
    x, y = moll(z['pts_l'][m][::3], z['pts_b'][m][::3])
    ax.scatter(x, y, c=z['pts_logNHI'][m][::3], cmap='Greys', vmin=18.0, vmax=21.0, s=0.3, lw=0, rasterized=True,
               zorder=0)
    x, y = moll(f(T, 'l'), f(T, 'b'))
    ax.scatter(x, y, s=1.2, c='0.75', lw=0, zorder=1, rasterized=True)
    ms_grid(ax)
    keep = tr['t'] >= -torb
    gid = {g: i for i, g in enumerate(tr['gaia'])}
    cm = plt.get_cmap(FEH_CMAP)
    sel = np.asarray(T['gold']) | np.asarray(T['silver']) | np.asarray(T['c23'])
    for r in T[sel]:
        xyz = tr['xyz'][gid[r['GAIAEDR3_ID']]][keep]
        l, b = gal_of_galcen(xyz)
        col = cm((r['FeH_s5'] - FEH_LIM[0]) / (FEH_LIM[1] - FEH_LIM[0]))
        plot_track(ax, l, b, c=col, lw=1.4 if r['gold'] else 0.8, alpha=0.9 if r['gold'] else 0.55, zorder=4)
    for k, c, nm in [('lmc', 'C3', 'LMC'), ('smc', 'C0', 'SMC')]:
        l, b = gal_of_galcen(tr[k][keep])
        plot_track(ax, l, b, c=c, lw=2.6, zorder=5)
        x, y = moll(l[:1], b[:1])                  # tracks run backwards in time: index 0 is today
        ax.scatter(x, y, marker='P' if nm == 'LMC' else 'X', s=160, c=c, edgecolor='k', zorder=7)
        ax.annotate(nm, (x[0], y[0]), xytext=(6, 6), textcoords='offset points', color=c, weight='bold', fontsize=9)
    for msk, mk, s, lab in [(np.asarray(T['silver']), 'o', 26, 'silver'), (np.asarray(T['gold']), '*', 170, 'gold')]:
        x, y = moll(f(T, 'l')[msk], f(T, 'b')[msk])
        sc = ax.scatter(x, y, c=f(T, 'FeH_s5')[msk], cmap=FEH_CMAP, vmin=FEH_LIM[0], vmax=FEH_LIM[1], marker=mk, s=s,
                        edgecolor='k', lw=0.6, zorder=6, label=lab)
    x, y = moll(f(T, 'l')[np.asarray(T['c23'])], f(T, 'b')[np.asarray(T['c23'])])
    ax.scatter(x, y, s=150, facecolor='none', edgecolor='C3', lw=1.3, zorder=6, label='Chandra+23 member')
    ax.set_xticklabels(['%d°' % v for v in [150, 120, 90, 60, 30, 0, 330, 300, 270, 240, 210]], fontsize=7)
    ax.grid(alpha=0.25)
    ax.legend(loc='lower right', fontsize=8, bbox_to_anchor=(1.02, -0.02))
    cb = fig.colorbar(sc, ax=ax, orientation='horizontal', fraction=0.04, pad=0.06, shrink=0.5)
    cb.set_label('[Fe/H]')
    ax.set_title('Galactic Mollweide: H I (Nidever+10, grey), Magellanic Stream coordinates (orange; solid B$_{MS}$=0, '
                 'dashed $\\pm$30$^\\circ$, dotted L$_{MS}$ every 30$^\\circ$),\npast %.1f Gyr orbits of the Clouds '
                 'and of gold/silver MSS members (MW+LMC potential)' % torb, fontsize=9.5)
    fig.savefig(path, dpi=170, bbox_inches='tight')
    plt.close(fig)


def fig_panels(T, mk, G, path):
    z = np.load(A.HI)
    fig, axs = plt.subplots(5, 1, figsize=(11, 15), sharex=True,
                            gridspec_kw=dict(height_ratios=[1.2, 1, 1, 0.8, 0.8]))
    gold, silver, c23 = np.asarray(T['gold']), np.asarray(T['silver']), np.asarray(T['c23'])
    cand = np.asarray(T['sky_ok']) & np.asarray(T['kin_ok']) & ~gold & ~silver
    field = ~gold & ~silver & ~cand & ~np.asarray(T['sat'])
    orph = np.asarray(T['orphan_like'])
    lm = mk['L_MS']
    rows = [('B_MS', 'B_MS', r'$B_\mathrm{MS}$ [deg]', (-60, 60), None),
            ('Dist_U', 'dist', r'$d_U$ [kpc]', (35, 200), ('Dist_U_lerr', 'Dist_U_uerr')),
            ('V_gsr', 'V_gsr', r'$V_\mathrm{GSR}$ [km/s]', (-350, 250), 'V_gsr_err'),
            ('pmL', 'pmL', r'$\mu_{L,\mathrm{MS}}$ (reflex-corr.) [mas/yr]', (-0.6, 1.2), 'pmL_err'),
            ('pmB', 'pmB', r'$\mu_{B,\mathrm{MS}}$ (reflex-corr.) [mas/yr]', (-0.5, 0.5), 'pmB_err')]
    for ax, (k, km, lab, yl, ek) in zip(axs, rows):
        if k == 'B_MS':
            img = np.where(z['logNHI'] >= 18.5, z['logNHI'], np.nan)
            ax.pcolormesh(z['L_MS_edges'], z['B_MS_edges'], img, cmap='Greys', vmin=18, vmax=21.5, alpha=0.6,
                          rasterized=True, zorder=0)
        H, xe, ye = np.histogram2d(f(mk, 'L_MS'), np.asarray(mk[km], float), bins=[np.linspace(-180, 60, 97),
                                                                                    np.linspace(*yl, 61)])
        ax.contour(0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1]), H.T, levels=np.percentile(H[H > 0], [50, 80, 95]),
                   colors='C9', linewidths=0.8, alpha=0.8, zorder=1)
        ax.scatter(f(T, 'L_MS')[field], f(T, k)[field], s=2, c='0.82', lw=0, zorder=1, rasterized=True)
        ax.scatter(f(T, 'L_MS')[cand], f(T, k)[cand], s=10, facecolor='none', edgecolor='0.45', lw=0.6, zorder=2)
        ax.scatter(f(T, 'L_MS')[orph], f(T, k)[orph], s=16, facecolor='none', edgecolor='C3', lw=0.7, zorder=2)
        for msk, mkr, s in [(silver, 'o', 30), (gold, '*', 160)]:
            if ek is not None:
                ye_ = [f(T, ek[0])[msk], f(T, ek[1])[msk]] if isinstance(ek, tuple) else f(T, ek)[msk]
                ax.errorbar(f(T, 'L_MS')[msk], f(T, k)[msk], yerr=ye_, fmt='none', ecolor='0.55', lw=0.6, zorder=3)
            sc = ax.scatter(f(T, 'L_MS')[msk], f(T, k)[msk], c=f(T, 'FeH_s5')[msk], cmap=FEH_CMAP, vmin=FEH_LIM[0],
                            vmax=FEH_LIM[1], marker=mkr, s=s, edgecolor='k', lw=0.6, zorder=4)
        ax.scatter(f(T, 'L_MS')[c23], f(T, k)[c23], s=120, facecolor='none', edgecolor='C3', lw=1.2, zorder=5)
        ax.set_ylabel(lab)
        ax.set_ylim(*yl)
        ax.axvline(0, c='0.8', lw=0.6)
    L = np.linspace(-150, -10, 50)
    g = G['all']
    axs[1].plot(L, g['a'] + g['b'] * (L - A.L0), c='k', lw=1.5, zorder=6,
                label='fit: %.1f %+.2f (L$_{MS}$+50) kpc, $\\sigma$ = %.0f kpc' % (g['a'], g['b'], g['s']))
    axs[1].fill_between(L, g['a'] + g['b'] * (L - A.L0) - 2 * g['s'], g['a'] + g['b'] * (L - A.L0) + 2 * g['s'],
                        color='k', alpha=0.08, zorder=0)
    axs[1].plot(L, g['a'] - 0.5 * (L - A.L0), c='C3', ls='--', lw=1, zorder=6, label='C23 slope (-0.5 kpc/deg)')
    axs[1].legend(fontsize=8, loc='upper left')
    axs[0].set_xlim(-180, 60)
    axs[-1].set_xlabel(r'$L_\mathrm{MS}$ [deg]')
    h = [axs[0].scatter([], [], marker='*', s=160, c='C2', edgecolor='k', label='gold'),
         axs[0].scatter([], [], marker='o', s=30, c='C2', edgecolor='k', label='silver'),
         axs[0].scatter([], [], s=120, facecolor='none', edgecolor='C3', label='Chandra+23 member'),
         axs[0].scatter([], [], s=10, facecolor='none', edgecolor='0.45', label='sky + kinematics only'),
         axs[0].scatter([], [], s=16, facecolor='none', edgecolor='C3', lw=0.7, label='Orphan-Chenab match'),
         axs[0].plot([], [], c='C9', label='mock LMC debris (50/80/95%)')[0]]
    axs[0].legend(handles=h, fontsize=8, ncol=3, loc='upper left')
    axs[0].set_title('grey: Nidever+10 H I; points: MagE + SDSS-V beyond 40 kpc', fontsize=9)
    cb = fig.colorbar(sc, ax=axs, pad=0.01, fraction=0.025)
    cb.set_label('[Fe/H]')
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)


def fig_methods(T, S, path):
    fam = lambda m: ('C23' if m.startswith('C23') else 'tuned' if m.startswith('tuned') else 'pole' if
                     m.startswith('pole:') else 'orbit' if m.startswith(('f_', 'C23-like')) else 'mock' if
                     m.startswith('mock') else 'combined')
    cols = dict(C23='C3', tuned='C1', pole='C0', orbit='C2', mock='C4', combined='k')
    ev = S['methods']
    fig = plt.figure(figsize=(17, 7.5))
    gs = fig.add_gridspec(1, 4, width_ratios=[0.8, 0.8, 1.1, 1.1], wspace=0.08)
    a1, a2 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    y = np.arange(len(ev))[::-1]
    for i, e in zip(y, ev):
        c = cols[fam(e['method'])]
        a1.barh(i, e['tpr'], color=c, height=0.7)
        a2.barh(i, 100 * e['fpr'], color=c, height=0.7)
        a2.text(100 * e['fpr'] + 0.1, i, '%d in sky region' % e['n_sky'], va='center', fontsize=6.5, color='0.3')
    a1.set_yticks(y)
    a1.set_yticklabels([e['method'] for e in ev], fontsize=7.5)
    a2.set_yticks([])
    a1.set_xlabel('C23 members recovered')
    a2.set_xlabel('off-stream control passing [%]')
    a2.set_xlim(0, 8)
    a1.set_xlim(0, 1.05)
    a2.text(7.9, y[[i for i, e in enumerate(ev) if e['method'].startswith('C23-like')][0]], '30% ->',
            ha='right', va='center', fontsize=7)
    for a_ in (a1, a2):
        a_.set_ylim(-0.7, len(ev) - 0.3)
        a_.grid(axis='x', alpha=0.3)
    a1.set_title('kinematic methods (11 C23 members, excl. Orphan-Chenab matches)', fontsize=9, loc='left')
    ax = fig.add_subplot(gs[2])
    c23 = np.asarray(T['c23'])
    ctrl = (f(T, 'hdr_sky') < 0.01) & ~np.asarray(T['sat'])
    sky = np.asarray(T['sky_ok']) & ~np.asarray(T['sat'])
    bins = np.linspace(0, 180, 37)
    for m, c, lab in [(ctrl, '0.5', 'off-stream control'), (sky, 'C0', 'MSS sky region'), (c23, 'C3', 'C23 members')]:
        ax.hist(f(T, 'theta_pole')[m], bins=bins, density=True, histtype='step', lw=1.6, color=c, label=lab)
    ax.axvline(40, c='k', ls='--', lw=1)
    ax.set_xlabel(r'angle between orbital pole and LMC pole $\theta$ [deg]')
    ax.set_yticks([])
    ax.legend(fontsize=8)
    ax = fig.add_subplot(gs[3])
    rng = np.random.default_rng(0)
    for m, c, s_, lab in [(ctrl, '0.75', 4, 'control'), (sky & ~c23, 'C0', 6, 'sky region'),
                          (c23, 'C3', 50, 'C23 members')]:
        ax.scatter(f(T, 'theta_pole')[m], f(T, 'f_bound')[m] + rng.uniform(-0.01, 0.01, m.sum()), s=s_, c=c, lw=0,
                   label=lab, alpha=0.8)
    g = np.asarray(T['gold'])
    ax.scatter(f(T, 'theta_pole')[g], f(T, 'f_bound')[g], marker='*', s=120, c='C2', edgecolor='k', lw=0.5,
               label='gold', zorder=5)
    ax.axvline(40, c='k', ls='--', lw=1)
    ax.axhline(0.1, c='k', ls=':', lw=1)
    ax.set_xlabel(r'$\theta$ [deg]')
    ax.set_ylabel(r'$f_\mathrm{bound,LMC}$')
    ax.yaxis.set_label_position('right')
    ax.yaxis.tick_right()
    ax.set_xlim(0, 180)
    ax.legend(fontsize=8)
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def fig_chem(T, path):
    refs = A.chem_refs()
    fig, axs = plt.subplots(1, 2, figsize=(15, 5.6))
    g, s, c23 = np.asarray(T['gold']), np.asarray(T['silver']), np.asarray(T['c23'])
    ax = axs[0]
    R = refs['raw']['SDSSV']
    H, xe, ye = np.histogram2d(R[:, 0], R[:, 1], bins=[np.linspace(-3, 0, 61), np.linspace(-0.3, 0.7, 51)])
    ax.contour(0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1]), H.T, levels=np.percentile(H[H > 0], [40, 70, 90]),
               colors='0.5', linewidths=1)
    for k, c, ls, lab in [('SDSSV', 'k', '-', 'SDSS-V halo median (d > 15 kpc)'),
                          ('clouds_v035', 'C1', '--', 'SDSS-V magcloud V0.35 Cloud median (not used)')]:
        x, m_, sg = refs[k]
        ax.plot(x, m_, c=c, ls=ls, lw=2, label=lab)
    sv = np.asarray(T['survey']) == 'SDSS-V'
    for m, mk, sz in [(s & sv, 'o', 34), (g & sv, '*', 170)]:
        ax.scatter(f(T, 'FeH')[m], f(T, 'aFe')[m], c=f(T, 'z_aFe')[m], cmap='coolwarm', vmin=-2.5, vmax=2.5, marker=mk,
                   s=sz, edgecolor='k', lw=0.6, zorder=4)
    ax.set_xlim(-3, 0)
    ax.set_ylim(-0.3, 0.7)
    ax.set_xlabel('[Fe/H]')
    ax.set_ylabel(r'[$\alpha$/Fe]')
    ax.legend(fontsize=8, loc='upper right')
    ax.set_title('SDSS-V scale (SDSS-V gold/silver only)', fontsize=9.5)
    ax = axs[1]
    for k, c in [('SDSSV', '0.85')]:
        x, m_, sg = refs[k]
        ax.fill_between(x, -sg, sg, color=c, label=r'halo $\pm1\sigma$ (SDSS-V)')
    ax.axhline(0, c='k', lw=0.8)
    ax.axvspan(-3.2, A.FEH_KNEE, color='C1', alpha=0.07, label='uninformative ([Fe/H] < %.1f)' % A.FEH_KNEE)
    for m, mk, sz, lab in [(s, 'o', 34, 'silver'), (g, '*', 170, 'gold')]:
        ax.errorbar(f(T, 'FeH')[m], f(T, 'd_aFe')[m], xerr=f(T, 'FeH_err')[m], yerr=f(T, 'aFe_err')[m], fmt='none',
                    ecolor='0.65', lw=0.6)
        sc = ax.scatter(f(T, 'FeH')[m], f(T, 'd_aFe')[m], c=f(T, 'z_aFe')[m], cmap='coolwarm', vmin=-2.5, vmax=2.5,
                        marker=mk, s=sz, edgecolor='k', lw=0.6, zorder=4, label=lab)
    ax.scatter(f(T, 'FeH')[c23], f(T, 'd_aFe')[c23], s=130, facecolor='none', edgecolor='C3', lw=1.2, zorder=5,
               label='Chandra+23 member')
    ax.set_xlim(-3.2, 0)
    ax.set_ylim(-0.45, 0.45)
    ax.set_xlabel('[Fe/H] (own survey scale)')
    ax.set_ylabel(r'$\Delta$[$\alpha$/Fe] from the halo sequence (own survey)')
    ax.legend(fontsize=8, loc='lower left', ncol=2)
    cb = fig.colorbar(sc, ax=axs, pad=0.01)
    cb.set_label(r'$\Delta$[$\alpha$/Fe] / $\sigma$')
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--torb', type=float, default=1.0)
    a = p.parse_args()
    T = A.strcols(Table.read(OUT + 'mss2_scored.fits'))
    c = coord.SkyCoord(ra=f(T, 'ra') * u.deg, dec=f(T, 'dec') * u.deg).galactic
    T['l'], T['b'] = c.l.deg, c.b.deg
    S = json.load(open(OUT + 'mss2_summary.json'))
    mk = Table.read(OUT + 'mock_lmc_debris.fits')
    mk = mk[np.asarray(mk['stripped']) & (f(mk, 'dist') > 30)]
    fig_mollweide(T, OUT + 'mss2_mollweide.png', a.torb)
    fig_panels(T, mk, S['gradients'], OUT + 'mss2_ms_panels.png')
    fig_methods(T, S, OUT + 'mss2_methods.png')
    fig_chem(T, OUT + 'mss2_chem.png')
    print('wrote figures to', OUT)


if __name__ == '__main__':
    main()
