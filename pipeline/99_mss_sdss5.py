"""
Magellanic Stellar Stream (MSS) search in SDSS-V (krieg V0.40 rcat), with the MagE selection of 99_mss_candidates.py
and the orbits / Orphan-Chenab tests of 99_mss_orbits.py, combined with the MagE V0.10 results.

SDSS-V sample: `FLAG == 0` (krieg's single quality flag: fit quality, convergence, RUWE, log g > 4.5, Teff > 7000,
no usable calibrated RV, lower-S/N duplicate) and a finite calibrated `Vrad`. FLAG = 1 stars that pass the cuts are
listed in the table (`flagged`) but are not candidates.

Distances. V0.40 is fitted under krieg's GALAGE prior, whose age term beyond ~30 kpc is TruncN(12, 2) on [8, 14] Gyr,
close to the MagE halo prior; there are no uniform-age-prior columns, and the posteriors (no support below 8 Gyr)
cannot be reweighted to U[4, 14]. On the 78 stars observed by both surveys beyond 40 kpc the V0.40 distance is
-2.5% (scatter 13%) from MagE's halo-prior distance and -10% from MagE's Dist_U. So the SDSS-V distances are put on
the MagE U[4,14] scale with one factor, U_SCALE = median(Dist_U / Dist) of the MagE halo-prior stars beyond 50 kpc
(1.088, scatter 0.035 in ln), and the selection is also run on the unscaled distances (`promising_halo`).
[Fe/H] and [alpha/Fe] are used as they are (MagE: < 0.02 dex between the two age priors).

Classes (same cuts as MagE: L_X < -8.5e3 within 1 sigma, L_MS < -15, d > 50; effective L_Y < 2.5e3, V_GSR < 0):
  c23            Chandra+23 member (MagE), re-observed by SDSS-V
  mage_prom      a MagE V0.10 promising candidate, re-observed by SDSS-V
  cut            point-estimate cuts + effective cuts (the MagE 'promising' definition), not in either MagE list
  promising      new SDSS-V candidate: `cut`, minus FLAG = 1, members of satellites (SATELLITES; Fornax passes the
                 MSS cuts), stars consistent with Orphan-Chenab (99_mss_orbits.orphan_match), and stars with poorly
                 measured or non-Clouds-like L (sigma(L_X) > 10e3, as the star C23 excised, or L_Y < -10e3; the C23
                 members have sigma(L_X) <= 8.9e3 and L_Y >= -8.5e3)
  strong         promising with L_X + sigma < -8.5e3
  other          passes the stated cuts only

    python 99_mss_sdss5.py [--nmc 200] [--nfield 300] [--outdir <datadir>/plots/mss/]
Run with OMP_NUM_THREADS set to the cores available (agama parallelises over orbits).
"""
import argparse
import importlib.util
import os
import sys
import warnings

import numpy as np
from astropy.table import Table, vstack
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('msso', os.path.join(HERE, '99_mss_orbits.py'))
msso = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(msso)
mssc = msso.mssc

SDSS5_RCAT = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/sdss5/catalogs/mwmhalo_clean_rcat_V0.40.0_MSG.fits'
MAGE_VER = 'V0.10'
LMS_FIELD = -15.0      # orbit integrations for field stars: a random subset of these (f_bound reference)
# C23 excised a star with sigma(L_X) = 11.1e3; its 13 members have sigma(L_X) <= 8.9e3 and -8.5e3 <= L_Y <= 2.2e3
LXERR_MAX, LY_MIN = 10.0, -10.0
# satellites beyond ~40 kpc that can enter the sample: (RA, Dec, d [kpc], mask radius [deg]); dSphs to ~1.5 tidal
# radii, clusters 0.3 deg (McConnachie 2012 / Harris 2010 positions and distances)
SATELLITES = {'Fornax': (39.997, -34.449, 147, 2.0), 'Sculptor': (15.039, -33.709, 86, 2.0),
              'Carina': (100.403, -50.966, 106, 1.2), 'Sextans': (153.262, -1.615, 86, 2.5),
              'Crater II': (177.310, -18.413, 117, 1.5), 'Antlia 2': (143.887, -36.767, 132, 2.0),
              'Leo I': (152.117, 12.307, 254, 0.5), 'Leo II': (168.370, 22.152, 233, 0.3),
              'Draco': (260.052, 57.915, 76, 1.0), 'Ursa Minor': (227.285, 67.222, 76, 1.2),
              'Bootes I': (210.025, 14.500, 66, 0.6), 'Phoenix': (27.776, -44.445, 415, 0.2),
              'Horologium I': (43.882, -54.119, 79, 0.2), 'Tucana II': (342.980, -58.570, 57, 0.6),
              'Grus I': (344.177, -50.163, 120, 0.2), 'Eridanus II': (56.088, -43.533, 366, 0.2),
              'NGC 2419': (114.535, 38.882, 83, 0.3), 'Pal 3': (151.383, 0.072, 92, 0.3),
              'Pal 4': (172.320, 28.973, 109, 0.3), 'Pal 14': (242.752, 14.958, 76, 0.3),
              'AM 1': (58.760, -49.615, 123, 0.3), 'Eridanus': (66.185, -21.187, 90, 0.3),
              'Pyxis': (136.991, -37.221, 40, 0.3), 'Pal 15': (254.963, -0.539, 45, 0.3),
              'NGC 7006': (315.372, 16.187, 41, 0.3), 'Arp 2': (292.184, -30.356, 29, 0.3),
              'Whiting 1': (30.737, -3.253, 30, 0.3)}


def jname(ra, dec):
    """MagE-style name jHHMM[pm]DDMM."""
    h = ra / 15.0
    hh, mm = int(h), int((h - int(h)) * 60)
    sg = 'p' if dec >= 0 else 'm'
    ad = abs(dec)
    return 'j%02d%02d%s%02d%02d' % (hh, mm, sg, int(ad), int((ad - int(ad)) * 60))


def u_scale():
    m = Table.read(mssc.DATADIR + 'catalogs/mage_rcat_%s_MSG.fits' % MAGE_VER)
    m = m[(m['MS_STATUS'] == 0) & (m['dup'] != 2) & (m['age_prior_halo'] == 1) &
          (np.asarray(m['Dist_U'], float) > mssc.D_MIN)]
    lr = np.log(np.asarray(m['Dist_U'] / m['Dist'], float))
    return float(np.exp(np.median(lr))), float(1.4826 * np.median(np.abs(lr - np.median(lr)))), len(m)


def satellite(ra, dec):
    import astropy.units as u
    import astropy.coordinates as coord
    c = coord.SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
    out = np.full(len(ra), '', dtype='<U12')
    for k, (r0, d0, _, rad) in SATELLITES.items():
        out[c.separation(coord.SkyCoord(ra=r0 * u.deg, dec=d0 * u.deg)).deg < rad] = k
    return out


def classify(t, lx, lxe, d, mage_known):
    lms = np.asarray(t['L_MS'])
    eff = (np.asarray(t['LY_U']) < mssc.LY_CUT) & (np.asarray(t['V_gsr'], float) < mssc.VGSR_CUT)
    stated = (lx - lxe < mssc.LX_CUT) & (lms < mssc.LMS_CUT) & (d > mssc.D_MIN)
    prom = (lx < mssc.LX_CUT) & (lms < mssc.LMS_CUT) & (d > mssc.D_MIN) & eff & ~mage_known
    return stated, prom


def load_sdss5(scale, mage):
    t = Table.read(SDSS5_RCAT)
    t = t[np.isfinite(np.asarray(t['Vrad'], float)) & (np.asarray(t['Dist'], float) * scale > 0.9 * mssc.D_MIN)]
    t['name'] = [jname(r, d) for r, d in zip(np.asarray(t['GAIAEDR3_RA'], float), np.asarray(t['GAIAEDR3_DEC'], float))]
    t['survey'] = 'SDSS-V'
    for c in ['Dist', 'Dist_lerr', 'Dist_uerr']:
        t[c.replace('Dist', 'Dist_U')] = scale * np.asarray(t[c], float)       # U[4,14]-equivalent (see docstring)
    for c in ['FeH', 'aFe']:
        for sfx in ['', '_lerr', '_uerr']:
            t[c + '_U' + sfx] = np.asarray(t[c + sfx], float)
    t['L_MS'], t['B_MS'] = mssc.lms(np.asarray(t['GAIAEDR3_RA'], float), np.asarray(t['GAIAEDR3_DEC'], float))
    K = [mssc.kinematics(r) for r in t]
    for k in K[0]:
        t[k + '_U'] = [x[k] for x in K]
    gid = np.asarray(t['GAIAEDR3_ID'])
    t['in_mage'] = np.isin(gid, mage['GAIAEDR3_ID'])
    t['c23'] = np.isin(gid, mssc.C23_IDS)
    t['mage_prom'] = np.isin(gid, mage['GAIAEDR3_ID'][mage['promising']])
    t['flagged'] = np.asarray(t['FLAG']) != 0
    t['satellite'] = satellite(np.asarray(t['GAIAEDR3_RA'], float), np.asarray(t['GAIAEDR3_DEC'], float))
    return t


def assign(t, scale):
    """Classes, after the Orphan-Chenab match (oc_consistent). The C23 cuts give the 'cut' set; promising
    candidates are the cut set minus FLAG = 1, satellite members, Orphan-Chenab matches and poorly measured or
    non-Clouds-like L (sigma(L_X) > LXERR_MAX or L_Y < LY_MIN)."""
    known = t['c23'] | t['mage_prom']
    lx, lxe = np.asarray(t['LX_U']), np.asarray(t['LX_err_U'])
    t['stated'], cut = classify(t, lx, lxe, np.asarray(t['Dist_U']), known)
    t['cut'] = cut
    t['sat'] = t['satellite'] != ''
    t['orphan'] = np.asarray(t['oc_consistent'], bool)
    t['poorL'] = (lxe > LXERR_MAX) | (np.asarray(t['LY_U']) < LY_MIN)
    bad = t['flagged'] | t['sat'] | t['orphan'] | t['poorL']
    t['promising'] = cut & ~bad
    t['other'] = t['stated'] & ~cut & ~known & ~t['flagged'] & ~t['sat']
    # the same cuts on the unscaled (V0.40 halo-prior) distances: L scales ~linearly with d at these distances
    _, ch = classify(t, lx / scale, lxe / scale, np.asarray(t['Dist']), known)
    t['promising_halo'] = ch & ~bad
    t['strong'] = t['promising'] & (lx + lxe < mssc.LX_CUT)          # L_X below the cut at +1 sigma too


# ---------------------------------------------------------------- figures (MagE + SDSS-V)
STYLE5 = dict(prom=dict(marker='D', s=78, edgecolor='k', linewidth=0.9, zorder=5),
              field=dict(s=6, c='0.88', lw=0, zorder=-1),
              orphan=dict(marker='o', s=34, facecolor='none', edgecolor='C3', linewidth=1.0, zorder=2),
              sat=dict(marker='x', s=14, c='0.55', linewidth=0.7, zorder=1))


def mage_fig_rows(mage):
    """MagE stars with figure classes; the MagE promising stars keep the star marker."""
    m = mage.copy()
    m['survey'] = 'MagE'
    return m


def layers(M, S):
    """Point sets in drawing order: (table, mask, style, colour-by-FeH?)."""
    s_only = ~np.asarray(S['in_mage'])
    good = ~np.asarray(S['flagged'])
    far = np.asarray(S['Dist_U']) > mssc.D_MIN
    orph = s_only & good & far & np.asarray(S['orphan']) & ~np.asarray(S['sat'])
    sat = s_only & good & far & np.asarray(S['sat'])
    out = [(S, s_only & good & far & ~np.asarray(S['promising']) & ~np.asarray(S['other']) & ~orph & ~sat,
            STYLE5['field'], False),
           (S, sat, STYLE5['sat'], False),
           (S, orph, STYLE5['orphan'], False),
           (M, ~M['c23'] & ~M['promising'] & ~M['other'], mssc.STYLE['field'], False),
           (S, s_only & np.asarray(S['other']), dict(mssc.STYLE['other'], edgecolor='0.6'), False),
           (M, np.asarray(M['other']), mssc.STYLE['other'], False),
           (M, np.asarray(M['c23']), mssc.STYLE['c23'], True),
           (M, np.asarray(M['promising']), mssc.STYLE['prom'], True),
           (S, s_only & np.asarray(S['promising']), STYLE5['prom'], True)]
    return out


def plot_all(ax, M, S, x, y, xe=None, ye=None):
    sc = None
    for T, m, st, col in layers(M, S):
        if not m.any():
            continue
        X, Y = np.asarray(T[x], float)[m], np.asarray(T[y], float)[m]
        if col:
            if xe is not None or ye is not None:
                ax.errorbar(X, Y, xerr=None if xe is None else np.asarray(T[xe], float)[m],
                            yerr=None if ye is None else np.asarray(T[ye], float)[m], fmt='none', ecolor='0.6',
                            lw=0.7, zorder=3)
            sc = ax.scatter(X, Y, c=np.asarray(T['FeH_U'], float)[m], cmap='viridis', vmin=mssc.FEH_LIM[0],
                            vmax=mssc.FEH_LIM[1], **st)
        else:
            ax.scatter(X, Y, **st)
    return sc


def handles(ax, track=None):
    cm = plt.get_cmap('viridis')(0.6)
    h = [ax.scatter([], [], **dict(STYLE5['field'], s=14), label=r'SDSS-V V0.40, $d_U > 50$ kpc'),
         ax.scatter([], [], **dict(mssc.STYLE['field'], s=14), label=r'MagE V0.10, $d_U > 50$ kpc'),
         ax.scatter([], [], c=[cm], **mssc.STYLE['c23'], label='Chandra+23 member (MagE)'),
         ax.scatter([], [], c=[cm], **mssc.STYLE['prom'], label='MagE promising candidate'),
         ax.scatter([], [], c=[cm], **STYLE5['prom'], label='new SDSS-V promising candidate'),
         ax.scatter([], [], **mssc.STYLE['other'], label='passes stated cuts only'),
         ax.scatter([], [], **STYLE5['orphan'], label='SDSS-V, consistent with Orphan-Chenab'),
         ax.scatter([], [], **STYLE5['sat'], label='SDSS-V, satellite member (dSph or cluster)')]
    if track is not None:
        h += ax.plot([], [], label='Orphan-Chenab (Koposov+23)', **mssc.TRACK_STYLE)
    return h


def label_new(ax, S, x, y, only=None):
    m = np.asarray(S['promising']) & ~np.asarray(S['in_mage'])
    if only is not None:
        m &= only
    pts = S[m]
    if not len(pts):
        return
    texts = [ax.text(r[x], r[y], r['name'], fontsize=6.5, color='0.15', zorder=6) for r in pts]
    mssc.adjust_text(texts, x=np.asarray(pts[x], float), y=np.asarray(pts[y], float), ax=ax, ensure_inside_axes=True,
                     expand=(1.3, 1.5), arrowprops=dict(arrowstyle='-', color='0.55', lw=0.5))


def fig_angmom(M, S, CL, path, track):
    fig, axs = plt.subplots(1, 2, figsize=(12, 5.4), sharey=True)
    for ax, xk, xl in [(axs[0], 'LZ_U', r'$L_Z$'), (axs[1], 'LY_U', r'$L_Y$')]:
        sc = plot_all(ax, M, S, xk, 'LX_U', xe=xk.replace('_U', '_err_U'), ye='LX_err_U')
        mssc.plot_track(ax, track, xk, 'LX_U')
        ax.axhline(mssc.LX_CUT, c='C3', ls='--', lw=1.2)
        j = {'LZ_U': 2, 'LY_U': 1}[xk]
        for k, mk in [('LMC', 'P'), ('SMC', 'X')]:
            ax.scatter(CL[k]['L'][j], CL[k]['L'][0], marker=mk, s=150, c='C1', edgecolor='k', zorder=7)
            ax.annotate(k, (CL[k]['L'][j], CL[k]['L'][0]), xytext=(-30, 12) if k == 'SMC' else (12, 8),
                        textcoords='offset points', fontsize=8, color='C1', weight='bold', zorder=8)
        ax.set_xlabel(xl + r' [$10^3$ kpc km s$^{-1}$]')
        ax.set_xlim(-30, 30)
        ax.axvline(0, c='0.85', lw=0.8, zorder=-2)
    axs[1].axvline(mssc.LY_CUT, c='C0', ls='--', lw=1.2)
    axs[0].set_ylabel(r'$L_X$ [$10^3$ kpc km s$^{-1}$]')
    axs[0].set_ylim(-45, 28)
    axs[0].legend(handles=handles(axs[0], track), fontsize=7.5, loc='upper left', framealpha=0.9)
    axs[0].set_title(r'candidates also need $L_\mathrm{MS} < %.0f^\circ$, $L_Y < %.1f$ and $V_\mathrm{GSR} < 0$'
                     % (mssc.LMS_CUT, mssc.LY_CUT), fontsize=9)
    cb = fig.colorbar(sc, ax=axs, pad=0.01, fraction=0.03)
    cb.set_label('[Fe/H]')
    fig.suptitle('MSS selection in angular momentum: MagE V0.10 (U[4,14]) + SDSS-V V0.40 (distances x U_SCALE)',
                 fontsize=11)
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def fig_sky(M, S, CL, path, track):
    fig, axs = plt.subplots(2, 1, figsize=(11, 8.4), sharex=True, gridspec_kw=dict(height_ratios=[1.15, 1]))
    ax = axs[0]
    sc = plot_all(ax, M, S, 'L_MS', 'B_MS')
    mssc.plot_track(ax, track, 'L_MS', 'B_MS')
    for k, mk in [('LMC', 'P'), ('SMC', 'X')]:
        ax.scatter(CL[k]['L_MS'], CL[k]['B_MS'], marker=mk, s=150, c='C1', edgecolor='k', zorder=7)
        ax.annotate(k, (CL[k]['L_MS'], CL[k]['B_MS']), xytext=(7, 4) if k == 'LMC' else (6, -16),
                    textcoords='offset points', fontsize=8, color='C1', weight='bold')
    ax.axvline(mssc.LMS_CUT, c='0.5', ls=':')
    ax.axhline(0, c='0.85', lw=0.8, zorder=-2)
    ax.set_ylabel(r'$B_\mathrm{MS}$ [deg]')
    ax.set_ylim(-60, 80)
    ax.set_xlim(-150, 40)
    label_new(ax, S, 'L_MS', 'B_MS')
    ax.legend(handles=handles(ax, track), fontsize=7.5, loc='lower left', bbox_to_anchor=(0, 1.01), ncol=3,
              framealpha=0.9)
    fig.suptitle(r'Magellanic Stream coordinates (Nidever+08); $B_\mathrm{MS}=0$ is the H I stream axis', fontsize=10,
                 y=1.0)
    ax = axs[1]
    plot_all(ax, M, S, 'L_MS', 'Dist_U')
    mssc.plot_track(ax, track, 'L_MS', 'Dist_U')
    for T, m in [(M, np.asarray(M['c23']) | np.asarray(M['promising'])),
                 (S, np.asarray(S['promising']) & ~np.asarray(S['in_mage']))]:
        ax.errorbar(np.asarray(T['L_MS'])[m], np.asarray(T['Dist_U'])[m],
                    yerr=[np.asarray(T['Dist_U_lerr'])[m], np.asarray(T['Dist_U_uerr'])[m]], fmt='none',
                    ecolor='0.6', lw=0.7, zorder=3)
    ax.axvline(mssc.LMS_CUT, c='0.5', ls=':')
    ax.set_ylim(40, 200)
    ax.set_xlabel(r'$L_\mathrm{MS}$ [deg]')
    ax.set_ylabel(r'heliocentric distance $d_U$ [kpc]')
    cb = fig.colorbar(sc, ax=axs, pad=0.01, fraction=0.03)
    cb.set_label('[Fe/H]')
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def fig_chem(M, S, path):
    fig, ax = plt.subplots(figsize=(7.8, 5.6))
    sc = plot_all(ax, M, S, 'FeH_U', 'aFe_U')
    for T, m in [(M, np.asarray(M['c23']) | np.asarray(M['promising'])),
                 (S, np.asarray(S['promising']) & ~np.asarray(S['in_mage']))]:
        if 'FeH_U_lerr' not in T.colnames:
            continue
        ax.errorbar(np.asarray(T['FeH_U'])[m], np.asarray(T['aFe_U'])[m],
                    xerr=[np.asarray(T['FeH_U_lerr'])[m], np.asarray(T['FeH_U_uerr'])[m]],
                    yerr=[np.asarray(T['aFe_U_lerr'])[m], np.asarray(T['aFe_U_uerr'])[m]],
                    fmt='none', ecolor='0.6', lw=0.7, zorder=3)
    ax.set_xlabel('[Fe/H]')
    ax.set_ylabel(r'[$\alpha$/Fe]')
    ax.set_xlim(-3.2, 0.1)
    ax.set_ylim(-0.25, 0.65)
    ax.legend(handles=handles(ax), fontsize=7.5, loc='upper right', framealpha=0.9)
    ax.set_title(r'chemistry, $d_U > 50$ kpc (MagE V0.10 and SDSS-V V0.40)', fontsize=10)
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label('[Fe/H]')
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def fig_orbits(M, S, path):
    fig, ax = plt.subplots(figsize=(8.4, 5.4))
    sc = None
    oS = np.isfinite(np.asarray(S['f_bound'], float))
    for T, m, st, col in layers(M, S):
        m = m & np.isfinite(np.asarray(T['f_bound'], float))
        if not m.any():
            continue
        X, Y = np.asarray(T['rLMC_min'], float)[m], np.asarray(T['f_bound'], float)[m]
        if col:
            sc = ax.scatter(X, Y, c=np.asarray(T['FeH_U'], float)[m], cmap='viridis', vmin=mssc.FEH_LIM[0],
                            vmax=mssc.FEH_LIM[1], **st)
        else:
            ax.scatter(X, Y, **dict(st, s=max(st.get('s', 10), 10)))
    ax.set_xscale('log')
    ax.set_xlim(5, 400)
    ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel(r'closest approach to the LMC, last %.1f Gyr [kpc] (median)' % msso.TINT)
    ax.set_ylabel(r'$f_\mathrm{bound,LMC}$')
    label_new(ax, S, 'rLMC_min', 'f_bound', only=oS & (np.nan_to_num(np.asarray(S['f_bound'], float)) > 0.3))
    ax.legend(handles=handles(ax), fontsize=7.5, loc='upper right', framealpha=0.9)
    ax.set_title('MW+LMC orbits (agama): SDSS-V field stars are a random %s subset' % (r'$L_\mathrm{MS}<-15$'),
                 fontsize=9.5)
    cb = fig.colorbar(sc, ax=ax, pad=0.01)
    cb.set_label('[Fe/H]')
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--nmc', type=int, default=200)
    p.add_argument('--nfield', type=int, default=300)
    p.add_argument('--outdir', default=mssc.DATADIR + 'plots/mss/')
    p.add_argument('--reuse_orbits', type=int, default=1, help='take f_bound from an earlier mss_sdss5_V0.40.fits')
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    scale, sc_sig, nsc = u_scale()
    print('U_SCALE = %.3f (MagE Dist_U/Dist, %d halo-prior stars beyond 50 kpc, scatter %.3f in ln)' % (scale, nsc,
                                                                                                         sc_sig))
    M = mssc.load(MAGE_VER)
    mo = Table.read(a.outdir + 'mss_orbits_%s_U.fits' % MAGE_VER)
    for c in ['f_bound', 'rLMC_min', 'rLMC_min_16', 'rLMC_min_84', 't_unbind', 'oc_consistent', 'oc_zmax', 'oc_phi1']:
        lut = dict(zip(mo['GAIAEDR3_ID'], mo[c]))
        M[c] = [lut[g] for g in M['GAIAEDR3_ID']]
    S = load_sdss5(scale, M)
    far = np.asarray(S['Dist_U']) > mssc.D_MIN
    good = ~np.asarray(S['flagged'])
    known = np.asarray(S['c23']) | np.asarray(S['mage_prom'])
    stated, _ = classify(S, np.asarray(S['LX_U']), np.asarray(S['LX_err_U']), np.asarray(S['Dist_U']), known)

    # orbits: every star passing the stated cuts, the re-observed MagE members/candidates, and a random field subset
    rng = np.random.default_rng(1)
    cand = stated | known
    fieldpool = np.where(far & good & ~cand & (np.asarray(S['L_MS']) < LMS_FIELD))[0]
    fsub = rng.choice(fieldpool, min(a.nfield, len(fieldpool)), replace=False)
    do = np.zeros(len(S), bool)
    do[np.where(cand & far)[0]] = True
    do[fsub] = True
    S['orbit_field_subset'] = np.isin(np.arange(len(S)), fsub)
    for c in ['f_bound', 'rLMC_min', 'rLMC_min_16', 'rLMC_min_84', 't_unbind']:
        S[c] = np.full(len(S), np.nan)
    cache = a.outdir + 'mss_sdss5_V0.40.fits'
    if a.reuse_orbits and os.path.exists(cache):          # same draws (seeded), so a rerun only redoes the classes
        C = Table.read(cache)
        lut = {g: i for i, g in enumerate(C['GAIAEDR3_ID'])}
        for i in np.where(do)[0]:
            j = lut.get(S['GAIAEDR3_ID'][i])
            if j is not None and np.isfinite(C['f_bound'][j]):
                for c in ['f_bound', 'rLMC_min', 'rLMC_min_16', 'rLMC_min_84', 't_unbind']:
                    S[c][i] = C[c][j]
        do &= ~np.isfinite(np.asarray(S['f_bound'], float))
    print('integrating %d SDSS-V stars x %d draws for %.1f Gyr' % (do.sum(), a.nmc, msso.TINT))
    if do.any():
        O = msso.Orbits()
        rs = np.random.default_rng(42)
        for n, i in enumerate(np.where(do)[0]):
            tt, rl, E, _ = O.run(msso.draws(S[i], a.nmc, rs))
            for k, v in msso.orbit_summary(tt, rl, E).items():
                S[k][i] = v
            if n % 100 == 0:
                print('  %d/%d' % (n, do.sum()), flush=True)

    OT = msso.OrphanTrack()
    OC = msso.orphan_match(S, OT)
    for c in OC.colnames:
        S['oc_' + c if not c.startswith('oc_') else c] = OC[c]
    assign(S, scale)

    print('SDSS-V V0.40: %d stars with d_U > %.0f kpc and an RV (%d FLAG=0); %d also in MagE' % (
        far.sum(), mssc.D_MIN, (far & good).sum(), (far & np.asarray(S['in_mage'])).sum()))
    cut = np.asarray(S['cut']) & ~np.asarray(S['in_mage'])
    print('  pass stated cuts %d (FLAG=0 %d); C23 members re-observed %d (pass stated %d); MagE promising '
          're-observed %d' % (S['stated'].sum(), (S['stated'] & good).sum(), S['c23'].sum(),
                              (S['c23'] & S['stated']).sum(), S['mage_prom'].sum()))
    print('  pass the MagE "promising" cuts, not in MagE: %d -> FLAG=1 %d, satellite %d (%s), Orphan-Chenab %d, '
          'poor or non-Clouds L %d' % (cut.sum(), (cut & S['flagged']).sum(), (cut & S['sat']).sum(),
                                       ', '.join('%s %d' % (k, (cut & (S['satellite'] == k)).sum()) for k in
                                                 np.unique(S['satellite'][cut & S['sat']])),
                                       (cut & S['orphan'] & ~S['sat'] & ~S['flagged']).sum(),
                                       (cut & S['poorL'] & ~S['orphan'] & ~S['sat'] & ~S['flagged']).sum()))
    newp = np.asarray(S['promising']) & ~np.asarray(S['in_mage'])
    print('  NEW promising %d (strong, L_X+1sig < cut: %d; also pass on unscaled halo-prior distances: %d); '
          'other %d' % (newp.sum(), (newp & S['strong']).sum(), (newp & S['promising_halo']).sum(),
                        S['other'].sum()))

    cols = ['name', 'GAIAEDR3_ID', 'survey', 'FIRSTCARTON', 'in_mage', 'c23', 'mage_prom', 'cut', 'promising',
            'strong', 'promising_halo', 'other', 'stated', 'flagged', 'satellite', 'sat', 'orphan', 'poorL', 'FLAG', 'SNR',
            'GAIAEDR3_RA', 'GAIAEDR3_DEC', 'Dist', 'Dist_lerr', 'Dist_uerr', 'Dist_U', 'Dist_U_lerr', 'Dist_U_uerr',
            'FeH', 'FeH_err', 'aFe', 'aFe_err', 'logg', 'Teff', 'Vrad', 'Vrad_err', 'V_gsr', 'L_MS', 'B_MS',
            'rgal_U', 'LX_U', 'LX_err_U', 'LY_U', 'LY_err_U', 'LZ_U', 'LZ_err_U', 'f_bound', 'rLMC_min',
            'rLMC_min_16', 'rLMC_min_84', 't_unbind', 'orbit_field_subset', 'oc_phi1', 'oc_phi2', 'oc_dphi2',
            'oc_dfrac', 'oc_dpm1', 'oc_dpm2', 'oc_dvgsr', 'oc_zmax', 'oc_extrap', 'oc_consistent']
    T = S[far][cols]
    T.meta['U_SCALE'] = scale
    T.write(cache, overwrite=True)

    fb = np.asarray(T['f_bound'], float)
    for lab, m in [('C23 re-observed', T['c23']), ('MagE promising re-obs.', T['mage_prom']),
                   ('new SDSS-V promising', T['promising'] & ~T['in_mage']),
                   ('Orphan-Chenab (cut set)', T['cut'] & T['orphan'] & ~T['in_mage']),
                   ('Fornax (cut set)', T['cut'] & (T['satellite'] == 'Fornax')),
                   ('other', T['other']), ('field subset', T['orbit_field_subset'])]:
        m = np.asarray(m) & np.isfinite(fb)
        if m.any():
            print('f_bound %-24s n=%3d median %.2f, > 0.5: %d' % (lab, m.sum(), np.median(fb[m]), (fb[m] > 0.5).sum()))
    print('\n%-11s %-9s %6s %5s %5s %6s %5s %6s %6s %5s %5s %4s %5s %5s %s' % (
        'name', 'class', 'd_U', 'FeH', 'aFe', 'Lx', 'Lxe', 'Ly', 'Lz', 'Vgsr', 'L_MS', 'B_MS', 'fb', 'SNR', 'notes'))
    show = np.asarray((T['cut'] & ~T['sat']) | T['c23'] | T['mage_prom'] | (T['other'] & (np.nan_to_num(fb) > 0.5)))
    for r in T[show][np.argsort(T['L_MS'][show])]:
        cl = 'C23' if r['c23'] else ('MagE-prom' if r['mage_prom'] else ('NEW' if r['promising'] else
                                                                        ('other' if r['other'] else 'excluded')))
        notes = []
        if r['promising'] and r['strong']:
            notes.append('strong')
        if r['promising'] and not r['promising_halo']:
            notes.append('needs U scale')
        if r['orphan']:
            notes.append('Orphan-Chenab')
        if r['poorL']:
            notes.append('poor/non-Clouds L')
        if r['flagged']:
            notes.append('FLAG=1')
        if r['in_mage'] and not (r['c23'] or r['mage_prom']):
            notes.append('in MagE')
        print('%-11s %-9s %6.1f %5.2f %5.2f %6.1f %5.1f %6.1f %6.1f %5.0f %5.0f %4.0f %5.2f %5.1f %s' % (
            r['name'], cl, r['Dist_U'], r['FeH'], r['aFe'], r['LX_U'], r['LX_err_U'], r['LY_U'], r['LZ_U'], r['V_gsr'],
            r['L_MS'], r['B_MS'], r['f_bound'], r['SNR'], ', '.join(notes)))

    track = Table.read(a.outdir + 'orphan_chenab_track_K23.fits')
    track = {c: np.asarray(track[c]) for c in track.colnames}
    CL = mssc.clouds_L()
    fig_angmom(M, S, CL, a.outdir + 'mss_angmom_mage_sdss5.png', track)
    fig_sky(M, S, CL, a.outdir + 'mss_sky_mage_sdss5.png', track)
    fig_chem(M, S, a.outdir + 'mss_feh_afe_mage_sdss5.png')
    fig_orbits(M, S, a.outdir + 'mss_orbits_mage_sdss5.png')
    print('wrote', a.outdir)


if __name__ == '__main__':
    main()
