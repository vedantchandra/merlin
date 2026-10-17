"""
Calibration-sample comparison of MINESweeper versions (V0.08 vs V0.09 stratified vs V0.09 single).

Inputs: catalogs/cal_acat.fits, mage_rcat_V0.08_MSG.fits, cal_rcat_<VER>_MSG.fits (06_mkrcat
--catalog=cal), the H3 rcat, fit logs (runtime). Outputs PNG figures and a JSON summary to
--outdir.

References
  H3: rcat V4.0.5 (FLAG == 0) per-star labels and dist_adpt
  Jet: Ferguson et al. 2022, BHB distance track (m-M) = 17.45 - 0.014 phi1, stream frame from
       their rotation matrix
  Crater 2: d = 117.5 kpc (Torrealba+16), [Fe/H] = -2.16 (Ji+21)
  Sextans: d = 86 kpc (DM 19.67, RR Lyrae), [Fe/H] = -1.93 (Kirby+11)
"""
import os, glob, json, re, argparse
import numpy as np
from astropy.table import Table, join
import matplotlib
matplotlib.use('agg')
import matplotlib.pyplot as plt
import matplotlib.ticker

datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
H3RCAT = '/n/holystore01/LABS/conroy_lab/Lab/h3/catalogs/rcat_V4.0.5.latest_MSG.h5'

# reference palette slots 1-3 (validated all-pairs for scatter), text/grid tokens
C = {'V0.08': '#2a78d6', 'V0.09': '#eb6834', 'V0.09_single': '#1baf7a'}
LABEL = {'V0.08': 'V0.08 (current)', 'V0.09': 'V0.09 stratified', 'V0.09_single': 'V0.09 single fit'}
MARK = {'V0.08': 'o', 'V0.09': 's', 'V0.09_single': 'D'}
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'

plt.rcParams.update({
    'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
    'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    'savefig.dpi': 160, 'figure.facecolor': 'white', 'axes.titlesize': 10.5,
    'axes.titlecolor': INK, 'axes.titleweight': 'semibold',
})

JET_R = np.array([[-0.69798645, 0.61127501, -0.37303856],
                  [-0.62615889, -0.26819784, 0.73211677],
                  [0.34747655, 0.74458900, 0.56995374]])
# globular-cluster tidal-tail candidates (targets lie 1-44 deg from the clusters): cluster distances from Baumgardt & Vasiliev 2021, [Fe/H] from Harris 1996 (2010 ed.)
GCS = {'ngc6397': dict(d=2.482, feh=-2.02, name='NGC 6397'), 'ngc5904': dict(d=7.479, feh=-1.29, name='NGC 5904 (M5)'),
       'ngc1851': dict(d=11.951, feh=-1.18, name='NGC 1851'), 'ngc7089': dict(d=11.693, feh=-1.65, name='NGC 7089 (M2)'),
       'pal12': dict(d=18.489, feh=-0.85, name='Pal 12')}
LIT = {'cra2': dict(d=117.5, feh=-2.16, name='Crater 2'), 'sxt': dict(d=86.0, feh=-1.93, name='Sextans')}


def jet_phi(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    v = np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    x = JET_R @ v
    return np.degrees(np.arctan2(x[1], x[0])), np.degrees(np.arcsin(np.clip(x[2], -1, 1)))


def jet_dist(phi1):
    return 10 ** ((17.45 - 0.014 * phi1) / 5.0 + 1) / 1000.0


def s(x):
    return np.array([str(v).strip() for v in x])


def load(versions):
    cal = Table.read(datadir + 'catalogs/cal_acat.fits')
    cal['key'] = ['%d_%s' % (g, d) for g, d in zip(cal['GAIAEDR3_ID'], cal['date'])]
    base = cal['key', 'GAIAEDR3_ID', 'date', 'name', 'cal_group', 'in_h3', 'GAIAEDR3_RA', 'GAIAEDR3_DEC']
    out = {}
    for v in versions:
        path = datadir + ('catalogs/mage_rcat_V0.08_MSG.fits' if v == 'V0.08' else 'catalogs/cal_rcat_%s_MSG.fits' % v)
        if not os.path.exists(path):
            print('missing %s' % path); continue
        r = Table.read(path)
        r['key'] = ['%d_%s' % (g, d) for g, d in zip(r['GAIAEDR3_ID'], r['date'])]
        cols = [c for c in ['key', 'Teff', 'logg', 'FeH', 'aFe', 'Dist', 'Dist_lerr', 'Dist_uerr', 'Vrad', 'Vrot',
                            'EEP', 'Age', 'Av', 'Inst_R', 'chisq_spec', 'nspecpix', 'MS_STATUS', 'FLAG',
                            'pw_MS', 'pw_RGB', 'pw_CHeB', 'pw_AGB', 'w_MS', 'w_RGB', 'w_CHeB', 'w_AGB', 'errscale']
                if c in r.colnames]
        r = r[cols]
        if 'pw_MS' not in r.colnames:            # V0.08: phase weights from EEP medians are not
            for b in ['MS', 'RGB', 'CHeB', 'AGB']:  # available; derive the dominant phase from EEP
                r['pw_' + b] = np.nan
        out[v] = join(base, r, keys='key', join_type='left')
    return cal, out


def phase_of(t):
    """Dominant evolutionary phase: argmax of the stratum posterior weights when available, else
    the phase of the median EEP."""
    if all('pw_' + b in t.colnames for b in ['MS', 'RGB', 'CHeB', 'AGB']):
        pw = np.vstack([np.asarray(t['pw_' + b], float) for b in ['MS', 'RGB', 'CHeB', 'AGB']])
        if np.isfinite(pw).any(axis=0).all():
            return np.array(['MS', 'RGB', 'CHeB', 'AGB'])[np.nanargmax(np.nan_to_num(pw, nan=-1), axis=0)]
    eep = np.asarray(t['EEP'], float)
    ph = np.full(len(t), 'none', dtype='U4')
    ph[eep < 454] = 'MS'; ph[(eep >= 454) & (eep < 605)] = 'RGB'
    ph[(eep >= 605) & (eep < 707)] = 'CHeB'; ph[eep >= 707] = 'AGB'
    return ph


def fig_h3(cal, V, h3, outdir, summ):
    sel = {}
    fig, axs = plt.subplots(2, 2, figsize=(10, 7.4))
    specs = [('Teff', 'Teff', 'T$_{\\rm eff}$ (MagE $-$ H3) [K]', (-400, 400)),
             ('logg', 'logg', 'log g (MagE $-$ H3)', (-1.5, 1.5)),
             ('FeH', 'FeH', '[Fe/H] (MagE $-$ H3)', (-1.0, 1.0))]
    for v, t in V.items():
        m = join(t[t['in_h3']], h3, keys='GAIAEDR3_ID', join_type='inner')
        ok = np.isfinite(np.asarray(m['Dist'], float))
        m = m[ok]
        sel[v] = m
        st = {}
        for k, (cm, ch, lab, yl) in enumerate(specs):
            ax = axs.flat[k]
            d = np.asarray(m[cm], float) - np.asarray(m['h3_' + ch], float)
            ax.scatter(m['h3_' + ch], d, s=22, marker=MARK[v], facecolor=C[v], edgecolor='white', linewidth=0.6,
                       alpha=0.9, label=LABEL[v], zorder=3)
            st[cm] = dict(median=float(np.nanmedian(d)), mad=float(1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d)))))
            ax.axhline(0, color=INK2, lw=0.8, zorder=1)
            ax.set_ylim(*yl); ax.set_xlabel(ch.replace('FeH', '[Fe/H]').replace('logg', 'log g') + ' (H3)'); ax.set_ylabel(lab)
        ax = axs.flat[3]
        ratio = np.asarray(m['Dist'], float) / np.asarray(m['h3_dist_adpt'], float)
        ax.scatter(m['h3_dist_adpt'], ratio, s=22, marker=MARK[v], facecolor=C[v], edgecolor='white', linewidth=0.6,
                   alpha=0.9, zorder=3)
        st['dist_ratio'] = dict(median=float(np.nanmedian(ratio)),
                                frac_off30=float(np.mean(np.abs(ratio - 1) > 0.3)), n=int(len(ratio)))
        summ.setdefault('h3', {})[v] = st
    ax = axs.flat[3]
    ax.set_xscale('log'); ax.set_yscale('log'); ax.axhline(1, color=INK2, lw=0.8)
    for y in (0.7, 1.3):
        ax.axhline(y, color=INK2, lw=0.6, ls=':')
    ax.set_ylim(0.2, 5); ax.set_xlabel('distance (H3) [kpc]'); ax.set_ylabel('distance ratio MagE / H3')
    ax.set_yticks([0.25, 0.5, 0.7, 1, 1.4, 2, 4]); ax.set_yticklabels(['0.25', '0.5', '0.7', '1', '1.4', '2', '4'])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axs.flat[0].legend(loc='upper left', fontsize=9)
    fig.suptitle('H3 overlap: MagE labels and distances relative to H3 (H3 FLAG = 0)', color=INK, fontsize=11)
    fig.tight_layout()
    fig.savefig(outdir + 'h3_comparison.png'); plt.close(fig)
    return sel


def fig_jet(V, outdir, summ):
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw=dict(width_ratios=[1.6, 1]))
    ax = axs[0]
    ph = np.linspace(-15, 25, 100)
    ax.plot(ph, jet_dist(ph), color=INK2, lw=1.4, label='Ferguson+22 BHB track', zorder=2)
    ax.fill_between(ph, jet_dist(ph) * 0.9, jet_dist(ph) * 1.1, color=GRID, alpha=0.7, lw=0, zorder=1, label='$\\pm$10%')
    res = {}
    for i, (v, t) in enumerate(V.items()):
        j = t[(t['cal_group'] == 'jet') & np.isfinite(np.asarray(t['Dist'], float))]
        p1, p2 = jet_phi(np.asarray(j['GAIAEDR3_RA'], float), np.asarray(j['GAIAEDR3_DEC'], float))
        off = (i - 1) * 0.35
        hot = np.asarray(j['Teff'], float) > 6500
        lo = np.asarray(j['Dist'] - 0 * j['Dist'], float) - np.asarray(j['Dist_lerr'], float)
        ax.errorbar(p1 + off, j['Dist'], yerr=[j['Dist_lerr'], j['Dist_uerr']], fmt='none', ecolor=C[v], elinewidth=1, alpha=0.6, zorder=3)
        ax.scatter(p1[hot] + off, j['Dist'][hot], s=34, marker='^', facecolor=C[v], edgecolor='white', linewidth=0.6, zorder=4)
        ax.scatter(p1[~hot] + off, j['Dist'][~hot], s=30, marker=MARK[v], facecolor=C[v], edgecolor='white', linewidth=0.6,
                   zorder=4, label=LABEL[v])
        r = np.asarray(j['Dist'], float) / jet_dist(p1)
        feh = np.asarray(j['FeH'], float)
        mem = feh < -1.6        # [Fe/H] > -1.6 stars are likely foreground non-members (audit 1.5)
        res[v] = dict(n=int(len(j)),
                      giants=dict(n=int((~hot & mem).sum()), median_ratio=float(np.nanmedian(r[~hot & mem])) if (~hot & mem).any() else None,
                                  ratios=[round(float(x), 2) for x in r[~hot & mem]]),
                      bhb=dict(n=int((hot & mem).sum()), median_ratio=float(np.nanmedian(r[hot & mem])) if (hot & mem).any() else None,
                               ratios=[round(float(x), 2) for x in r[hot & mem]]),
                      table=[dict(name=str(n), date=str(d), phi1=round(float(a), 2), teff=round(float(tt), 0), logg=round(float(g), 2),
                                  feh=round(float(f), 2), dist=round(float(dd), 1), ratio=round(float(rr), 2))
                             for n, d, a, tt, g, f, dd, rr in zip(j['name'], j['date'], p1, j['Teff'], j['logg'], feh, j['Dist'], r)])
    ax.set_xlabel('$\\phi_1$ (Jet stream longitude) [deg]'); ax.set_ylabel('heliocentric distance [kpc]')
    ax.set_ylim(0, 70); ax.legend(fontsize=8.5, loc='upper left', ncol=2)
    ax.set_title('Jet stream distances vs the BHB track (triangles: Teff > 6500 K)')
    ax = axs[1]
    for v in V:
        g = res[v]['giants']['ratios']
        b = res[v]['bhb']['ratios']
        x = list(V).index(v)
        ax.scatter(np.full(len(g), x - 0.12) + np.random.default_rng(1).uniform(-0.05, 0.05, len(g)), g, s=30, marker=MARK[v], facecolor=C[v], edgecolor='white', linewidth=0.6)
        ax.scatter(np.full(len(b), x + 0.12) + np.random.default_rng(2).uniform(-0.05, 0.05, len(b)), b, s=34, marker='^', facecolor=C[v], edgecolor='white', linewidth=0.6)
    ax.axhline(1, color=INK2, lw=0.8, zorder=1)
    ax.axhspan(0.85, 1.15, color=GRID, alpha=0.7, lw=0, zorder=0)
    ax.set_xlim(-0.6, len(V) - 0.4)
    ax.set_xticks(range(len(V))); ax.set_xticklabels([LABEL[v].replace(' ', '\n', 1) for v in V], fontsize=8.5)
    ax.set_ylabel('distance / track'); ax.set_ylim(0.2, 2.2)
    ax.set_title('Jet members: giants (left) | BHBs (right)')
    fig.tight_layout(); fig.savefig(outdir + 'jet_distances.png'); plt.close(fig)
    summ['jet'] = res


def fig_dwarfs(V, outdir, summ):
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.0))
    res = {}
    for k, (grp, lit) in enumerate(LIT.items()):
        ax = axs[k]
        res[grp] = {}
        for i, (v, t) in enumerate(V.items()):
            d = t[(t['cal_group'] == grp) & np.isfinite(np.asarray(t['Dist'], float))]
            y = np.arange(len(d)) + (i - 1) * 0.22
            o = np.argsort(np.asarray(d['name']))
            d = d[o]
            ax.errorbar(d['Dist'], y, xerr=[d['Dist_lerr'], d['Dist_uerr']], fmt=MARK[v], ms=5, color=C[v],
                        mec='white', mew=0.5, elinewidth=1, label=LABEL[v])
            dist = np.asarray(d['Dist'], float); feh = np.asarray(d['FeH'], float)
            res[grp][v] = dict(n=int(len(d)), median_dist=float(np.nanmedian(dist)) if len(d) else None,
                               median_ratio=float(np.nanmedian(dist / lit['d'])) if len(d) else None,
                               median_feh=float(np.nanmedian(feh)) if len(d) else None)
            ax.set_yticks(np.arange(len(d))); ax.set_yticklabels(d['name'], fontsize=7)
        ax.axvline(lit['d'], color=INK2, lw=1.2)
        ax.axvspan(lit['d'] * 0.9, lit['d'] * 1.1, color=GRID, alpha=0.7, lw=0)
        ax.set_xlabel('distance [kpc]')
        ax.set_title('%s (literature %.0f kpc)' % (lit['name'], lit['d']))
    axs[0].legend(fontsize=8.5, loc='lower left')
    fig.tight_layout(); fig.savefig(outdir + 'dwarf_distances.png'); plt.close(fig)
    summ['dwarfs'] = res


def fig_stability(pairs, outdir, summ):
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.0))
    res = {}
    for k, (name, (a, b, col)) in enumerate(pairs.items()):
        m = join(a, b, keys='key', table_names=['a', 'b'])
        ok = np.isfinite(np.asarray(m['Dist_a'], float)) & np.isfinite(np.asarray(m['Dist_b'], float))
        m = m[ok]
        r = np.asarray(m['Dist_b'], float) / np.asarray(m['Dist_a'], float)
        pa = phase_of(Table({c: m[c + '_a'] for c in ['EEP', 'pw_MS', 'pw_RGB', 'pw_CHeB', 'pw_AGB']}))
        pb = phase_of(Table({c: m[c + '_b'] for c in ['EEP', 'pw_MS', 'pw_RGB', 'pw_CHeB', 'pw_AGB']}))
        res[name] = dict(n=int(len(m)), branch_agree=float(np.mean(pa == pb)), frac_dd20=float(np.mean(np.abs(r - 1) > 0.2)),
                         frac_dd30=float(np.mean(np.abs(r - 1) > 0.3)),
                         dfeh_mad=float(1.4826 * np.nanmedian(np.abs(np.asarray(m['FeH_b'] - m['FeH_a'], float)))))
        axs[0].scatter(m['Dist_a'], r, s=22, facecolor=col, edgecolor='white', linewidth=0.6, label='%s (n=%i)' % (name, len(m)), zorder=3)
    axs[0].set_xscale('log'); axs[0].set_yscale('log'); axs[0].axhline(1, color=INK2, lw=0.8)
    axs[0].set_yticks([0.33, 0.5, 0.8, 1, 1.25, 2, 3]); axs[0].set_yticklabels(['0.33', '0.5', '0.8', '1', '1.25', '2', '3'])
    axs[0].yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axs[0].set_ylim(0.3, 3.3); axs[0].set_xlabel('distance, seed 1 [kpc]'); axs[0].set_ylabel('distance seed 2 / seed 1')
    axs[0].legend(fontsize=8.5); axs[0].set_title('seed-to-seed distance reproducibility')
    names = list(res)
    x = np.arange(len(names))
    for j, (key, lab) in enumerate([('branch_agree', 'same dominant phase'), ('frac_dd20', '|Δd/d| > 20%')]):
        vals = [res[n][key] for n in names]
        axs[1].bar(x + (j - 0.5) * 0.36, vals, width=0.34, color=[pairs[n][2] for n in names],
                   alpha=1.0 if j == 0 else 0.45, edgecolor='white', linewidth=2)
        for xi, vv in zip(x + (j - 0.5) * 0.36, vals):
            axs[1].text(xi, vv + 0.02, '%s\n%.0f%%' % (lab, 100 * vv), ha='center', va='bottom', fontsize=7.5, color=INK)
    axs[1].set_xticks(x); axs[1].set_xticklabels(names, fontsize=8.5); axs[1].set_ylim(0, 1.3)
    axs[1].set_ylabel('fraction of stars'); axs[1].set_title('branch agreement and distance changes')
    fig.tight_layout(); fig.savefig(outdir + 'stability.png'); plt.close(fig)
    summ['stability'] = res


def fig_jet_production(outdir, summ, newnights=('b2026_04_25', 'b2026_05_22')):
    """Every Jet-selection spectrum in mage_acat: V0.08 vs the V0.09 production run."""
    acat = Table.read(datadir + 'catalogs/mage_acat.fits')
    acat = acat[s(acat['tdb_selection']) == 'jet']
    acat['key'] = ['%d_%s' % (g, d) for g, d in zip(acat['GAIAEDR3_ID'], acat['date'])]
    base = acat['key', 'name', 'date', 'GAIAEDR3_RA', 'GAIAEDR3_DEC']
    P = {}
    for v in ['V0.08', 'V0.09']:
        path = datadir + 'catalogs/mage_rcat_%s_MSG.fits' % v
        if not os.path.exists(path):
            continue
        r = Table.read(path)
        r['key'] = ['%d_%s' % (g, d) for g, d in zip(r['GAIAEDR3_ID'], r['date'])]
        r = r[[c for c in ['key', 'Teff', 'logg', 'FeH', 'Dist', 'Dist_lerr', 'Dist_uerr', 'FLAG', 'MS_STATUS',
                           'pw_MS', 'pw_RGB', 'pw_CHeB', 'pw_AGB'] if c in r.colnames]]
        t = join(base, r, keys='key', join_type='left')
        P[v] = t[np.isfinite(np.asarray(t['Dist'], float))]
    if 'V0.09' not in P:
        print('no V0.09 mage rcat yet; skipping the Jet production figure'); return
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw=dict(width_ratios=[1.6, 1]))
    ph = np.linspace(-15, 25, 100)
    axs[0].plot(ph, jet_dist(ph), color=INK2, lw=1.4, label='Ferguson+22 BHB track', zorder=2)
    axs[0].fill_between(ph, jet_dist(ph) * 0.9, jet_dist(ph) * 1.1, color=GRID, alpha=0.7, lw=0, zorder=1)
    res = {}
    for i, (v, t) in enumerate(P.items()):
        p1, _ = jet_phi(np.asarray(t['GAIAEDR3_RA'], float), np.asarray(t['GAIAEDR3_DEC'], float))
        off = (i - 0.5) * 0.35
        hot = np.asarray(t['Teff'], float) > 6500
        new = np.isin(s(t['date']), newnights)
        feh = np.asarray(t['FeH'], float)
        r = np.asarray(t['Dist'], float) / jet_dist(p1)
        axs[0].errorbar(p1 + off, t['Dist'], yerr=[t['Dist_lerr'], t['Dist_uerr']], fmt='none', ecolor=C[v], elinewidth=1, alpha=0.5, zorder=3)
        for m_, mk, lab in [(~hot, MARK[v], LABEL[v].replace('V0.09 stratified', 'V0.09 (production)')), (hot, '^', None)]:
            axs[0].scatter(p1[m_] + off, t['Dist'][m_], s=30, marker=mk, facecolor=C[v], edgecolor='white', linewidth=0.6, zorder=4, label=lab)
        mem = feh < -1.6
        axs[1].scatter(feh[~hot], r[~hot], s=30, marker=MARK[v], facecolor=C[v], edgecolor='white', linewidth=0.6, zorder=4)
        axs[1].scatter(feh[hot], r[hot], s=34, marker='^', facecolor=C[v], edgecolor='white', linewidth=0.6, zorder=4)
        res[v] = dict(n=int(len(t)), n_new=int(new.sum()),
                      giants=dict(n=int((~hot & mem).sum()), median_ratio=float(np.nanmedian(r[~hot & mem])) if (~hot & mem).any() else None),
                      bhb=dict(n=int((hot & mem).sum()), median_ratio=float(np.nanmedian(r[hot & mem])) if (hot & mem).any() else None),
                      new_members=dict(n=int((new & mem).sum()), median_ratio=float(np.nanmedian(r[new & mem])) if (new & mem).any() else None),
                      table=[dict(name=str(n), date=str(d), phi1=round(float(a), 2), teff=round(float(tt), 0), logg=round(float(g), 2),
                                  feh=round(float(f), 2), dist=round(float(dd), 1), ratio=round(float(rr), 2), flag=int(fl))
                             for n, d, a, tt, g, f, dd, rr, fl in zip(t['name'], t['date'], p1, t['Teff'], t['logg'], feh, t['Dist'], r, t['FLAG'])])
    axs[0].set_xlabel('$\\phi_1$ (Jet stream longitude) [deg]'); axs[0].set_ylabel('heliocentric distance [kpc]')
    axs[0].set_ylim(0, 70); axs[0].legend(fontsize=8.5, loc='upper left', ncol=2)
    axs[0].set_title('All Jet-selection spectra (triangles: Teff > 6500 K)')
    axs[1].axhline(1, color=INK2, lw=0.8, zorder=1); axs[1].axhspan(0.85, 1.15, color=GRID, alpha=0.7, lw=0, zorder=0)
    axs[1].axvline(-1.6, color=INK2, lw=0.6, ls=':')
    axs[1].set_xlabel('[Fe/H]'); axs[1].set_ylabel('distance / track'); axs[1].set_ylim(0, 2.2)
    axs[1].set_title('distance / track vs [Fe/H]')
    fig.tight_layout(); fig.savefig(outdir + 'jet_production.png'); plt.close(fig)
    summ['jet_production'] = res


def load_mage(versions=('V0.08', 'V0.09')):
    """Full mage acat joined to each version's rcat (left join on Gaia ID + date)."""
    acat = Table.read(datadir + 'catalogs/mage_acat.fits')
    acat['key'] = ['%d_%s' % (g, d) for g, d in zip(acat['GAIAEDR3_ID'], acat['date'])]
    acat['sel'] = s(acat['tdb_selection'])
    base = acat['key', 'name', 'date', 'sel', 'GAIAEDR3_RA', 'GAIAEDR3_DEC']
    P = {}
    for v in versions:
        path = datadir + 'catalogs/mage_rcat_%s_MSG.fits' % v
        if not os.path.exists(path):
            continue
        r = Table.read(path)
        r['key'] = ['%d_%s' % (g, d) for g, d in zip(r['GAIAEDR3_ID'], r['date'])]
        r = r[[c for c in ['key', 'Teff', 'logg', 'FeH', 'Dist', 'Dist_lerr', 'Dist_uerr', 'FLAG', 'MS_STATUS', 'EEP',
                           'GAIAEDR3_PARALLAX', 'GAIAEDR3_PARALLAX_ERROR',
                           'pw_MS', 'pw_RGB', 'pw_CHeB', 'pw_AGB', 'Inst_R'] if c in r.colnames]]
        P[v] = join(base, r, keys='key', join_type='left')
    return P


def fig_gcs(P, outdir, summ):
    """Globular-cluster members: per-star distance / literature and [Fe/H] - literature, per version."""
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    res = {}
    names = list(GCS)
    for i, (v, t) in enumerate(P.items()):
        res[v] = {}
        for k, g in enumerate(names):
            m = t[(t['sel'] == g) & np.isfinite(np.asarray(t['Dist'], float))]
            if not len(m):
                continue
            r = np.asarray(m['Dist'], float) / GCS[g]['d']
            df = np.asarray(m['FeH'], float) - GCS[g]['feh']
            y = k + (i - 0.5) * 0.3 + np.random.default_rng(k).uniform(-0.08, 0.08, len(m))
            kw = dict(s=26, marker=MARK.get(v, 'o'), facecolor=C.get(v, INK2), edgecolor='white', linewidth=0.6, zorder=3)
            axs[0].scatter(r, y, label=LABEL.get(v, v) if k == 0 else None, **kw)
            axs[1].scatter(df, y, **kw)
            res[v][g] = dict(n=int(len(m)), median_ratio=float(np.nanmedian(r)), median_dfeh=float(np.nanmedian(df)),
                             frac_off30=float(np.mean(np.abs(r - 1) > 0.3)))
    for ax in axs:
        ax.set_yticks(range(len(names))); ax.set_yticklabels([GCS[g]['name'] for g in names], fontsize=8.5)
        ax.set_ylim(-0.7, len(names) - 0.3)
    axs[0].axvline(1, color=INK2, lw=1.0, zorder=1); axs[0].axvspan(0.9, 1.1, color=GRID, alpha=0.7, lw=0, zorder=0)
    axs[0].set_xscale('log'); axs[0].set_xlim(0.2, 5)
    axs[0].set_xticks([0.25, 0.5, 1, 2, 4]); axs[0].set_xticklabels(['0.25', '0.5', '1', '2', '4'])
    axs[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    axs[0].set_xlabel('distance / literature (Baumgardt & Vasiliev 2021)'); axs[0].set_title('GC tidal-tail candidates: distances')
    axs[1].axvline(0, color=INK2, lw=1.0, zorder=1); axs[1].set_xlim(-1.5, 1.5)
    axs[1].set_xlabel('[Fe/H] $-$ Harris'); axs[1].set_title('GC tidal-tail candidates: [Fe/H]')
    axs[0].legend(fontsize=8.5, loc='upper right')
    fig.tight_layout(); fig.savefig(outdir + 'gc_calibration.png'); plt.close(fig)
    summ['gcs'] = res


def fig_catalog(P, outdir, summ):
    """Full-catalog V0.09 vs V0.08: distance ratio per selection, and status / FLAG counts."""
    if 'V0.09' not in P or 'V0.08' not in P:
        return
    a, b = P['V0.08'], P['V0.09']
    ok = np.isfinite(np.asarray(a['Dist'], float)) & np.isfinite(np.asarray(b['Dist'], float))
    r = np.asarray(b['Dist'], float) / np.asarray(a['Dist'], float)
    sels = [x for x, n in sorted(zip(*np.unique(np.asarray(a['sel'])[ok], return_counts=True)), key=lambda z: -z[1]) if n >= 5]
    fig, ax = plt.subplots(figsize=(10, 4.4))
    res = {}
    for k, g in enumerate(sels):
        m = ok & (np.asarray(a['sel']) == g)
        x = k + np.random.default_rng(k).uniform(-0.25, 0.25, m.sum())
        ax.scatter(x, r[m], s=12, facecolor=C['V0.09'], edgecolor='white', linewidth=0.4, alpha=0.85, zorder=3)
        med = np.nanmedian(r[m])
        ax.plot([k - 0.32, k + 0.32], [med, med], color=INK, lw=1.6, zorder=4)
        res[g] = dict(n=int(m.sum()), median=float(med), frac_off30=float(np.mean(np.abs(r[m] - 1) > 0.3)))
    ax.axhline(1, color=INK2, lw=0.8, zorder=1)
    ax.set_yscale('log'); ax.set_ylim(0.2, 5)
    ax.set_yticks([0.25, 0.5, 1, 2, 4]); ax.set_yticklabels(['0.25', '0.5', '1', '2', '4'])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks(range(len(sels))); ax.set_xticklabels(sels, rotation=60, ha='right', fontsize=8)
    ax.set_ylabel('distance V0.09 / V0.08'); ax.set_title('full catalog: distance change per selection (bar = median)')
    fig.tight_layout(); fig.savefig(outdir + 'catalog_dist_change.png'); plt.close(fig)
    st = np.asarray(b['MS_STATUS']); st = st[np.isfinite(st.astype(float))].astype(int)
    fl = np.asarray(b['FLAG']); fl = fl[np.isfinite(fl.astype(float))].astype(int)
    res['_status'] = {str(k): int(n) for k, n in zip(*np.unique(st, return_counts=True))}
    res['_flagbits'] = {str(1 << i): int(((fl >> i) & 1).sum()) for i in range(9)}
    res['_n_ok'] = int(ok.sum())
    res['_all'] = dict(median=float(np.nanmedian(r[ok])), frac_off30=float(np.mean(np.abs(r[ok] - 1) > 0.3)))
    summ['catalog'] = res


def fig_parallax(P, outdir, summ, zp=-0.017):
    """Parallax consistency: (plx - zp - 1/Dist) / plx_err for stars with plx/err > 5. Parallax is in the likelihood,
    so this is not independent, but |z| > 3 marks fits that fight their own parallax."""
    fig, ax = plt.subplots(figsize=(10, 3.8))
    res = {}
    bins = np.linspace(-8, 8, 65)
    for v, t in P.items():
        plx = np.asarray(t['GAIAEDR3_PARALLAX'], float) - zp
        err = np.asarray(t['GAIAEDR3_PARALLAX_ERROR'], float)
        d = np.asarray(t['Dist'], float)
        m = np.isfinite(plx) & np.isfinite(d) & (plx / err > 5)
        z = (plx[m] - 1.0 / d[m]) / err[m]
        ax.hist(np.clip(z, -8, 8), bins=bins, histtype='step', lw=1.8, color=C.get(v, INK2), label='%s (n=%i)' % (LABEL.get(v, v), m.sum()))
        res[v] = dict(n=int(m.sum()), median_z=float(np.median(z)) if m.any() else None,
                      frac_abs_gt3=float(np.mean(np.abs(z) > 3)) if m.any() else None,
                      worst=[str(x) for x in s(t['name'])[m][np.argsort(-np.abs(z))[:8]]])
    ax.axvline(0, color=INK2, lw=0.8)
    for x in (-3, 3):
        ax.axvline(x, color=INK2, lw=0.6, ls=':')
    ax.set_xlabel('(parallax $-$ 1/distance) / parallax error   [stars with parallax S/N > 5; clipped at $\\pm$8]')
    ax.set_ylabel('stars'); ax.legend(fontsize=8.5); ax.set_title('parallax consistency of the fitted distances')
    fig.tight_layout(); fig.savefig(outdir + 'parallax_consistency.png'); plt.close(fig)
    summ['parallax'] = res


def runtimes(versions):
    out = {}
    for v in versions:
        logs = glob.glob(datadir + 'logs/cal/%s/fit_*.out' % v)
        tot, n = 0.0, 0
        for f in logs:
            for m in re.finditer(r'RUN TIME: (\d+):(\d+):([\d.]+)', open(f, errors='ignore').read()):
                tot += int(m.group(1)) * 3600 + int(m.group(2)) * 60 + float(m.group(3)); n += 1
        out[v] = dict(nfits=n, core_hours=tot / 3600.0)
    return out


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--outdir', default=datadir + 'plots/cal/report/')
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    cal, R = load(['V0.08', 'V0.09', 'V0.09_s2', 'V0.09_single', 'V0.09_single_s2'])
    V = {k: R[k] for k in ['V0.08', 'V0.09', 'V0.09_single'] if k in R}
    h3 = Table.read(H3RCAT)
    h3 = h3[(h3['FLAG'] == 0)]['GAIAEDR3_ID', 'Teff', 'logg', 'FeH', 'aFe', 'dist_adpt', 'Vrad', 'SNR']
    h3 = h3[np.unique(h3['GAIAEDR3_ID'], return_index=True)[1]]
    for c in list(h3.colnames):
        if c != 'GAIAEDR3_ID':
            h3.rename_column(c, 'h3_' + c)
    summ = {}
    fig_h3(cal, V, h3, a.outdir, summ)
    fig_jet(V, a.outdir, summ)
    fig_dwarfs(V, a.outdir, summ)
    pairs = {}
    if 'V0.09' in R and 'V0.09_s2' in R:
        pairs['V0.09 stratified'] = (R['V0.09'], R['V0.09_s2'], C['V0.09'])
    if 'V0.09_single' in R and 'V0.09_single_s2' in R:
        pairs['V0.09 single'] = (R['V0.09_single'], R['V0.09_single_s2'], C['V0.09_single'])
    if pairs:
        fig_stability(pairs, a.outdir, summ)
    fig_jet_production(a.outdir, summ)
    P = load_mage()
    fig_gcs(P, a.outdir, summ)
    fig_catalog(P, a.outdir, summ)
    fig_parallax(P, a.outdir, summ)
    summ['runtime'] = runtimes(list(R))
    for v, t in R.items():
        if 'MS_STATUS' in t.colnames:
            summ.setdefault('status', {})[v] = {str(k): int(n) for k, n in zip(*np.unique(np.asarray(t['MS_STATUS']).astype(int), return_counts=True))}
        if 'Inst_R' in t.colnames and np.isfinite(np.asarray(t['Inst_R'], float)).any():
            ir = np.asarray(t['Inst_R'], float)
            summ.setdefault('inst_r', {})[v] = dict(median=float(np.nanmedian(ir)), p16=float(np.nanpercentile(ir, 16)), p84=float(np.nanpercentile(ir, 84)))
        if 'chisq_spec' in t.colnames:
            summ.setdefault('chi2nu', {})[v] = float(np.nanmedian(np.asarray(t['chisq_spec'], float) / np.asarray(t['nspecpix'], float)))
    with open(a.outdir + 'summary.json', 'w') as f:
        json.dump(summ, f, indent=1, default=float)
    print(json.dumps(summ, indent=1, default=float)[:6000])
