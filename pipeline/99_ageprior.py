"""
Age-prior sensitivity test: V0.09 (halo prior TruncN(12.5, 1.5) on [8, 14] Gyr for most selections) against
V0.09_young (U[4, 14] for every selection), on the calibration set and the Chandra+23 MSS members.

For every star it summarises three posteriors from the sample files:
  H  the V0.09 fit (as run)
  Y  the V0.09_young fit (as run)
  R  the V0.09_young samples importance-reweighted to the V0.09 prior of that star. MINESweeper's age prior is
     linear in Gyr and unnormalised (-0.5 z^2 inside the bounds), so the reweighting factor is exp(-0.5 z^2) on
     [8, 14] and each stratum's evidence scales by the weighted mean of that factor. If R reproduces H, one broad
     fit can be turned into any narrower population prior afterwards, without refitting.

    python 99_ageprior.py [--outdir <datadir>/plots/ageprior]
"""
import argparse
import json
import os
import warnings

import numpy as np
from astropy.table import Table
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
import msconfig
from calcpars import _read_samples

DATADIR = msconfig.DATADIR
JET_R = np.array([[-0.69798645, 0.61127501, -0.37303856],
                  [-0.62615889, -0.26819784, 0.73211677],
                  [0.34747655, 0.74458900, 0.56995374]])
LIT = {'cra2': 117.5, 'sxt': 86.0}
MSS = [6611869850296545024, 6619464348908375808, 6465479360347429888, 6568195388720305280, 6544712569129986944,
       6477086664083654528, 2633051523542392320, 2601407505880573696, 6495806880338282496, 2392166457384504320,
       2311053770911989504, 2661637550258741376, 6499025043497382272]
C23_D = dict(zip(MSS, [64, 80, 71, 72, 70, 71, 107, 105, 80, 113, 79, 84, 61]))
PARS = ['Dist', 'Age', '[Fe/H]', 'log(g)', 'Teff', 'EEP']


def jet_dist(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    x = JET_R @ np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    phi1 = np.degrees(np.arctan2(x[1], x[0]))
    return 10 ** ((17.45 - 0.014 * phi1) / 5.0 + 1) / 1000.0


def lnprior_age(age, prior):
    """MINESweeper's (unnormalised) age prior, Gyr."""
    if 'uniform' in prior:
        lo, hi = prior['uniform']
        return np.where((age >= lo) & (age <= hi), 0.0, -np.inf)
    lo, hi, mu, sig = prior['tgaussian']
    return np.where((age >= lo) & (age <= hi), -0.5 * ((age - mu) / sig) ** 2, -np.inf)


def wquant(x, w, q=(0.16, 0.5, 0.84)):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    c /= c[-1]
    return np.interp(q, c, x[o])


def posterior(gid, date, version, catalog, target_prior=None, fit_prior=None):
    """Combine a star's strata (as calcpars.combine_strata), optionally reweighting the age prior from
    fit_prior to target_prior. Returns dict of (p16, p50, p84) per parameter, stratum weights, ESS."""
    cfg = msconfig.get_config(version)
    plan = msconfig.strata_plan_path(gid, date, version, catalog)
    if not os.path.exists(plan):
        return None
    planned = json.load(open(plan))['fit']
    thr = 1.5 * cfg['sampler']['delta_logz_final']
    full = float(msconfig.EEP_RANGE[1] - msconfig.EEP_RANGE[0])
    parts, lnZw = [], {}
    for s, a, b in msconfig.strata_list(cfg):
        path = msconfig.samplefile_path(gid, date, version, catalog, s)
        if s not in planned or not os.path.exists(path + '.done'):
            continue
        t = _read_samples(path)
        if t is None or len(t) == 0 or t['delta(log(z))'][-1] > thr:
            continue
        lnZ = float(t['log(z)'][-1])
        lnw = np.array(t['log(wt)']) - lnZ
        age = 10 ** (np.array(t['log(Age)']) - 9.0)
        if target_prior is not None:
            lnr = lnprior_age(age, target_prior) - lnprior_age(age, fit_prior)
            lnr = np.where(np.isfinite(lnr), lnr, -np.inf)
            m = np.max(lnw + lnr)
            if not np.isfinite(m):
                continue
            lnmean = m + np.log(np.sum(np.exp(lnw + lnr - m)))   # log of weighted mean of r (weights sum to 1)
            lnw = lnw + lnr - lnmean
            lnZ = lnZ + lnmean
        lnZw[s] = lnZ + np.log((b - a) / full)
        vals = {p: np.array(t[p], float) for p in PARS if p != 'Age'}
        vals['Dist'] = vals['Dist'] / 1000.0      # sample files store pc
        vals['Age'] = age
        parts.append((s, lnw, vals))
    if not parts:
        return None
    L = np.array([lnZw[s] for s, _, _ in parts])
    W = np.exp(L - L.max())
    W /= W.sum()
    w = np.concatenate([np.exp(lnw) * Wk for (_, lnw, _), Wk in zip(parts, W)])
    w /= w.sum()
    out = {p: wquant(np.concatenate([v[p] for _, _, v in parts]), w) for p in PARS}
    out['pw'] = {s: float(Wk) for (s, _, _), Wk in zip(parts, W)}
    out['ess'] = float(1.0 / np.sum(w ** 2))
    return out


def phase(pw):
    k = max(pw, key=pw.get)
    return k, pw[k]


def collect(catalog, keys, groups, ref_dist):
    cY = msconfig.get_config('V0.09_young')
    cH = msconfig.get_config('V0.09')
    rows = []
    for (gid, date, sel), grp, dref in zip(keys, groups, ref_dist):
        pY, pH = msconfig.age_prior(cY, sel), msconfig.age_prior(cH, sel)
        H = posterior(gid, date, 'V0.09', catalog)
        Y = posterior(gid, date, 'V0.09_young', catalog)
        if H is None or Y is None:
            print('skip %i %s (H %s, Y %s)' % (gid, date, H is not None, Y is not None))
            continue
        R = posterior(gid, date, 'V0.09_young', catalog, target_prior=pH, fit_prior=pY) if pH != pY else Y
        row = dict(gid=gid, date=date, sel=sel, group=grp, dref=dref, same_prior=(pH == pY))
        for tag, P in [('H', H), ('Y', Y), ('R', R)]:
            if P is None:
                continue
            for p in PARS:
                k = p.replace('[Fe/H]', 'FeH').replace('log(g)', 'logg')
                row['%s_%s' % (k, tag)] = P[p][1]
                row['%s_%s_lo' % (k, tag)] = P[p][0]
                row['%s_%s_hi' % (k, tag)] = P[p][2]
            row['phase_' + tag], row['pmax_' + tag] = phase(P['pw'])
            row['ess_' + tag] = P['ess']
        rows.append(row)
    return Table(rows=rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--outdir', default=DATADIR + 'plots/ageprior/')
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # calibration set (cal catalog): Crater 2, Sextans, Jet, H3 overlap
    cal = Table.read(DATADIR + 'catalogs/cal_acat.fits')
    sel = [str(x).strip() for x in cal['tdb_selection']]
    grp = [str(x).strip() for x in cal['cal_group']]
    dref = []
    for r, s_, g in zip(cal, sel, grp):
        if s_ in LIT:
            dref.append(LIT[s_])
        elif s_ == 'jet':
            dref.append(jet_dist(r['GAIAEDR3_RA'], r['GAIAEDR3_DEC']))
        else:
            dref.append(np.nan)
    keys = [(int(g), str(d), s_) for g, d, s_ in zip(cal['GAIAEDR3_ID'], cal['date'], sel)]
    groups = grp
    Tc = collect('cal', keys, groups, dref)

    # H3 reference distances
    try:
        h3 = Table.read('/n/holystore01/LABS/conroy_lab/Lab/h3/catalogs/rcat_V4.0.5.latest_MSG.h5')
        h3 = h3[h3['FLAG'] == 0]
        dh3 = dict(zip(np.array(h3['GAIAEDR3_ID'], np.int64), np.array(h3['dist_adpt'], float)))
        Tc['dref'] = [dh3.get(g, d) if grp_ == 'h3' else d for g, d, grp_ in zip(Tc['gid'], Tc['dref'], Tc['group'])]
    except Exception as e:
        print('H3 reference not loaded:', e)
    Tc.write(args.outdir + 'ageprior_cal.fits', overwrite=True)

    # MSS members (mage catalog)
    acat = Table.read(DATADIR + 'catalogs/mage_acat.fits')
    m = np.isin(acat['GAIAEDR3_ID'], MSS)
    keys = [(int(g), str(d), str(s_).strip()) for g, d, s_ in zip(acat['GAIAEDR3_ID'][m], acat['date'][m],
                                                                  acat['tdb_selection'][m])]
    Tm = collect('mage', keys, ['mss'] * len(keys), [C23_D[k[0]] for k in keys])
    Tm['name'] = [str(acat['name'][(acat['GAIAEDR3_ID'] == g) & (acat['date'] == d)][0]) for g, d in
                  zip(Tm['gid'], Tm['date'])]
    Tm.write(args.outdir + 'ageprior_mss.fits', overwrite=True)

    # ---------------- summary
    summ = {}

    def stats(T, tag, ref='dref'):
        r = T['Dist_' + tag] / T[ref]
        return dict(n=len(T), med=float(np.median(r)), mad=float(1.4826 * np.median(np.abs(r - np.median(r)))))

    print('\n=== calibration set: distance / reference (median, robust scatter)')
    for g in ['cra2', 'sxt', 'jet', 'h3']:
        T = Tc[(Tc['group'] == g) & np.isfinite(Tc['dref'])]
        if len(T) == 0:
            continue
        summ[g] = {t: stats(T, t) for t in ['H', 'Y', 'R']}
        print('%-5s n=%2i  halo prior %.3f (%.3f) | U[4,14] %.3f (%.3f) | reweighted %.3f (%.3f)' % (
            g, len(T), summ[g]['H']['med'], summ[g]['H']['mad'], summ[g]['Y']['med'], summ[g]['Y']['mad'],
            summ[g]['R']['med'], summ[g]['R']['mad']))
        ry = T['Age_Y']
        print('       age U[4,14] posterior median: %s' % np.round(np.percentile(ry, [10, 50, 90]), 1))

    def validate(T, label):
        T = T[~T['same_prior']]
        dr = T['Dist_R'] / T['Dist_H'] - 1
        sig = 0.5 * (T['Dist_H_hi'] - T['Dist_H_lo'])
        z = (T['Dist_R'] - T['Dist_H']) / sig
        ph = np.mean(T['phase_R'] == T['phase_H'])
        print('%s reweighting check (n=%i): D_R/D_H - 1 median %+.3f, scatter %.3f, |z| median %.2f, max %.2f; '
              'same dominant phase %.0f%%; ESS_R median %.0f (min %.0f)' % (
                  label, len(T), np.median(dr), 1.4826 * np.median(np.abs(dr - np.median(dr))),
                  np.median(np.abs(z)), np.max(np.abs(z)), 100 * ph, np.median(T['ess_R']), np.min(T['ess_R'])))
        return dict(n=len(T), dmed=float(np.median(dr)), zmed=float(np.median(np.abs(z))),
                    zmax=float(np.max(np.abs(z))), same_phase=float(ph), ess_med=float(np.median(T['ess_R'])))

    print()
    summ['reweight_cal'] = validate(Tc, 'cal')
    summ['reweight_mss'] = validate(Tm, 'mss')

    # how much does the age posterior learn under U[4,14]? (prior sd = 10/sqrt(12) = 2.9 Gyr)
    w = 0.5 * (Tc['Age_Y_hi'] - Tc['Age_Y_lo'])
    print('\nU[4,14] age posterior half-width (cal): median %.1f Gyr (prior 2.9); <1.5 Gyr for %i/%i' % (
        np.median(w), np.sum(w < 1.5), len(w)))

    print('\n=== MSS members')
    print('%-11s %5s | %5s %5s %5s | %5s %5s | %-9s %-9s | %5s %5s' % (
        'name', 'C23', 'D_H', 'D_Y', 'D_R', 'age_H', 'age_Y', 'ph_H', 'ph_Y', 'FeH', 'logg'))
    for t in Tm:
        print('%-11s %5.0f | %5.0f %5.0f %5.0f | %5.1f %5.1f | %-4s %.2f %-4s %.2f | %5.2f %5.2f' % (
            t['name'], t['dref'], t['Dist_H'], t['Dist_Y'], t['Dist_R'], t['Age_H'], t['Age_Y'], t['phase_H'],
            t['pmax_H'], t['phase_Y'], t['pmax_Y'], t['FeH_Y'], t['logg_Y']))
    for tag in ['H', 'Y']:
        print('D_%s/C23 median %.3f' % (tag, np.median(Tm['Dist_' + tag] / Tm['dref'])))
    summ['mss'] = {t: stats(Tm, t) for t in ['H', 'Y', 'R']}
    json.dump(summ, open(args.outdir + 'ageprior_summary.json', 'w'), indent=1)

    # ---------------- figures
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    C = {'H': '#eb6834', 'Y': '#2a78d6', 'R': '#1baf7a'}
    LAB = {'H': 'halo prior TruncN(12.5,1.5)[8,14]', 'Y': 'U[4,14]', 'R': 'U[4,14] reweighted to halo prior'}

    # fig 1: calibrators, distance ratio vs [Fe/H] for both priors
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    Tg = Tc[np.isfinite(Tc['dref']) & np.isin(Tc['group'], ['cra2', 'sxt', 'jet', 'h3'])]
    mk = {'cra2': 'D', 'sxt': 's', 'jet': 'o', 'h3': '^'}
    for ax, tag in zip(axs, ['H', 'Y']):
        for g in ['h3', 'jet', 'sxt', 'cra2']:
            T = Tg[Tg['group'] == g]
            r = T['Dist_' + tag] / T['dref']
            ax.scatter(T['FeH_' + tag], r, marker=mk[g], s=28, c=C[tag] if g != 'h3' else 'none',
                       edgecolor=C[tag], label='%s (median %.2f)' % (g, np.median(r)) if len(T) else None)
        ax.axhline(1, c='0.4', ls='--', lw=1)
        ax.set_ylim(0.5, 1.6)
        ax.set_xlabel('[Fe/H]')
        ax.set_ylabel('D / reference')
        ax.set_title(LAB[tag])
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(args.outdir + 'cal_dist_vs_prior.png', dpi=150)

    # fig 2: reweighting validation
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2))
    T = Tc[~Tc['same_prior']]
    for ax, (x, y, lab) in zip(axs, [('Dist_H', 'Dist_R', 'distance [kpc]'), ('Age_H', 'Age_R', 'age [Gyr]')]):
        ax.errorbar(T[x], T[y], xerr=[T[x] - T[x + '_lo'], T[x + '_hi'] - T[x]],
                    yerr=[T[y] - T[y + '_lo'], T[y + '_hi'] - T[y]], fmt='o', ms=4, c=C['R'], ecolor='0.75',
                    label='calibration set')
        ax.errorbar(Tm[x], Tm[y], fmt='s', ms=5, c='k', label='MSS members')
        lim = [min(np.min(T[x]), np.min(T[y])) * 0.9, max(np.max(T[x]), np.max(T[y])) * 1.1]
        ax.plot(lim, lim, c='0.4', ls='--', lw=1)
        ax.set_xlabel('%s, fit with halo prior' % lab)
        ax.set_ylabel('%s, U[4,14] fit reweighted' % lab)
        ax.legend(fontsize=8)
    if np.max(T['Dist_H']) / np.min(T['Dist_H']) > 20:
        axs[0].set_xscale('log')
        axs[0].set_yscale('log')
    fig.tight_layout()
    fig.savefig(args.outdir + 'reweight_validation.png', dpi=150)

    # fig 3: MSS L_MS vs r_gal for C23, halo prior, U[4,14]
    rv = Table.read('/n/holystore01/LABS/conroy_lab/Lab/vchandra/sdss5/outskirts/mss/mss_c23_review_V0.09.fits')   # MSS outputs moved to krieg nb/outskirts
    rv = {int(r['gid']): r for r in rv}
    import astropy.coordinates as coord
    import astropy.units as u
    gal = coord.Galactocentric(galcen_distance=8.122 * u.kpc, z_sun=20.8 * u.pc)
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for t in Tm:
        a = acat[(acat['GAIAEDR3_ID'] == t['gid'])][0]
        L = rv[int(t['gid'])]['L_MS']
        rg = {}
        for tag, d in [('C23', t['dref']), ('H', t['Dist_H']), ('Y', t['Dist_Y'])]:
            c = coord.SkyCoord(ra=a['GAIAEDR3_RA'] * u.deg, dec=a['GAIAEDR3_DEC'] * u.deg, distance=d * u.kpc)
            g = c.transform_to(gal)
            rg[tag] = float(np.sqrt(g.x ** 2 + g.y ** 2 + g.z ** 2).to(u.kpc).value)
        ax.plot([L] * 3, [rg['C23'], rg['H'], rg['Y']], c='0.75', lw=1, zorder=0)
        ax.scatter(L, rg['C23'], marker='o', facecolor='w', edgecolor='k', s=55, zorder=2)
        ax.scatter(L, rg['H'], marker='s', c=C['H'], edgecolor='k', s=45, zorder=3)
        ax.scatter(L, rg['Y'], marker='D', c=C['Y'], edgecolor='k', s=45, zorder=3)
    for lab, kw in [('Chandra+23 (published)', dict(marker='o', facecolor='w', edgecolor='k')),
                    ('V0.09, ' + LAB['H'], dict(marker='s', c=C['H'], edgecolor='k')),
                    ('V0.09, ' + LAB['Y'], dict(marker='D', c=C['Y'], edgecolor='k'))]:
        ax.scatter([], [], label=lab, **kw)
    ax.set_xlabel(r'$L_\mathrm{MS}$ [deg]')
    ax.set_ylabel(r'$r_\mathrm{gal}$ [kpc]')
    ax.legend(fontsize=8, loc='upper left')
    ax.set_title('Magellanic Stellar Stream members: effect of the age prior', fontsize=10)
    fig.tight_layout()
    fig.savefig(args.outdir + 'mss_lms_rgal_ageprior.png', dpi=150)
    print('wrote', args.outdir)


if __name__ == '__main__':
    main()
