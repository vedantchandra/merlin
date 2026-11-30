#%% 07_telluric_rv: per-exposure RV zero points from the telluric O2 A and B bands
#
# MagE RVs (MINESweeper Vrad on the 4800-5500 A coadds) scatter by ~3 km/s per epoch against Gaia DR3 and between
# repeat visits, from per-exposure effects (slit centring, residual flexure / wavelength-solution drift). Telluric
# absorption is imprinted on the starlight at the telescope, so it shifts exactly like the stellar lines. For each
# exposure we measure the shift of the O2 A band (7590-7700 A, order 8) and B band (6865-6920 A, order 9) in the
# observatory frame against an empirical template, and subtract it from the stellar RV.
#
#   python 07_telluric_rv.py --build-template          # stack high-S/N hot standards into the template
#   python 07_telluric_rv.py --measure --task i --ntask N   # measure every exposure (SLURM array)
#   python 07_telluric_rv.py --collate                 # per-spectrum shifts -> catalogs/rvtell/spectra_tell.fits
#
# Run after reduction/coadding (00) and before calcpars (04 post) of a telluric-corrected version (V0.11+).
#
# Frames: PypeIt multiplies vacuum wavelengths by VEL_CORR (heliocentric); the observatory frame is wave / VEL_CORR.
# A positive telluric shift v_tell means the exposure's spectrum is redshifted by v_tell relative to the truth, so
# the corrected stellar RV is Vrad - v_tell.

import os
import re
import sys
import glob
import json
import argparse
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack

C_KMS = 299792.458
DATA = Path('/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/data')
CAT = Path('/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/catalogs')
OUT = CAT / 'rvtell'
OUT.mkdir(exist_ok=True)
BANDS = {'A': dict(order=8, lo=7586.0, hi=7700.0, cont=[(7560.0, 7584.0), (7702.0, 7730.0)]),
         'B': dict(order=9, lo=6864.0, hi=6920.0, cont=[(6845.0, 6862.0), (6922.0, 6940.0)])}
DLNL = 1.0e-5                     # log-lambda grid step (3 km/s; MagE 0.7" pixel ~ 11 km/s)
VGRID = np.arange(-40.0, 40.01, 0.25)   # km/s search grid


def nights():
    return sorted(p.name for p in DATA.iterdir() if p.is_dir() and re.match(r'b?\d{4}_\d{2}_\d{2}$', p.name))


def coadd_map():
    """{(night, target): [(spec1d path, obj_id), ...]} from every make_coadd_*.txt."""
    out = {}
    for n in nights():
        for f in glob.glob(str(DATA / n / 'reduced_v0' / 'magellan_mage_A' / 'Science' / 'make_coadd_*.txt')):
            tgt = Path(f).stem[len('make_coadd_'):]
            lines = open(f).read().splitlines()
            path = str(Path(f).parent) + '/'   # stored paths of old nights point at the purged holyscratch
            ex = []
            for l in lines:
                if l.strip().startswith('spec1d_'):
                    p = [x.strip() for x in l.split('|')]
                    ex.append((os.path.join(path, p[0]), p[1]))
            out[(n, tgt)] = ex
    return out


def read_order(spec1d, obj_id, order):
    """(observatory-frame vacuum wavelength, counts, ivar, header info) for one order of one object."""
    with fits.open(spec1d) as h:
        name = '%s-ORDER%04d' % (obj_id, order)
        if name not in h:
            return None
        d = h[name].data; hd = h[name].header
        corr = float(hd.get('VEL_CORR', 1.0))
        w = np.asarray(d['OPT_WAVE'], float); f = np.asarray(d['OPT_COUNTS'], float)
        iv = np.asarray(d['OPT_COUNTS_IVAR'], float); m = np.asarray(d['OPT_MASK'], bool)
        ok = m & (w > 0) & np.isfinite(f) & (iv > 0)
        return w[ok] / corr, f[ok], iv[ok], dict(vel_corr=corr, airmass=float(h[0].header.get('AIRMASS', np.nan)),
                                                  mjd=float(h[0].header.get('MJD', np.nan)))


def normalise(w, f, iv, band):
    """Divide by a straight line through the continuum windows on either side of the band."""
    b = BANDS[band]
    k = np.zeros(len(w), bool)
    for lo, hi in b['cont']:
        k |= (w > lo) & (w < hi)
    if k.sum() < 10:
        return None
    c = np.polyfit(w[k], f[k], 1, w=np.sqrt(iv[k]))
    cont = np.polyval(c, w)
    sel = (w > b['cont'][0][0]) & (w < b['cont'][-1][1]) & (cont > 0)
    return w[sel], f[sel] / cont[sel], iv[sel] * cont[sel] ** 2


def fit_shift(w, f, iv, tmpl_lnl, tmpl_f, band):
    """chi^2 over a velocity grid of f vs (template shifted by v)^a with a free linear continuum; parabolic refinement.
    Returns v, sigma_v (from delta chi^2 = 1 after scaling chi^2/dof to 1), depth power a, chi2/dof."""
    b = BANDS[band]
    k = (w > b['lo']) & (w < b['hi'])
    if k.sum() < 20:
        return None
    x = np.log(w)
    chi = np.full(len(VGRID), np.inf); par = [None] * len(VGRID)
    for i, v in enumerate(VGRID):
        t = np.interp(x - v / C_KMS, tmpl_lnl, tmpl_f, left=1.0, right=1.0)
        t = np.clip(t, 1e-3, None)
        best = (np.inf, None)
        for a in (0.6, 0.8, 1.0, 1.25, 1.5, 2.0):
            mt = t ** a
            A = np.vstack([mt, mt * (w - w.mean())]).T * np.sqrt(iv)[:, None]
            sol, res, *_ = np.linalg.lstsq(A, f * np.sqrt(iv), rcond=None)
            r = np.sum((A @ sol - f * np.sqrt(iv)) ** 2)
            if r < best[0]:
                best = (r, a)
        chi[i] = best[0]; par[i] = best[1]
    j = int(np.argmin(chi))
    if j in (0, len(VGRID) - 1):
        return None
    y0, y1, y2 = chi[j - 1], chi[j], chi[j + 1]
    den = y0 - 2 * y1 + y2
    dv = 0.5 * (y0 - y2) / den * (VGRID[1] - VGRID[0]) if den > 0 else 0.0
    dof = max(len(w) - 4, 1)
    red = y1 / dof
    curv = den / (VGRID[1] - VGRID[0]) ** 2 / 2            # d^2 chi^2 / dv^2 / 2
    sig = np.sqrt(max(red, 1.0) / curv) if curv > 0 else np.nan
    return float(VGRID[j] + dv), float(sig), float(par[j]), float(red)


def build_template(nmax=40):
    """Stack hot (telluric/BHB/A-type) standard exposures with the deepest, cleanest bands; iterate to align."""
    from astropy.table import Table
    r = Table.read(CAT / 'mage_rcat_V0.10_MSG.fits')
    sel = np.char.strip(np.asarray(r['tdb_selection']).astype(str))
    nm = np.char.strip(np.asarray(r['name']).astype(str)); dt = np.char.strip(np.asarray(r['date']).astype(str))
    hot = (sel == 'tell') & (np.asarray(r['Teff']) > 7500) & (np.asarray(r['spec_snr']) > 100)
    cm = coadd_map()
    exps = []
    for n, d in zip(nm[hot], dt[hot]):
        exps += cm.get((d, n), [])
    exps = exps[:nmax]
    out = {}
    for band in BANDS:
        grid = np.arange(np.log(BANDS[band]['cont'][0][0]), np.log(BANDS[band]['cont'][-1][1]), DLNL)
        specs = []
        for f1, obj in exps:
            o = read_order(f1, obj, BANDS[band]['order'])
            if o is None:
                continue
            nn = normalise(*o[:3], band)
            if nn is None:
                continue
            specs.append(np.interp(grid, np.log(nn[0]), nn[1], left=np.nan, right=np.nan))
        S = np.array(specs)
        tmpl = np.nanmedian(S, 0)
        for it in range(3):                               # align each to the stack, re-stack
            shifts, al = [], []
            for s_ in S:
                k = np.isfinite(s_)
                res = fit_shift(np.exp(grid[k]), s_[k], np.full(k.sum(), 1e4), grid, np.nan_to_num(tmpl, nan=1.0), band)
                v = res[0] if res else 0.0
                shifts.append(v)
                al.append(np.interp(grid + v / C_KMS, grid, s_, left=np.nan, right=np.nan))
            shifts = np.array(shifts)
            tmpl = np.nanmedian(np.array(al), 0)
            # zero point: the stack's mean shift is defined as zero
            grid_t = grid
        out[band] = dict(lnl=grid_t.tolist(), f=np.nan_to_num(tmpl, nan=1.0).tolist(), n=len(S),
                         shift_scatter=float(np.std(shifts)))
        print('template %s: %d exposures, scatter of alignment shifts %.2f km/s' % (band, len(S), np.std(shifts)))
    json.dump(out, open(OUT / 'telluric_template.json', 'w'))


def measure(task, ntask):
    """Measure the A- and B-band shifts of every exposure of every catalog spectrum (array task i of N)."""
    T = json.load(open(OUT / 'telluric_template.json'))
    cm = coadd_map()
    keys = sorted(cm)[task::ntask]
    rows = []
    for (n, tgt) in keys:
        for f1, obj in cm[(n, tgt)]:
            row = dict(night=n, target=tgt, spec1d=os.path.basename(f1), obj_id=obj)
            for band in BANDS:
                o = read_order(f1, obj, BANDS[band]['order'])
                res = None
                snr = np.nan
                if o is not None:
                    nn = normalise(*o[:3], band)
                    if nn is not None:
                        k = (nn[0] > BANDS[band]['cont'][0][0]) & (nn[0] < BANDS[band]['cont'][0][1])
                        snr = float(np.median(np.sqrt(nn[2][k]))) if k.any() else np.nan
                        res = fit_shift(*nn, np.array(T[band]['lnl']), np.array(T[band]['f']), band)
                    row['vel_corr'] = o[3]['vel_corr']; row['airmass'] = o[3]['airmass']; row['mjd'] = o[3]['mjd']
                row['v_' + band] = res[0] if res else np.nan
                row['e_' + band] = res[1] if res else np.nan
                row['a_' + band] = res[2] if res else np.nan
                row['chi2_' + band] = res[3] if res else np.nan
                row['snr_' + band] = snr
            rows.append(row)
    Table(rows).write(OUT / ('exposures_%04d.fits' % task), overwrite=True)
    print('task %d: %d spectra, %d exposures' % (task, len(keys), len(rows)))


def collate():
    """Per-spectrum telluric shifts: exposures of a coadd combined with inverse-variance weights, the A and B bands
    combined the same way. Writes catalogs/rvtell/spectra_tell.fits (night, target, v_tell, v_tell_err, v_tell_A,
    v_tell_B, n_exp), which calcpars reads for V0.11+ (msconfig.TELLURIC_TABLE)."""
    E = vstack([Table.read(f) for f in sorted(OUT.glob('exposures_0*.fits'))])
    wA = np.where(np.isfinite(E['v_A']), 1 / np.maximum(E['e_A'], 0.3) ** 2, 0.0)
    wB = np.where(np.isfinite(E['v_B']), 1 / np.maximum(E['e_B'], 0.3) ** 2, 0.0)
    E['v_tell'] = (np.nan_to_num(E['v_A']) * wA + np.nan_to_num(E['v_B']) * wB) / (wA + wB)
    E['e_tell'] = 1 / np.sqrt(wA + wB)
    E.write(OUT / 'exposures_all.fits', overwrite=True)
    g = {}
    for r in E:
        if np.isfinite(r['v_tell']):
            g.setdefault((str(r['night']).strip(), str(r['target']).strip()), []).append(
                (r['v_tell'], r['e_tell'], r['v_A'], r['v_B']))
    rows = []
    for (n, t), v in sorted(g.items()):
        w = np.array([1 / x[1] ** 2 for x in v])
        rows.append((n, t, float(np.sum(w * [x[0] for x in v]) / w.sum()), float(1 / np.sqrt(w.sum())),
                     float(np.nanmean([x[2] for x in v])), float(np.nanmean([x[3] for x in v])), len(v)))
    T = Table(rows=rows, names=['night', 'target', 'v_tell', 'v_tell_err', 'v_tell_A', 'v_tell_B', 'n_exp'])
    T.write(OUT / 'spectra_tell.fits', overwrite=True)
    print('wrote %s: %d spectra; median |v_tell| %.2f km/s, median error %.2f km/s'
          % (OUT / 'spectra_tell.fits', len(T), np.median(np.abs(T['v_tell'])), np.median(T['v_tell_err'])))

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--build-template', action='store_true')
    ap.add_argument('--measure', action='store_true')
    ap.add_argument('--task', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
    ap.add_argument('--ntask', type=int, default=1)
    ap.add_argument('--collate', action='store_true')
    a = ap.parse_args()
    if a.build_template:
        build_template()
    if a.measure:
        measure(a.task, a.ntask)
    if a.collate:
        collate()
