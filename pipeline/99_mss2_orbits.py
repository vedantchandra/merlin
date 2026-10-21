"""
Orbits for the MSS re-analysis parent sample (99_mss2_sample.py) in the streamsub MW+LMC potential
(99_mss_orbits.Orbits), NMC Monte Carlo draws per star integrated TINT = 3.5 Gyr back.

Statistics per star
  f_bound      fraction of draws with LMC-centric energy < 0 while inside the LMC Jacobi radius r_J(t) (as in
               99_mss_orbits.py)
  f_bound2     the same inside 2 r_J (looser; sensitivity to the LMC mass / tidal-radius definition)
  f_close      fraction of draws that come within 30 kpc of the LMC with a relative speed below the LMC escape
               speed there (a capture-like criterion that does not use r_J)
  rLMC_min     median closest approach to the LMC [kpc] (16/84 percentiles), and the time of closest approach
  dv_min       median relative speed at closest approach [km/s]
The central orbit (point estimates) of every star over the last TPLOT Gyr is saved for the sky plots, together
with the LMC trajectory and a test-particle SMC orbit.

    python 99_mss2_orbits.py [--nmc 100]
Outputs: <datadir>/plots/mss2/mss2_orbits.fits, mss2_orbit_tracks.npz
"""
import argparse
import importlib.util
import os

import numpy as np
import astropy.units as u
import astropy.coordinates as coord
from astropy.table import Table

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('msso', os.path.join(HERE, '99_mss_orbits.py'))
msso = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(msso)
mssc, su, agama = msso.mssc, msso.su, msso.agama
OUT = mssc.DATADIR + 'plots/mss2/'
TPLOT = 2.0           # Gyr of past orbit kept for plots
NT = 351              # trajectory samples over TINT


def f(t, c):
    return np.asarray(t[c], float)


def ics(t, n, rng, central=False):
    """(len(t) * n, 6) Galactocentric initial conditions; central=True gives the point estimates (n = 1)."""
    m = len(t)
    if central:
        n = 1
        d, pmra, pmdec, vr = [f(t, c)[:, None] for c in ['Dist_U', 'pmra', 'pmdec', 'Vrad']]
    else:
        z = rng.normal(size=(m, n))
        d0, lo, hi = f(t, 'Dist_U')[:, None], f(t, 'Dist_U_lerr')[:, None], f(t, 'Dist_U_uerr')[:, None]
        d = np.clip(np.where(z < 0, d0 + z * lo, d0 + z * hi), 1.0, None)
        sa, sd, rho = f(t, 'pmra_err')[:, None], f(t, 'pmdec_err')[:, None], np.nan_to_num(f(t, 'pm_corr'))[:, None]
        z1, z2 = rng.normal(size=(m, n)), rng.normal(size=(m, n))
        pmra = f(t, 'pmra')[:, None] + sa * z1
        pmdec = f(t, 'pmdec')[:, None] + sd * (rho * z1 + np.sqrt(1 - rho ** 2) * z2)
        vr = f(t, 'Vrad')[:, None] + f(t, 'Vrad_err')[:, None] * rng.normal(size=(m, n))
    ra, dec = np.repeat(f(t, 'ra')[:, None], n, 1), np.repeat(f(t, 'dec')[:, None], n, 1)
    c = coord.SkyCoord(ra=ra.ravel() * u.deg, dec=dec.ravel() * u.deg, distance=d.ravel() * u.kpc,
                       pm_ra_cosdec=pmra.ravel() * u.mas / u.yr, pm_dec=pmdec.ravel() * u.mas / u.yr,
                       radial_velocity=vr.ravel() * u.km / u.s).transform_to(mssc.GALCEN)
    return np.column_stack([c.x.to(u.kpc).value, c.y.to(u.kpc).value, c.z.to(u.kpc).value,
                            c.v_x.to(u.km / u.s).value, c.v_y.to(u.km / u.s).value, c.v_z.to(u.km / u.s).value])


class Orbits2(msso.Orbits):
    def run_full(self, ic):
        o = agama.orbit(potential=self.pot, ic=ic, time=-msso.TINT * su.GYR, trajsize=NT, verbose=False)
        t = o[0][0]
        X = np.stack([oi[1] for oi in o])
        L = np.stack([fn(t) for fn in self.lmc], axis=-1)
        dx, dv = X[..., :3] - L[None, :, :3], X[..., 3:] - L[None, :, 3:]
        rl = np.linalg.norm(dx, axis=-1)
        phi = self.potLMC.potential(dx.reshape(-1, 3)).reshape(rl.shape)
        E = 0.5 * (dv ** 2).sum(-1) + phi
        R = np.linalg.norm(L[:, :3], axis=1)
        Fr = -(self.potMW.force(L[:, :3]) * L[:, :3]).sum(1) / R
        rJ = R * (self.mlmc / (3 * R ** 2 * Fr / agama.G)) ** (1 / 3.)
        vrel = np.linalg.norm(dv, axis=-1)
        return t / su.GYR, X, rl, E, phi, rJ, vrel


def stats(tt, rl, E, phi, rJ, vrel):
    b1 = ((E < 0) & (rl < rJ[None, :])).any(1)
    b2 = ((E < 0) & (rl < 2 * rJ[None, :])).any(1)
    vesc = np.sqrt(2 * np.abs(phi))
    cl = ((rl < 30.0) & (vrel < vesc)).any(1)
    imin = np.argmin(rl, 1)
    rmin = rl[np.arange(len(rl)), imin]
    return dict(f_bound=b1.mean(), f_bound2=b2.mean(), f_close=cl.mean(), rLMC_min=np.median(rmin),
                rLMC_min_16=np.percentile(rmin, 16), rLMC_min_84=np.percentile(rmin, 84),
                t_min=np.median(tt[imin]), dv_min=np.median(vrel[np.arange(len(rl)), imin]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--nmc', type=int, default=100)
    p.add_argument('--chunk', type=int, default=40)
    a = p.parse_args()
    T = Table.read(OUT + 'mss2_parent.fits')
    O = Orbits2()
    rng = np.random.default_rng(11)
    res = {k: np.full(len(T), np.nan) for k in ['f_bound', 'f_bound2', 'f_close', 'rLMC_min', 'rLMC_min_16',
                                                 'rLMC_min_84', 't_min', 'dv_min']}
    for i0 in range(0, len(T), a.chunk):
        s = T[i0:i0 + a.chunk]
        ic = ics(s, a.nmc, rng)
        tt, X, rl, E, phi, rJ, vrel = O.run_full(ic)
        for j in range(len(s)):
            sl = slice(j * a.nmc, (j + 1) * a.nmc)
            for k, v in stats(tt, rl[sl], E[sl], phi[sl], rJ, vrel[sl]).items():
                res[k][i0 + j] = v
        if (i0 // a.chunk) % 10 == 0:
            print('  %d/%d' % (i0 + len(s), len(T)), flush=True)
    out = Table({'GAIAEDR3_ID': T['GAIAEDR3_ID']})
    for k, v in res.items():
        out[k] = v
    out.write(OUT + 'mss2_orbits.fits', overwrite=True)

    # central orbits for the plots (last TPLOT Gyr), the LMC, and a test-particle SMC
    keep = None
    tracks = []
    for i0 in range(0, len(T), 500):
        tt, X, *_ = O.run_full(ics(T[i0:i0 + 500], 1, rng, central=True))
        keep = tt >= -TPLOT
        tracks.append(X[:, keep, :3].astype(np.float32))
    tracks = np.concatenate(tracks)
    lmc = np.stack([fn(tt[keep] * su.GYR) for fn in O.lmc], axis=-1)
    smc0 = mssc.CLOUDS['SMC']
    sc = coord.SkyCoord(ra=smc0[0] * u.deg, dec=smc0[1] * u.deg, distance=smc0[2] * u.kpc,
                        pm_ra_cosdec=smc0[3] * u.mas / u.yr, pm_dec=smc0[4] * u.mas / u.yr,
                        radial_velocity=smc0[5] * u.km / u.s).transform_to(mssc.GALCEN)
    ic_s = np.array([[sc.x.to(u.kpc).value, sc.y.to(u.kpc).value, sc.z.to(u.kpc).value,
                      sc.v_x.to(u.km / u.s).value, sc.v_y.to(u.km / u.s).value, sc.v_z.to(u.km / u.s).value]])
    _, Xs, *_ = O.run_full(ic_s)
    np.savez_compressed(OUT + 'mss2_orbit_tracks.npz', t=tt[keep], xyz=tracks, gaia=np.asarray(T['GAIAEDR3_ID']),
                        lmc=lmc[:, :3], smc=Xs[0, keep, :3])
    c = np.asarray(T['c23'])
    print('f_bound: C23 median %.2f; f_bound2 %.2f; f_close %.2f' % (np.median(res['f_bound'][c]),
                                                                   np.median(res['f_bound2'][c]),
                                                                   np.median(res['f_close'][c])))
    print('wrote', OUT + 'mss2_orbits.fits')


if __name__ == '__main__':
    main()
