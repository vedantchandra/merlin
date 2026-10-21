"""
Forward model of LMC debris in the streamsub MW+LMC potential (the potential of 99_mss_orbits.py).

Tracer particles are drawn from an isotropic (quasi-spherical) distribution function in the LMC's own potential,
placed around the LMC at t = -T0 (when it is ~340 kpc out, on first infall), and integrated forward to today in
the time-dependent MW + moving-LMC + reflex potential. The particles stripped by today (LMC-centric energy > 0 or
farther than 30 kpc from the LMC) are the mock debris. Each tracer model is a Plummer sphere; the extended one is
a proxy for an LMC stellar halo / outer disk, the compact one for stars stripped from deeper in.

There is no SMC and the LMC is rigid, so this is a test of where LMC tidal debris *could* be, not a model of the
H I stream (which models make mostly from the SMC).

    python 99_mss2_mock.py [--n 200000] [--t0 3.5] [--scales 5,15]
Output: <datadir>/plots/mss2/mock_lmc_debris.fits (today's phase space + observables of every particle,
`stripped` flag, `scale` of its tracer model).
"""
import argparse
import importlib.util
import os
import sys

import numpy as np
import astropy.units as u
import astropy.coordinates as coord
from astropy.table import Table, vstack

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('msso', os.path.join(HERE, '99_mss_orbits.py'))
msso = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(msso)
mssc, su, agama = msso.mssc, msso.su, msso.agama
OUT = mssc.DATADIR + 'plots/mss2/'


def observables(xv):
    """Galactocentric (n, 6) -> table of observables (MS coordinates, distance, V_GSR, reflex-corrected PMs)."""
    g = coord.SkyCoord(x=xv[:, 0] * u.kpc, y=xv[:, 1] * u.kpc, z=xv[:, 2] * u.kpc,
                       v_x=xv[:, 3] * u.km / u.s, v_y=xv[:, 4] * u.km / u.s, v_z=xv[:, 5] * u.km / u.s,
                       frame=mssc.GALCEN)
    return obs_from_galcen(g)


def obs_from_galcen(g):
    import gala.coordinates as gc
    ic = g.transform_to(coord.ICRS())
    t = Table()
    t['ra'], t['dec'], t['dist'] = ic.ra.deg, ic.dec.deg, ic.distance.to(u.kpc).value
    ms = ic.transform_to(gc.MagellanicStreamNidever08())
    t['L_MS'], t['B_MS'] = ms.L.wrap_at(180 * u.deg).deg, ms.B.deg
    # Galactic-standard-of-rest velocities: zero the solar motion, then read the line-of-sight velocity and PMs
    gsr = coord.SkyCoord(x=g.x, y=g.y, z=g.z, v_x=g.v_x, v_y=g.v_y, v_z=g.v_z, frame=g.frame)
    # reflex-correct by hand: observed velocity of a star at rest in the Galactocentric frame is -v_sun
    rest = coord.SkyCoord(x=g.x, y=g.y, z=g.z, v_x=0 * g.v_x, v_y=0 * g.v_y, v_z=0 * g.v_z,
                          frame=mssc.GALCEN).transform_to(gc.MagellanicStreamNidever08())
    ms_obs = gsr.transform_to(gc.MagellanicStreamNidever08())
    t['V_gsr'] = (ms_obs.radial_velocity - rest.radial_velocity).to(u.km / u.s).value
    t['pmL'] = (ms_obs.pm_L_cosB - rest.pm_L_cosB).to(u.mas / u.yr).value
    t['pmB'] = (ms_obs.pm_B - rest.pm_B).to(u.mas / u.yr).value
    return t


def run_model(O, scale, n, t0):
    potLMC = su._make_lmc_potential()
    dens = agama.Density(type='Plummer', mass=1.0, scaleRadius=scale)
    df = agama.DistributionFunction(type='QuasiSpherical', potential=potLMC, density=dens)
    xv_rel, _ = agama.GalaxyModel(potLMC, df).sample(n)
    tr = O.traj
    t_start = -t0 * su.GYR
    lmc0 = np.array([np.interp(t_start, tr[:, 0], tr[:, k]) for k in range(1, 7)])
    ic = xv_rel + lmc0[None, :]
    orb = agama.orbit(potential=O.pot, ic=ic, timestart=t_start, time=-t_start, trajsize=1, verbose=False)
    xv = np.stack([o[1][-1] for o in orb])
    lmc = tr[-1, 1:7]
    dx, dv = xv[:, :3] - lmc[None, :3], xv[:, 3:] - lmc[None, 3:]
    r = np.linalg.norm(dx, axis=1)
    E = 0.5 * (dv ** 2).sum(1) + potLMC.potential(dx)
    t = observables(xv)
    for k, c in enumerate(['x', 'y', 'z', 'vx', 'vy', 'vz']):
        t[c] = xv[:, k]
    t['r_LMC'], t['E_LMC'] = r, E
    t['r0_LMC'] = np.linalg.norm(xv_rel[:, :3], axis=1)
    t['stripped'] = (E > 0) | (r > 30.0)
    t['scale'] = np.full(len(t), scale)
    return t


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--n', type=int, default=200000)
    p.add_argument('--t0', type=float, default=3.5)
    p.add_argument('--scales', default='5,15')
    a = p.parse_args()
    os.makedirs(OUT, exist_ok=True)
    O = msso.Orbits()
    tabs = []
    for sc in [float(x) for x in a.scales.split(',')]:
        t = run_model(O, sc, a.n, a.t0)
        s = t['stripped']
        far = s & (t['dist'] > 40)
        print('Plummer a=%.0f kpc: %d particles, %d stripped (%.1f%%), %d stripped beyond 40 kpc; '
              'stripped with L_MS<0: %d' % (sc, len(t), s.sum(), 100 * s.mean(), far.sum(),
                                           (s & (t['L_MS'] < 0)).sum()), flush=True)
        tabs.append(t)
    T = vstack(tabs)
    T.meta['T0'] = a.t0
    T.write(OUT + 'mock_lmc_debris.fits', overwrite=True)
    print('wrote', OUT + 'mock_lmc_debris.fits')


if __name__ == '__main__':
    main()
