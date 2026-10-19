"""
Orbits and Orphan-Chenab association for the Magellanic Stellar Stream (MSS) sample of 99_mss_candidates.py.

1. Orbits. Every star beyond 50 kpc (V0.10, uniform-age-prior distances) is integrated backwards for 3.5 Gyr in the
   agama MW+LMC potential of the streamsub project (streamutils.build_mw_lmc_potential): PriceWhelan22 MW baryons,
   Vasiliev+21 truncated-NFW halo, a 1.8e11 Msun truncated-NFW LMC moving on its dynamical-friction orbit, and the
   MW reflex acceleration, in the non-inertial MW-centred frame. Each star gets NMC Monte Carlo draws over distance
   (split normal), proper motion (with correlation) and RV. A draw is LMC-bound if, at some time in the integration,
   its LMC-centric energy E = |v - v_LMC|^2 / 2 + Phi_LMC(|x - x_LMC|) is negative while it is inside the LMC's
   Jacobi radius r_J = R (M_LMC / 3 M_MW(<R))^(1/3). (Energy alone counts stars in the LMC's extended halo early on,
   when the LMC is far out and MW tides dominate there.) f_bound is the fraction of bound draws. This replaces C23's
   pericentre test with a direct energy criterion.

2. Orphan-Chenab. The Koposov+2023 (K23) spline measurements (track phi2, distance modulus, observed proper
   motions and V_GSR along phi1, in gala's OrphanKoposov19 frame) are compared with every star. Beyond the last
   tabulated bin (phi1 = 120 deg; K23 spectroscopic members reach 140 deg) the track is extrapolated linearly and the
   match is marked as extrapolated. A star is consistent with the stream when phi2, distance, both proper motions
   and V_GSR all agree within 3 sigma (tolerances listed in TOL).

    python 99_mss_orbits.py [--version V0.10] [--nmc 200] [--outdir <datadir>/plots/mss/]
Run with OMP_NUM_THREADS set to the cores available (agama parallelises over orbits).
"""
import argparse
import importlib.util
import os
import sys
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

# gala 1.6.1 bug: the registered OrphanKoposov19 -> ICRS transform transposes the Newberg+10 (galactic_to_orp)
# matrix instead of the Koposov+19 one, so frame -> sky goes to the wrong place (the forward ICRS -> frame transform is
# right and reproduces K23's phi1/phi2). Re-register the correct inverse.
_R_K19 = np.array([[-0.44761231, -0.08785756, -0.88990128],
                   [-0.84246097, 0.37511331, 0.38671632],
                   [0.29983786, 0.92280606, -0.2419219]])
coord.frame_transform_graph.remove_transform(gc.OrphanKoposov19, coord.ICRS, None)
coord.frame_transform_graph.add_transform(gc.OrphanKoposov19, coord.ICRS,
                                          coord.StaticMatrixTransform(_R_K19.T, gc.OrphanKoposov19, coord.ICRS))

sys.path.insert(0, '/n/home03/vchandra/outerhalo/15_via/streamsub')
import streamutils as su                     # noqa: E402  (agama MW+LMC potential)
import agama                                 # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('mssc', os.path.join(HERE, '99_mss_candidates.py'))
mssc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mssc)

DATADIR = mssc.DATADIR
LMC_CACHE = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/subhalos/streamsub/withlmc'
K23 = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/streams_overview/data/orphan/koposov2023-measurement_tables/fitses/'
TREWIND = -4.0        # Gyr, cached LMC trajectory
TINT = 3.5            # Gyr integrated backwards (inside the cached trajectory)
# Orphan-Chenab match tolerances (1 sigma, added in quadrature with the star's own errors)
TOL = dict(phi2=2.0, dfrac=0.15, pm=0.10, vgsr=15.0)   # deg, fractional distance, mas/yr (+K23 spread), km/s
NSIG = 3.0


# ---------------------------------------------------------------- Monte Carlo draws
def draws(r, n, rng):
    d0, lo, hi = float(r['Dist_U']), float(r['Dist_U_lerr']), float(r['Dist_U_uerr'])
    z = rng.normal(size=n)
    d = np.clip(np.where(z < 0, d0 + z * lo, d0 + z * hi), 1.0, None)
    sa, sd = float(r['GAIAEDR3_PMRA_ERROR']), float(r['GAIAEDR3_PMDEC_ERROR'])
    rho = float(r['GAIAEDR3_PMRA_PMDEC_CORR'])
    rho = rho if np.isfinite(rho) else 0.0
    pm = rng.multivariate_normal([float(r['GAIAEDR3_PMRA']), float(r['GAIAEDR3_PMDEC'])],
                                 [[sa ** 2, rho * sa * sd], [rho * sa * sd, sd ** 2]], size=n)
    vr = rng.normal(float(r['Vrad']), float(r['Vrad_err']), n)
    c = coord.SkyCoord(ra=np.full(n, float(r['GAIAEDR3_RA'])) * u.deg, dec=np.full(n, float(r['GAIAEDR3_DEC'])) * u.deg,
                       distance=d * u.kpc, pm_ra_cosdec=pm[:, 0] * u.mas / u.yr, pm_dec=pm[:, 1] * u.mas / u.yr,
                       radial_velocity=vr * u.km / u.s).transform_to(mssc.GALCEN)
    return np.column_stack([c.x.to(u.kpc).value, c.y.to(u.kpc).value, c.z.to(u.kpc).value,
                            c.v_x.to(u.km / u.s).value, c.v_y.to(u.km / u.s).value, c.v_z.to(u.km / u.s).value])


# ---------------------------------------------------------------- orbits
class Orbits:
    def __init__(self):
        self.pot, self.potMW, self.traj = su.build_mw_lmc_potential(Trewind=TREWIND, cache_dir=LMC_CACHE)
        self.potLMC = su._make_lmc_potential()
        self.mlmc = su._LMC_MASS
        tt = self.traj[:, 0]
        self.lmc = [lambda t, k=k: np.interp(t, tt, self.traj[:, k]) for k in range(1, 7)]

    def run(self, ic, trajsize=351):
        """Backward orbits; returns times [Gyr], r_LMC (n, T), E_LMC (n, T), r_MW (n, T)."""
        o = agama.orbit(potential=self.pot, ic=ic, time=-TINT * su.GYR, trajsize=trajsize, verbose=False)
        t = o[0][0]
        X = np.stack([oi[1] for oi in o])                     # (n, T, 6)
        L = np.stack([f(t) for f in self.lmc], axis=-1)       # (T, 6)
        dx, dv = X[..., :3] - L[None, :, :3], X[..., 3:] - L[None, :, 3:]
        rl = np.linalg.norm(dx, axis=-1)
        E = 0.5 * (dv ** 2).sum(-1) + self.potLMC.potential(dx.reshape(-1, 3)).reshape(rl.shape)
        # LMC Jacobi radius r_J = R (M_LMC / 3 M_MW(<R))^(1/3), with M_MW(<R) = R^2 |F_r| / G at the LMC's position
        R = np.linalg.norm(L[:, :3], axis=1)
        Fr = -(self.potMW.force(L[:, :3]) * L[:, :3]).sum(1) / R
        rJ = R * (self.mlmc / (3 * R ** 2 * Fr / agama.G)) ** (1 / 3.)
        self.rJ = (t / su.GYR, rJ)
        # bound = negative LMC-centric energy while inside the LMC's Jacobi radius
        Eb = np.where(rl < rJ[None, :], E, np.inf)
        return t / su.GYR, rl, Eb, np.linalg.norm(X[..., :3], axis=-1)


def orbit_summary(t, rl, E):
    bound = (E < 0).any(1)
    tlast = np.where(bound, np.array([t[np.where(e < 0)[0][0]] if (e < 0).any() else np.nan for e in E]), np.nan)
    return dict(f_bound=bound.mean(), rLMC_min=np.median(rl.min(1)), rLMC_min_16=np.percentile(rl.min(1), 16),
                rLMC_min_84=np.percentile(rl.min(1), 84),
                t_unbind=np.nanmedian(tlast) if bound.any() else np.nan)


# ---------------------------------------------------------------- Orphan-Chenab (Koposov+2023)
class OrphanTrack:
    """K23 spline measurements vs phi1, linearly extrapolated beyond the tabulated range."""
    def __init__(self):
        def tab(name, col):
            t = Table.read(K23 + name + '.fits')
            return np.asarray(t['phi1'], float), np.asarray(t[col], float)
        self.q = {'phi2': tab('orphan_M_track_bins', 'phi2'), 'dm': tab('orphan_dmrr_bins', 'dm'),
                  'pm1': tab('orphan_pm1_bins', 'pmphi1'), 'pm2': tab('orphan_pm2_bins', 'pmphi2'),
                  'vgsr': tab('orphan_rv_bins', 'rv_gsr')}
        self.lo = max(v[0].min() for v in self.q.values())
        self.hi = min(v[0].max() for v in self.q.values())

    def __call__(self, key, phi1):
        x, y = self.q[key]
        o = np.argsort(x)
        x, y = x[o], y[o]
        phi1 = np.asarray(phi1, float)
        out = np.interp(phi1, x, y)
        lo, hi = phi1 < x[0], phi1 > x[-1]
        out[lo] = y[0] + (phi1[lo] - x[0]) * (y[1] - y[0]) / (x[1] - x[0])
        out[hi] = y[-1] + (phi1[hi] - x[-1]) * (y[-1] - y[-2]) / (x[-1] - x[-2])
        return out

    def dist(self, phi1):
        return 10 ** (self(('dm'), phi1) / 5 - 2)

    def sky(self, phi1):
        c = coord.SkyCoord(phi1=phi1 * u.deg, phi2=self('phi2', phi1) * u.deg, frame=gc.OrphanKoposov19())
        return c

    def sixd(self, phi1):
        """Track points as Galactocentric 6D (for angular momenta)."""
        d = self.dist(phi1)
        c = coord.SkyCoord(phi1=phi1 * u.deg, phi2=self('phi2', phi1) * u.deg, distance=d * u.kpc,
                           pm_phi1_cosphi2=self('pm1', phi1) * u.mas / u.yr, pm_phi2=self('pm2', phi1) * u.mas / u.yr,
                           radial_velocity=np.zeros_like(phi1) * u.km / u.s, frame=gc.OrphanKoposov19())
        # V_GSR -> heliocentric RV: v_gsr = v_helio + v_sun . n_hat
        g = c.transform_to(mssc.GALCEN)
        vsun = mssc.GALCEN.galcen_v_sun.d_xyz.to(u.km / u.s).value
        ic = c.icrs
        n = coord.SkyCoord(ra=ic.ra, dec=ic.dec, frame='icrs').galactic.cartesian.xyz.value
        vr = self('vgsr', phi1) - (vsun[:, None] * n).sum(0)
        c = coord.SkyCoord(phi1=phi1 * u.deg, phi2=self('phi2', phi1) * u.deg, distance=d * u.kpc,
                           pm_phi1_cosphi2=self('pm1', phi1) * u.mas / u.yr, pm_phi2=self('pm2', phi1) * u.mas / u.yr,
                           radial_velocity=vr * u.km / u.s, frame=gc.OrphanKoposov19())
        g = c.transform_to(mssc.GALCEN)
        x = np.array([g.x.value, g.y.value, g.z.value])
        v = np.array([g.v_x.to(u.km / u.s).value, g.v_y.to(u.km / u.s).value, g.v_z.to(u.km / u.s).value])
        return np.cross(x.T, v.T).T / 1e3, g


def orphan_match(t, OT):
    c = coord.SkyCoord(ra=np.asarray(t['GAIAEDR3_RA'], float) * u.deg, dec=np.asarray(t['GAIAEDR3_DEC'], float) * u.deg,
                       distance=np.asarray(t['Dist_U'], float) * u.kpc,
                       pm_ra_cosdec=np.asarray(t['GAIAEDR3_PMRA'], float) * u.mas / u.yr,
                       pm_dec=np.asarray(t['GAIAEDR3_PMDEC'], float) * u.mas / u.yr,
                       radial_velocity=np.asarray(t['Vrad'], float) * u.km / u.s).transform_to(gc.OrphanKoposov19())
    phi1 = c.phi1.wrap_at(180 * u.deg).deg
    out = Table()
    out['phi1'], out['phi2'] = phi1, c.phi2.deg
    out['pm1'], out['pm2'] = c.pm_phi1_cosphi2.value, c.pm_phi2.value
    out['oc_extrap'] = (phi1 < OT.lo) | (phi1 > OT.hi)
    out['dphi2'] = out['phi2'] - OT('phi2', phi1)
    dtr = OT.dist(phi1)
    out['d_track'] = dtr
    out['dfrac'] = np.asarray(t['Dist_U'], float) / dtr - 1
    epm = 0.5 * np.hypot(np.asarray(t['GAIAEDR3_PMRA_ERROR'], float), np.asarray(t['GAIAEDR3_PMDEC_ERROR'], float))
    out['dpm1'] = out['pm1'] - OT('pm1', phi1)
    out['dpm2'] = out['pm2'] - OT('pm2', phi1)
    out['dvgsr'] = np.asarray(t['V_gsr'], float) - OT('vgsr', phi1)
    derr = 0.5 * (np.asarray(t['Dist_U_lerr'], float) + np.asarray(t['Dist_U_uerr'], float)) / np.asarray(t['Dist_U'], float)
    z = np.vstack([out['dphi2'] / TOL['phi2'], out['dfrac'] / np.hypot(TOL['dfrac'], derr),
                   out['dpm1'] / np.hypot(TOL['pm'], epm), out['dpm2'] / np.hypot(TOL['pm'], epm),
                   out['dvgsr'] / TOL['vgsr']])
    out['oc_zmax'] = np.abs(z).max(0)
    out['oc_chi2'] = (z ** 2).sum(0)
    # the stream spans -90 < phi1 < 140 (K23 members); outside it no match is possible
    out['oc_consistent'] = (out['oc_zmax'] < NSIG) & (phi1 > -95) & (phi1 < 145)
    return out


# ---------------------------------------------------------------- figures
def fig_orbits(t, R, path):
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5), gridspec_kw=dict(width_ratios=[1, 1.15]))
    ax = axs[0]
    f = ~t['c23'] & ~t['promising']
    ax.scatter(np.asarray(t['rLMC_min'])[f], np.asarray(t['f_bound'])[f], s=12, c='0.78', lw=0, zorder=0)
    ax.scatter(np.asarray(t['rLMC_min'])[np.asarray(t['other'])], np.asarray(t['f_bound'])[np.asarray(t['other'])],
               **mssc.STYLE['other'])
    for m, st in [(np.asarray(t['c23']), 'c23'), (np.asarray(t['promising']), 'prom')]:
        ax.errorbar(np.asarray(t['rLMC_min'])[m], np.asarray(t['f_bound'])[m],
                    xerr=[np.asarray(t['rLMC_min'] - t['rLMC_min_16'])[m], np.asarray(t['rLMC_min_84'] - t['rLMC_min'])[m]],
                    fmt='none', ecolor='0.6', lw=0.7, zorder=2)
        sc = ax.scatter(np.asarray(t['rLMC_min'])[m], np.asarray(t['f_bound'])[m], c=np.asarray(t['FeH_U'])[m],
                        cmap='viridis', vmin=mssc.FEH_LIM[0], vmax=mssc.FEH_LIM[1], **mssc.STYLE[st])
    ax.set_xscale('log')
    ax.set_xlim(5, 400)
    ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel(r'closest approach to the LMC, last %.1f Gyr [kpc] (median, 16-84%%)' % TINT)
    ax.set_ylabel(r'$f_\mathrm{bound,LMC}$ (fraction of draws with $E_\mathrm{LMC}<0$)')
    ax.set_ylim(-0.04, 1.04)
    mssc.label_promising(ax, t, 'rLMC_min', 'f_bound')
    ax.legend(handles=mssc.legend_handles(ax), fontsize=8, loc='upper right', framealpha=0.9)
    ax = axs[1]
    tt = R['t']
    for m, st, lw in [(np.asarray(t['c23']), 'c23', 1.0), (np.asarray(t['promising']), 'prom', 1.6)]:
        cmap = plt.get_cmap('viridis')
        for r in t[m]:
            col = cmap((r['FeH_U'] - mssc.FEH_LIM[0]) / (mssc.FEH_LIM[1] - mssc.FEH_LIM[0]))
            ax.plot(tt, R['rl_med'][int(r['row'])], c=col, lw=lw, ls='-' if st == 'prom' else '--', alpha=0.95)
    ax.set_yscale('log')
    ax.set_ylim(5, 600)
    ax.set_xlim(-TINT, 0)
    ax.set_xlabel('time [Gyr]')
    ax.set_ylabel(r'distance from the LMC [kpc] (median over draws)')
    ax.plot([], [], c='0.3', ls='--', label='Chandra+23 members')
    ax.plot([], [], c='0.3', ls='-', lw=1.6, label='new promising candidates')
    ax.legend(fontsize=8, loc='lower left')
    cb = fig.colorbar(sc, ax=axs, pad=0.01, fraction=0.03)
    cb.set_label('[Fe/H] (V0.10, U[4,14] age prior)')
    fig.suptitle('Orbits in the MW+LMC potential (agama, LMC 1.8e11 Msun with dynamical friction and MW reflex)',
                 fontsize=11)
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def fig_orphan(t, OT, path):
    # elsewhere the stream is at 17-50 kpc, inside the 50 kpc sample cut; only the far southern end overlaps
    ph = np.linspace(-100, -20, 161)
    ext = (ph < OT.lo) | (ph > OT.hi)
    fig, axs = plt.subplots(4, 1, figsize=(11, 11.5), sharex=True)
    m_all = np.ones(len(t), bool)
    for ax, key, trk, ylab in [
            (axs[0], 'oc_phi2', OT('phi2', ph), r'$\phi_2$ [deg]'),
            (axs[1], 'Dist_U', OT.dist(ph), r'$d_U$ [kpc]'),
            (axs[2], 'oc_pm1', OT('pm1', ph), r'$\mu_{\phi_1}$ (observed) [mas/yr]'),
            (axs[3], 'V_gsr', OT('vgsr', ph), r'$V_\mathrm{GSR}$ [km/s]')]:
        ax.plot(ph[~ext], trk[~ext], c='C3', lw=2.2, zorder=1, label='Orphan-Chenab (Koposov+23)')
        ax.plot(ph[ext], trk[ext], c='C3', lw=1.6, ls=':', zorder=1, label='linear extrapolation')
        sc = mssc.plot_points(ax, t, 'oc_phi1', key)
        oc = np.asarray(t['oc_consistent'])
        if oc.any():
            ax.scatter(np.asarray(t['oc_phi1'])[oc], np.asarray(t[key])[oc], s=170, facecolor='none',
                       edgecolor='C3', lw=1.6, zorder=6)
        ax.set_ylabel(ylab)
        ax.axvspan(-100, OT.lo, color='C3', alpha=0.05, zorder=-2)
    axs[0].set_ylim(-35, 60)
    axs[1].set_ylim(20, 170)
    axs[2].set_ylim(-1.5, 3.5)
    axs[3].set_ylim(-260, 160)
    axs[3].set_xlim(-100, -25)
    axs[3].set_xlabel(r'$\phi_1$ (Orphan, Koposov+19 frame) [deg]')
    h = mssc.legend_handles(axs[0]) + axs[0].get_legend_handles_labels()[0][:2]
    h.append(axs[0].scatter([], [], s=170, facecolor='none', edgecolor='C3', lw=1.6,
                            label=r'consistent with the stream (all within %.0f$\sigma$)' % NSIG))
    axs[0].legend(handles=h, fontsize=8, ncol=3, loc='lower left', bbox_to_anchor=(0, 1.02), framealpha=0.9)
    fig.suptitle('Orphan-Chenab far (southern) end vs the MagE $d_U > 50$ kpc sample; shaded = beyond the last '
                 'K23 bin', fontsize=10, y=0.995)
    cb = fig.colorbar(sc, ax=axs, pad=0.01, fraction=0.025)
    cb.set_label('[Fe/H] (V0.10, U[4,14] age prior)')
    fig.savefig(path, dpi=160, bbox_inches='tight')
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--version', default='V0.10')
    p.add_argument('--nmc', type=int, default=200)
    p.add_argument('--outdir', default=DATADIR + 'plots/mss/')
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    t = mssc.load(a.version)
    t['row'] = np.arange(len(t))
    print('%i stars with d_U > 50 kpc; integrating %i draws each for %.1f Gyr' % (len(t), a.nmc, TINT))

    O = Orbits()
    rng = np.random.default_rng(42)
    summ, rl_med = [], []
    for i, r in enumerate(t):
        tt, rl, E, rmw = O.run(draws(r, a.nmc, rng))
        summ.append(orbit_summary(tt, rl, E))
        rl_med.append(np.median(rl, 0))
        if i % 50 == 0:
            print('  %i/%i' % (i, len(t)))
            sys.stdout.flush()
    for k in summ[0]:
        t[k] = [s_[k] for s_ in summ]
    R = dict(t=tt, rl_med=np.array(rl_med))

    OT = OrphanTrack()
    M = orphan_match(t, OT)
    for c in M.colnames:
        t['oc_' + c if not c.startswith('oc_') else c] = M[c]

    # Orphan-Chenab track in the coordinates of the candidate figures (MS sky, distance, angular momenta)
    ph = np.arange(-90.0, 146.0, 2.0)
    Ltr, _ = OT.sixd(ph)
    sky = OT.sky(ph).icrs
    Lms, Bms = mssc.lms(sky.ra.deg, sky.dec.deg)
    track = dict(phi1=ph, L_MS=Lms, B_MS=Bms, Dist_U=OT.dist(ph), LX_U=Ltr[0], LY_U=Ltr[1], LZ_U=Ltr[2],
                 extrap=(ph < OT.lo) | (ph > OT.hi))
    Table(track).write(a.outdir + 'orphan_chenab_track_K23.fits', overwrite=True)

    cols = ['name', 'GAIAEDR3_ID', 'c23', 'promising', 'other', 'Dist_U', 'FeH_U', 'aFe_U', 'LX_U', 'LY_U', 'LZ_U',
            'V_gsr', 'L_MS', 'B_MS', 'f_bound', 'rLMC_min', 'rLMC_min_16', 'rLMC_min_84', 't_unbind', 'oc_phi1',
            'oc_phi2', 'oc_dphi2', 'oc_d_track', 'oc_dfrac', 'oc_dpm1', 'oc_dpm2', 'oc_dvgsr', 'oc_zmax', 'oc_chi2',
            'oc_extrap', 'oc_consistent']
    T = t[cols]
    T.write(a.outdir + 'mss_orbits_%s_U.fits' % a.version, overwrite=True)

    print('\nf_bound: C23 members median %.2f (min %.2f); promising median %.2f; other %.2f; field %.2f'
          % (np.median(T['f_bound'][T['c23']]), np.min(T['f_bound'][T['c23']]),
             np.median(T['f_bound'][T['promising']]), np.median(T['f_bound'][T['other']]),
             np.median(T['f_bound'][~T['c23'] & ~T['promising'] & ~T['other']])))
    hi = T['f_bound'] > 0.5
    print('stars with f_bound > 0.5: %i (C23 %i, promising %i, other %i, field %i)'
          % (hi.sum(), (hi & T['c23']).sum(), (hi & T['promising']).sum(), (hi & T['other']).sum(),
             (hi & ~T['c23'] & ~T['promising'] & ~T['other']).sum()))
    print('\n%-11s %-5s %6s %6s %6s %6s | %6s %6s %6s %6s %6s %6s %5s %s' % (
        'name', 'cls', 'fbound', 'rmin', 'tunb', 'd_U', 'phi1', 'dphi2', 'd/dtr', 'dpm1', 'dpm2', 'dVgsr', 'zmax', 'OC'))
    order = np.argsort(-T['f_bound'])
    for r in T[order]:
        cls = 'C23' if r['c23'] else ('PROM' if r['promising'] else ('other' if r['other'] else ''))
        if not (cls or r['f_bound'] > 0.3 or r['oc_consistent']):
            continue
        print('%-11s %-5s %6.2f %6.0f %6.2f %6.0f | %6.0f %6.1f %6.2f %6.2f %6.2f %6.0f %5.1f %s%s' % (
            r['name'], cls, r['f_bound'], r['rLMC_min'], r['t_unbind'], r['Dist_U'], r['oc_phi1'], r['oc_dphi2'],
            1 + r['oc_dfrac'], r['oc_dpm1'], r['oc_dpm2'], r['oc_dvgsr'], r['oc_zmax'],
            'YES' if r['oc_consistent'] else '', ' (extrap)' if r['oc_extrap'] else ''))
    fig_orbits(t, R, a.outdir + 'mss_orbits_%s_U.png' % a.version)
    fig_orphan(t, OT, a.outdir + 'mss_orphan_%s_U.png' % a.version)
    # the 99_mss_candidates figures, redrawn with the Orphan-Chenab track
    CL = mssc.clouds_L()
    mssc.fig_angmom(t, CL, a.outdir + 'mss_angmom_%s_U.png' % a.version, track=track)
    mssc.fig_sky(t, CL, a.outdir + 'mss_sky_%s_U.png' % a.version, track=track)
    print('wrote', a.outdir)


if __name__ == '__main__':
    main()
