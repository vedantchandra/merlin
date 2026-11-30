#%% MagE V0.11: reliable field outer-halo giants (minimal working example)
import numpy as np
import matplotlib.pyplot as plt
from astropy.table import Table

plt.style.use('~/vedant.mplstyle')

rcat = Table.read('/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/catalogs/mage_rcat_V0.11_MSG.fits')

#%% the clean block
sel = np.char.strip(np.asarray(rcat['tdb_selection']).astype(str))

survey = np.isin(sel, ['d80', 'd90', 'd100'])               # distant-giant survey targets only
fit_ok = rcat['MS_STATUS'] == 0                             # fit finished
unique = rcat['dup'] != 2                                   # one row per star
good = (rcat['FLAG'] & (2 | 8 | 16 | 512 | 1024)) == 0      # no Vrad wall, bad chi2, collapsed posterior, bad
                                                            # age reweighting, missing telluric RV correction
giant = (rcat['pw_MS'] < 0.5) & (rcat['R_gal'] > 15)        # drop nearby dwarfs
sgr = rcat['Sgr_FLAG'] == 1                                 # untargeted Sgr debris

clean = survey & fit_ok & unique & good & giant             # all reliable distant giants (Sgr included)
field = clean & ~sgr                                        # field halo: Sgr removed
# For population statistics (MDF, gradients) also require R_gal > 50 kpc: inside that, the d* lists leaked
# metal-rich giants whose targeting distances were overestimated. RV errors: use Vrad_err_tot, not Vrad_err.

halo = rcat[clean]
print('clean: %i stars, field halo: %i (%i Sgr removed)' % (clean.sum(), field.sum(), (clean & sgr).sum()))
halo.write('/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/catalogs/mage_halo_V0.11.fits', overwrite=True)

#%% figure: [Fe/H] vs R_gal and the sky
R, feh = np.asarray(halo['R_gal']), np.asarray(halo['FeH'])
s = np.asarray(halo['Sgr_FLAG'] == 1)
x = -((np.asarray(halo['L']) + 180) % 360 - 180)  # l increasing to the left
y = np.asarray(halo['B'])

fig = plt.figure(figsize=(20, 7.5))
gs = fig.add_gridspec(1, 2, width_ratios=[1, 2.05], wspace=0.08)
ax = fig.add_subplot(gs[0])
sky = fig.add_subplot(gs[1], projection='mollweide')

ax.errorbar(R, feh, xerr=np.asarray(halo['R_gal_err']), yerr=np.asarray(halo['FeH_err']),
            fmt='none', ecolor='0.8', elinewidth=0.8, zorder=0)
for m, lab, mk, c in [(~s, 'halo', 'o', '0.35'), (s, 'Sgr', 's', '#7570b3')]:
    kw = dict(marker=mk, s=45, facecolor=c, edgecolor='k', lw=0.6)
    ax.scatter(R[m], feh[m], label='%s (%i)' % (lab, m.sum()), **kw)
    sky.scatter(np.radians(x[m]), np.radians(y[m]), **kw)

ax.set_box_aspect(1)
ax.set_xscale('log')
ax.set_xlim(14, 220)
ax.set_ylim(-3.6, 0.1)
ax.set_xticks([20, 50, 100, 200])
ax.set_xticklabels(['20', '50', '100', '200'])
ax.set_xlabel(r'$R_{\rm gal}$ [kpc]')
ax.set_ylabel(r'[Fe/H]')
ax.legend(loc='lower left', fontsize=15, handletextpad=0.2)

xt = np.arange(-150, 151, 60)
sky.set_xticks(np.radians(xt))
sky.set_xticklabels([r'$%i^\circ$' % ((-v) % 360) for v in xt], fontsize=14)
sky.set_yticks(np.radians(np.arange(-60, 61, 30)))
sky.set_yticklabels([r'$%i^\circ$' % v for v in np.arange(-60, 61, 30)], fontsize=14)
sky.grid(color='0.85', lw=0.6)
sky.tick_params(which='both', direction='out', top=False, right=False)
sky.text(0.0, 0.0, r'Galactic $(\ell, b)$', transform=sky.transAxes, fontsize=18, va='bottom')

fig.savefig('/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/plots/mwe/mwe_halo.png', dpi=110)
plt.show()
