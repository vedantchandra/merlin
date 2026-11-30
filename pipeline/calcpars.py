from astropy.table import Table, vstack
import numpy as np
import sys,os,argparse,glob,json
from quantiles import quantile

from scipy import constants
speedoflight = constants.c / 1000.0

specNN = '/n/home03/vchandra/software/MS_files/NN/R12K/modV0_spec_LinNet_R12K_WL445_565.h5' # CHANGE THES
contNN = '/n/home03/vchandra/software/MS_files/NN/R12K/modV0_cont_LinNet_R12K_WL445_565.h5' #'msdata/lowres/YSTANN_4000_7000_cont.h5' # FIT CONTINUUM_NORMALIZED
photNN = '/n/home03/vchandra/software/MS_files/VARRV/'
MISTgrid = '/n/home03/vchandra/software/MS_files/MIST_2.0_spot_EEPtrk_small.h5'
datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
outdir = datadir
NNtype = 'LinNet'
SBlib = '/n/home03/vchandra/software/MS_files/CKC/ckc_R500.h5'

from minesweeper import genmod

from getdata import getdata
from phaseafy import phaseafy
import msconfig

fwhm_sigma = 2.0*np.sqrt(2.0*np.log(2.0))

photbands = ({
    'GAIAEDR3_G':'GaiaEDR3_G',
    'GAIAEDR3_BP':'GaiaEDR3_BP',
    'GAIAEDR3_RP':'GaiaEDR3_RP',
    'PS_G':'PS_g',
    'PS_R':'PS_r',
    'PS_I':'PS_i',
    'PS_Z':'PS_z',
    'PS_Y':'PS_y',
    'TMASS_J':'2MASS_J',
    'TMASS_H':'2MASS_H',
    'TMASS_K':'2MASS_Ks',
    'UNWISE_W1':'WISE_W1',
    'UNWISE_W2':'WISE_W2',
    'SDSS_U':'SDSS_u',
    'SDSS_G':'SDSS_g',
    'SDSS_R':'SDSS_r',
    'SDSS_I':'SDSS_i',
    'SDSS_Z':'SDSS_z',
    })

usedbands_i = list(photbands.keys())
usedbands = [photbands[x] for x in usedbands_i]

# one GenMod per LSF convention, so chi2_spec is computed with the LSF the fit used
_GM = {}
def get_GM(lsf_mode):
    if lsf_mode not in _GM:
        GM = genmod.GenMod(lsf_mode=lsf_mode)
        GM._initspecnn(nnpath=specNN, NNtype=NNtype, Cnnpath=contNN)
        GM._initphotnn(usedbands, nnpath=photNN)
        _GM[lsf_mode] = GM
    return _GM[lsf_mode]

NONPARS = ['Iter','Agewgt','log(lk)','log(vol)','log(wt)','h','nc','log(z)','delta(log(z))','Pr','stratum_idx',
           'Pr_fit','log(wt_fit)']

# parameters also summarised under the fit prior (suffix _U) when a version reports a reweighted prior (V0.10)
UPARS = {'Dist': 'Dist', 'Age': 'Age', 'EEP': 'EEP', 'Teff': 'Teff', 'log(g)': 'logg', '[Fe/H]': 'FeH',
         '[a/Fe]': 'aFe', 'initial_Mass': 'initMass'}

def bfspec(specdata,bf,GM=None,errscale=1.0):
    """chi2 of the model at the labels in bf. bf['Inst_R'], if finite, scales the LSF array."""
    if GM is None:
        GM = get_GM('legacy')
    wresl = specdata['wresl']
    if np.isfinite(bf.get('Inst_R', np.nan)):
        wresl = wresl * bf['Inst_R']
    flux = specdata['flux']
    eflux = errscale / np.sqrt(specdata['ivar'])

    ii = 0
    for x in bf.keys():
        if ('pc_' in x) and ('err' not in x):
            ii += 1

    bfpars = [bf['Teff'],bf['log(g)'],bf['[Fe/H]'],bf['[a/Fe]'],bf['Vrad'],bf['Vrot'],np.nan,wresl]
    bfpcpars = [bf['pc_{}'.format(x)] for x in range(ii)]
    bfmod = GM.genspec(bfpars + bfpcpars,outwave=specdata['wave'],modpoly=True)
    bfflux = bfmod[1]

    chisq_spec = float(np.nansum(((bfflux - flux) / eflux)**2))
    nspecpix = len(bfflux)
    snr = np.median(flux / (1.0 / np.sqrt(specdata['ivar'])))
    return chisq_spec,nspecpix,snr

def bfphot(phdata,bf,GM=None):
    if GM is None:
        GM = get_GM('legacy')

    phot = {}
    usedphot = {}
    for pp in usedbands_i:
        if ((phdata[pp] > 5.0) &
            (phdata[pp] < 90.0) & 
            (np.abs(phdata[pp+'_ERR']) < 90.0) & 
            ~np.isnan(phdata[pp]) & 
            ~np.isnan(phdata[pp+'_ERR'])
            ):
            filtersys = photbands[pp].split('_')[0]
            filtername = photbands[pp].split('_')[1]

            if filtersys == 'PS':
                if phdata[pp] <= 14.0:
                    continue
                photdata = phdata[pp]
                photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.02**2.0)))
            elif filtersys == '2MASS':
                if phdata[pp] <= 5.0:
                    continue
                photdata = phdata[pp]
                photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.05**2.0)))
            elif (filtersys == 'WISE') or (filtersys == 'UNWISE'):
                if phdata[pp] <= 8.0:
                    continue
                photdata = phdata[pp]
                photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.05**2.0)))
            elif filtersys == 'SDSS':
                if phdata[pp] <= 12.0:
                    continue
                if filtername == 'u':
                    photdata = phdata[pp] - 0.04
                    photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.05**2.0)))
                elif filtername == 'i':
                    photdata = phdata[pp] + 0.02
                    photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.02**2.0)))
                else:
                    photdata = phdata[pp]
                    photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.02**2.0)))
            elif filtersys == 'GaiaEDR3':
                if filtername == 'G':
                    photdata = phdata[pp+'_CORRECTED']
                    photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.05**2.0)))
                if filtername == 'BP':
                    photdata = phdata[pp]
                    photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.05**2.0)))
                if filtername == 'RP':
                    photdata = phdata[pp]
                    photerr = np.sqrt((phdata[pp+'_ERR']**2.0)+((0.05**2.0)))
            else:
                photdata = phdata[pp]
                photerr = phdata[pp+'_ERR']

            usedphot[photbands[pp]] = pp
            phot[photbands[pp]] = [float(photdata),float(photerr)]

    filterbands = list(phot.keys())

    sedpars = ([
        bf['Teff'],
        bf['log(g)'],
        bf['[Fe/H]'],
        bf['[a/Fe]'],
        bf['log(R)'],
        bf['Dist']*1000.0,
        bf['Av'],
        ])
    sed = GM.genphot(sedpars)
    modmag = [sed[kk] for kk in filterbands]

    chisq_phot = np.nansum([
        ((m-d)/s)**2.0 for m,d,s in zip(
            modmag,
            [phot[x][0] for x in filterbands],
            [phot[x][1] for x in filterbands])
        ])
    nbands = len(filterbands)

    return chisq_phot,nbands



def _read_samples(path):
    try:
        return Table.read(path, format='ascii')
    except Exception:
        try:
            return Table.read(path + '.gz', format='ascii')
        except Exception:
            return None


def combine_strata(gaiaid, date, version, catalog, cfg, planned):
    """Read the per-stratum sample files and combine them with weights Z_k * (b_k - a_k) / range.

    This is exact for a uniform EEP prior: each stratum's evidence is computed with EEP uniform on
    [a_k, b_k), so Z_k * (b_k - a_k) / (808 - 100) is that stratum's share of the full-range
    evidence. Strata the screen skipped are taken to have negligible weight.
    Returns (combined table with normalised 'Pr', per-stratum info dict, status)."""
    thr = 1.5 * cfg['sampler']['delta_logz_final']
    tabs, info = [], {}
    full = float(msconfig.EEP_RANGE[1] - msconfig.EEP_RANGE[0])
    for ii, (s, a, b) in enumerate(msconfig.strata_list(cfg)):
        info[s] = dict(planned=s in planned, done=False, lnZ=np.nan, w=0.0)
        if s not in planned:
            continue
        path = msconfig.samplefile_path(gaiaid, date, version, catalog, s)
        if not os.path.exists(path + '.done'):
            continue
        t = _read_samples(path)
        if t is None or len(t) == 0 or t['delta(log(z))'][-1] > thr:
            continue
        lnZ = float(t['log(z)'][-1])
        t['stratum_idx'] = ii
        t['lnw_in'] = t['log(wt)'] - lnZ                    # normalised within-stratum weight
        t['lnZw'] = lnZ + np.log((b - a) / full)
        info[s].update(done=True, lnZ=lnZ, lnZw=lnZ + np.log((b - a) / full))
        tabs.append(t)
    if not tabs:
        return None, info, 'no_samples'
    lnZw = np.array([info[s]['lnZw'] for s in info if info[s]['done']])
    m = lnZw.max()
    W = np.exp(lnZw - m); W /= W.sum()
    for s, w in zip([s for s in info if info[s]['done']], W):
        info[s]['w'] = float(w)
    samp = vstack(tabs, metadata_conflicts='silent')
    wmap = {msconfig.STRATA_ORDER.index(s): info[s]['w'] for s in info if info[s]['done']}
    samp['Pr'] = np.exp(samp['lnw_in']) * np.array([wmap[k] for k in samp['stratum_idx']])
    samp['Pr'] /= samp['Pr'].sum()
    samp.remove_columns(['lnw_in', 'lnZw'])
    status = 'ok' if all(info[s]['done'] for s in planned) else 'partial_strata'
    return samp, info, status


def apply_report_prior(samp, cfg, selection, outdict):
    """Importance-reweight the combined posterior from the fit age prior to the report prior.

    samp['Pr'] is proportional to L * prior_fit summed over strata, so multiplying by
    prior_report / prior_fit and renormalising is the same as reweighting each stratum and recombining
    (the stratum weights Z_k pick up the mean ratio). The fit-prior weights are kept in samp['Pr_fit']."""
    samp['Pr_fit'] = samp['Pr'] / np.sum(samp['Pr'])
    if 'reweight_priors' not in cfg:
        samp['Pr'] = samp['Pr_fit']
        return samp
    fit, rep = msconfig.age_prior(cfg, selection), msconfig.report_age_prior(cfg, selection)
    outdict['age_prior_halo'] = int(rep == cfg['reweight_priors']['halo'])
    age = 10.0 ** (np.asarray(samp['log(Age)'], float) - 9.0)
    with np.errstate(invalid='ignore'):
        lnr = msconfig.lnprior_age(age, rep) - msconfig.lnprior_age(age, fit)
    r = np.where(np.isfinite(lnr), np.exp(lnr), 0.0)
    pr = np.asarray(samp['Pr_fit']) * r
    outdict['rw_mean'] = float(pr.sum())         # <prior ratio> under the fit posterior (0 = no support)
    if pr.sum() <= 0:
        # no posterior mass inside the report prior: keep the fit prior and say so (rw_ess = 0 -> FLAG)
        print('CALCPARS: no posterior support under the report age prior; reporting the fit prior')
        outdict['rw_ess'] = 0.0
        samp['Pr'] = samp['Pr_fit']
        return samp
    pr /= pr.sum()
    outdict['rw_ess'] = float(1.0 / np.sum(pr ** 2))
    samp['Pr'] = pr
    return samp


def write_pars(outfile, outdict):
    with open(outfile,'w') as ofile:
        parkeys = list(outdict.keys())
        for kk in parkeys:
            ofile.write('{} '.format(kk))
        ofile.write('\n')
        for kk in parkeys:
            v = outdict[kk]
            if isinstance(v, str) and (v == '' or ' ' in v):
                v = v.replace(' ', '_') if v else 'none'
            ofile.write('{} '.format(v))


_TELL = None


def telluric_shift(date, name):
    """(v_tell, v_tell_err) [km/s] for one spectrum (night, target) from 07_telluric_rv.py, or (nan, nan)."""
    global _TELL
    if _TELL is None:
        try:
            t = Table.read(msconfig.TELLURIC_TABLE)
            _TELL = {(str(a).strip(), str(b).strip()): (float(v), float(e))
                     for a, b, v, e in zip(t['night'], t['target'], t['v_tell'], t['v_tell_err'])}
        except Exception as err:
            print('CALCPARS: no telluric table (%s)' % err)
            _TELL = {}
    return _TELL.get((str(date).strip(), str(name).strip()), (np.nan, np.nan))


def run(index=None,GaiaID=None,date=None,version='VX',catalog = None, acat_id = None):
    cfg = msconfig.get_config(version)
    if catalog is None:
        catalog = 'mage'
    data = getdata(GaiaID=GaiaID, date=date, acat_id=acat_id, catalog=catalog, res_fac=cfg['res_fac'])
    photcat = data['phot']
    gaiaid, date = photcat['GAIAEDR3_ID'], photcat['date']
    GM = get_GM(cfg['lsf_mode'])

    outfile = msconfig.parsfile_path(gaiaid, date, version, catalog)
    os.makedirs(os.path.dirname(outfile), exist_ok=True)

    # define an output dictionary: photcat info first, so a .pars is written on every exit path
    outdict = {}
    for nn in photcat.keys():
        outdict[nn] = photcat[nn]
    for kk in outdict.keys():
        if isinstance(outdict[kk],bytes):
            outdict[kk] = outdict[kk].decode('ascii')
    outdict['MS_COMMIT'] = msconfig.MS_COMMIT

    # prefit products (V0.09+)
    errscale = 1.0
    vrad_lo, vrad_hi = -500.0, 500.0
    pfpath = msconfig.prefit_cache_path(gaiaid, date, version, catalog)
    if cfg['prefit'] and os.path.exists(pfpath):
        with open(pfpath) as f:
            pf = json.load(f)
        errscale = float(np.sqrt(max(1.0, pf['chi2nu'])))
        vrad_lo, vrad_hi = pf['vrad'] - cfg['rv_halfwidth'], pf['vrad'] + cfg['rv_halfwidth']
        outdict['prefit_chi2nu'] = pf['chi2nu']
        outdict['prefit_vrad'] = pf['vrad']
    outdict['errscale'] = errscale
    outdict['Vrad_prior_lo'] = vrad_lo
    outdict['Vrad_prior_hi'] = vrad_hi

    selection = str(outdict.get('tdb_selection', '')).strip()

    if cfg['stratified']:
        planpath = msconfig.strata_plan_path(gaiaid, date, version, catalog)
        planned = list(msconfig.STRATA_ORDER)
        if os.path.exists(planpath):
            with open(planpath) as f:
                planned = json.load(f)['fit']
        samp, sinfo, status = combine_strata(gaiaid, date, version, catalog, cfg, planned)
        for s in msconfig.STRATA_ORDER:
            outdict['w_' + s] = sinfo[s]['w'] if s in sinfo else 0.0
            outdict['lnZ_' + s] = sinfo[s]['lnZ'] if s in sinfo else np.nan
        outdict['nstrata'] = int(sum(1 for s in sinfo if sinfo[s]['done']))
        outdict['strata_planned'] = '+'.join(planned)
        if samp is not None:
            samp = apply_report_prior(samp, cfg, selection, outdict)
            # combined, normalised samples at the unsuffixed path for compmod/corner/users:
            # log(wt) = log(Pr) and log(z) = 0, so exp(log(wt) - log(z)[-1]) = Pr as they expect.
            # Pr is under the report prior; log(wt_fit) keeps the fit-prior weights for reweighting to other priors
            comb = samp.copy()
            comb['log(wt)'] = np.log(np.clip(comb['Pr'], 1e-300, None))
            comb['log(wt_fit)'] = np.log(np.clip(comb['Pr_fit'], 1e-300, None))
            comb['log(z)'] = 0.0
            comb['delta(log(z))'] = 0.0
            comb.remove_columns(['Pr', 'Pr_fit'])
            if not cfg.get('samples_from'):          # V0.11 reads V0.10's samples: never overwrite them
                comb.write(msconfig.samplefile_path(gaiaid, date, version, catalog), format='ascii', overwrite=True)
    else:
        samp = _read_samples(msconfig.samplefile_path(gaiaid, date, version, catalog))
        thr = 0.01 if cfg['base'] == 'V0.08' else 1.5 * cfg['sampler']['delta_logz_final']
        if samp is None:
            status = 'no_samples'
        elif samp['delta(log(z))'][-1] > thr:
            print('CALCPARS: delta(log(z)) DID NOT CONVERGE!')
            status = 'not_converged'
            outdict['final_dlogz'] = float(samp['delta(log(z))'][-1])
            samp = None
        else:
            status = 'ok'
            samp['Pr'] = np.exp(samp['log(wt)']-samp['log(z)'][-1])
            samp = apply_report_prior(samp, cfg, selection, outdict)

    outdict['MS_STATUS'] = msconfig.STATUS[status]
    if samp is None:
        print('CALCPARS: no usable samples (%s); writing status-only .pars' % status)
        write_pars(outfile, outdict)
        return

    samp['Pr'] /= np.sum(samp['Pr'])
    samp = samp[(samp['Pr'] > 1E-10) | (samp['Pr_fit'] > 1E-10)]
    samp['Pr'] /= np.sum(samp['Pr'])
    samp['Pr_fit'] /= np.sum(samp['Pr_fit'])

    samp['Dist'] = samp['Dist']/1000.0
    if 'Para' not in samp.keys():
        samp['Para'] = 1.0/samp['Dist']
    if 'Age' not in samp.keys():
        samp['Age'] = 10.0**(samp['log(Age)']-9.0)

    # V0.11+: telluric RV zero point. Shift every Vrad draw by this spectrum's telluric O2-band shift (exposure
    # mean, 07_telluric_rv.py); Vrad_ms keeps the uncorrected median. Spectra without a measurement keep their RV
    # and get FLAG bit 1024 in 06_mkrcat.
    outdict['Vrad_ms'] = float(quantile(samp['Vrad'], [0.5], weights=samp['Pr'])[0])
    v_tell, v_tell_err = np.nan, np.nan
    if cfg.get('telluric'):
        v_tell, v_tell_err = telluric_shift(date, outdict.get('name', ''))
        if np.isfinite(v_tell):
            samp['Vrad'] = samp['Vrad'] - v_tell
    outdict['v_tell'] = v_tell
    outdict['v_tell_err'] = v_tell_err

    fitpars = [x for x in samp.keys() if x not in NONPARS]

    pardict = {}
    for ff in fitpars:
        pardict[ff] = quantile(samp[ff],[0.16,0.5,0.84],weights=samp['Pr'])

    # add best fit pars w/ errors
    for ff in pardict.keys():
        ll,med,ul = pardict[ff]
        outdict[ff] = med
        outdict[ff+'_lerr'] = med - ll
        outdict[ff+'_uerr'] = ul - med
        outdict[ff+'_err']  = (ul - ll)/2.0
    q = quantile(samp['Dist'], [0.05, 0.95], weights=samp['Pr'])
    outdict['Dist_q05'], outdict['Dist_q95'] = q[0], q[1]

    # posterior weight by evolutionary phase (also for unstratified fits) and Kish ESS
    for s in msconfig.STRATA_ORDER:
        a, b = msconfig.STRATA[s]
        ins = (samp['EEP'] >= a) & ((samp['EEP'] < b) if s != 'AGB' else (samp['EEP'] <= b))
        outdict['pw_' + s] = float(np.sum(samp['Pr'][ins]))
        outdict['Dist_' + s] = float(quantile(samp['Dist'][ins], [0.5], weights=samp['Pr'][ins])[0]) if ins.sum() > 2 else np.nan
    outdict['ess'] = float(1.0 / np.sum(samp['Pr']**2))

    # the same summaries under the fit prior (V0.10: U[4,14]), for reweighting checks and young-population use
    if 'reweight_priors' in cfg:
        for ff, nn in UPARS.items():
            ll, med, ul = quantile(samp[ff], [0.16, 0.5, 0.84], weights=samp['Pr_fit'])
            outdict[nn + '_U'], outdict[nn + '_U_lerr'], outdict[nn + '_U_uerr'] = med, med - ll, ul - med
        q = quantile(samp['Dist'], [0.05, 0.95], weights=samp['Pr_fit'])
        outdict['Dist_U_q05'], outdict['Dist_U_q95'] = q[0], q[1]
        for s in msconfig.STRATA_ORDER:
            a, b = msconfig.STRATA[s]
            ins = (samp['EEP'] >= a) & ((samp['EEP'] < b) if s != 'AGB' else (samp['EEP'] <= b))
            outdict['pw_%s_U' % s] = float(np.sum(samp['Pr_fit'][ins]))
        outdict['ess_U'] = float(1.0 / np.sum(samp['Pr_fit']**2))

    # add log(z) log(wt) log(lk)
    outdict['lnZ'] = float(samp['log(z)'][-1]) if not cfg['stratified'] else float(
        np.log(np.sum([np.exp(sinfo[s]['lnZw']) for s in sinfo if sinfo[s]['done']])))
    outdict['lnL'] = samp['log(lk)'].max()
    outdict['lnP'] = np.log(samp['Pr'].max())

    # chi-sq at the maximum-likelihood sample (a self-consistent point; per-parameter medians are
    # not one, and fall between modes for multimodal posteriors)
    imax = int(np.argmax(samp['log(lk)']))
    bf = {ff: float(samp[ff][imax]) for ff in fitpars}
    outdict['chisq_spec'],outdict['nspecpix'],outdict['spec_snr'] = bfspec(data['spec'],bf,GM=GM,errscale=errscale)
    outdict['chisq_phot'],outdict['nbands'] = bfphot(data['phot'],bf,GM=GM)

    # doing phase-a-fy
    PH = phaseafy()

    # add phaseafy stuff
    phpar = ([
        'R_gal','X_gal','Y_gal','Z_gal',
        'Vx_gal','Vy_gal','Vz_gal',
        'Vr_gal','Vphi_gal','Vtheta_gal','V_tan','V_gsr',
        'Lx','Ly','Lz','Ltot'])
    for POTN in PH.potentials.keys():
        phpar.append('E_kin_{0}'.format(POTN))
        phpar.append('E_pot_{0}'.format(POTN))
        phpar.append('E_tot_{0}'.format(POTN))
        phpar.append('circLz_{0}'.format(POTN))
        phpar.append('circLtot_{0}'.format(POTN))

    for pp in phpar:
        outdict[pp] = np.nan
        outdict[pp+'_err'] = np.nan
    # joint (Dist, Vrad) posterior draws, so multimodal distances propagate to the kinematics
    rng = np.random.default_rng(int(gaiaid) % (2**32))
    jj = rng.choice(len(samp), size=20000, p=np.asarray(samp['Pr']))
    vdraw = np.asarray(samp['Vrad'])[jj]
    em = cfg.get('rv_err_model')
    if em:
        # adopted total RV error (empirical, from Gaia standards and repeats; see msconfig V0.11): the posterior
        # width alone misses per-spectrum systematics, so the kinematic draws are broadened to the total error
        hot = outdict.get('Teff', 0.0) > em['hot_teff']
        sc, fl = (em['scale_hot'], em['floor_hot']) if hot else (em['scale_cool'], em['floor_cool'])
        ev = float(outdict['Vrad_err'])
        et = float(v_tell_err) if np.isfinite(v_tell_err) else 0.0
        etot = float(np.sqrt((sc * ev) ** 2 + fl ** 2 + et ** 2))
        outdict['Vrad_err_tot'] = etot
        vdraw = vdraw + rng.normal(0.0, np.sqrt(max(etot ** 2 - ev ** 2, 0.0)), len(vdraw))
    outdict = PH.calcphase(outdict,nsamples=50000,verbose=False,
                           distsamples=np.asarray(samp['Dist'])[jj], vradsamples=vdraw)

    print('... writing file to: {0}'.format(outfile))
    write_pars(outfile, outdict)

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--index',help='ACAT_ID of star in the catalog',type=int,default=None)
    parser.add_argument('--GaiaID',help='Gaia EDR3 ID of star',type=int,default=None)
    parser.add_argument('--date',help='observation date (night)',type=str,default=None)
    parser.add_argument('--catalog',help='catalog',type=str,default='mage')
    parser.add_argument("--version", "-v", help="run version",type=str,default='VX')
    args = parser.parse_args()
    run(
        acat_id=args.index,
        GaiaID=args.GaiaID,
        date=args.date,
        catalog=args.catalog,
        version=args.version)
