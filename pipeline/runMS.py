from minesweeper import fitstar
from astropy.table import Table
import sys,argparse,os,glob
import numpy as np

from scipy import constants
speedoflight = constants.c / 1000.0

fwhm_sigma = 2.0*np.sqrt(2.0*np.log(2.0))

specNN = '/n/home03/vchandra/software/MS_files/NN/R12K/modV0_spec_LinNet_R12K_WL445_565.h5' # CHANGE THES
contNN = '/n/home03/vchandra/software/MS_files/NN/R12K/modV0_cont_LinNet_R12K_WL445_565.h5' #'msdata/lowres/YSTANN_4000_7000_cont.h5' # FIT CONTINUUM_NORMALIZED
photNN = '/n/home03/vchandra/software/MS_files/VARRV/'
MISTgrid = '/n/home03/vchandra/software/MS_files/MIST_2.0_spot_EEPtrk_small.h5'
datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
outdir = datadir
NNtype = 'LinNet'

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

from getdata import getdata
import msconfig

from msconfig import samplefile_path, prefit_cache_path

_specGM = {}
def spec_genmod(lsf_mode):
    """Spectral GenMod for an LSF convention (built once per process)."""
    if lsf_mode not in _specGM:
        from minesweeper import genmod
        GM = genmod.GenMod(lsf_mode=lsf_mode)
        GM._initspecnn(nnpath=specNN, NNtype=NNtype, Cnnpath=contNN)
        _specGM[lsf_mode] = GM
    return _specGM[lsf_mode]

def run(GaiaID=None, date=None, version='VX', npoints=None, catalog=None,
    acat_id=None, stratum=None):
    """Fit one observation. `stratum` (msconfig.STRATA key) restricts EEP for stratified
    versions; it is ignored (full EEP range) for unstratified ones."""

    cfg = msconfig.get_config(version)
    if catalog is None:
        catalog = 'mage'

    data = getdata(GaiaID=GaiaID, date=date, acat_id=acat_id, catalog=catalog, res_fac=cfg['res_fac'])

    try:
        assert data['phot']
    except AssertionError:
        print('Warning: User did not pass a valid selection criteria')
        raise

    if npoints is None:
        npoints = cfg['npoints']
    npoints = int(npoints)

    if cfg['stratified']:
        if stratum not in msconfig.STRATA:
            raise ValueError('version %s is stratified; pass stratum in %s' % (version, msconfig.STRATA_ORDER))
        eep_lo, eep_hi = msconfig.STRATA[stratum]
    else:
        stratum = None
        eep_lo, eep_hi = msconfig.EEP_RANGE

    outputfile = samplefile_path(data['phot']['GAIAEDR3_ID'], data['phot']['date'], version, catalog, stratum)
    print('   ... config %s (base %s): lsf_mode=%s res_fac=%.2f stratum=%s EEP=[%i,%i] nlive=%i seed=%s'
          % (version, cfg['base'], cfg['lsf_mode'], cfg['res_fac'], stratum, eep_lo, eep_hi, npoints, cfg['seed']))

    #print('-- Running survey={0} field={1} mjd={2}'.format('MWM',data['phot']['FIELD'],data['phot']['MJD']))
    print('   ... GaiaEDR3 ID = {0}'.format(data['phot']['GAIAEDR3_ID']))
    print('   ... ACAT ID = {0}'.format(data['phot']['ACAT_ID']))
    print('   ... RA / Dec = {0} / {1}'.format(data['phot']['RA'],data['phot']['DEC']))
    sys.stdout.flush()

    # get RV estimate
    # EZ      = data['phot']['ELODIE_Z']
    # E_RV    = EZ * speedoflight
    # sspp_RV = data['phot']['RV_ADOP']
    # if (np.abs(E_RV-sspp_RV) < 50.0):
    #     RVest = sspp_RV
    #     RVrange = 150.0
    #     RVest_src = 'SSPP'
    # else:

    RVest = 0.0
    RVrange = cfg['rv_halfwidth'] if not cfg['prefit'] else 500.0
    RVest_src = 'NULL'

    errscale = 1.0
    if cfg['prefit']:
        import prefit
        pf = prefit.run(spec_genmod(cfg['lsf_mode']), data['spec']['wave'], data['spec']['flux'],
                        data['spec']['ivar'], data['spec']['wresl'],
                        cachefile=prefit_cache_path(data['phot']['GAIAEDR3_ID'], data['phot']['date'], version, catalog))
        RVest = pf['vrad']
        RVrange = cfg['rv_halfwidth']
        RVest_src = 'prefit'
        errscale = float(np.sqrt(max(1.0, pf['chi2nu'])))
        print('   ... spectral errors scaled by %.3f (prefit chi2_nu = %.2f)' % (errscale, pf['chi2nu']))

    # get Parallax
    parallax = float(data['phot']['GAIAEDR3_PARALLAX_CORRECTED'])
    parallax_error = float(data['phot']['GAIAEDR3_PARALLAX_ERROR'])
    if cfg['parallax_floor'] > 0:
        parallax_error = float(np.sqrt(parallax_error**2 + cfg['parallax_floor']**2))

    # get max Av estimate
    Ebv = float(data['phot']['EBV'])
    Av = 3.1 * Ebv * 0.86

    print('   ... RV estimate = {0} ({1})'.format(RVest,RVest_src))
    print('   ... GaiaEDR3 Parallax = {0:n} +/- {1:n}'.format(parallax,parallax_error))
    print('   ... SFD Av = {0:n}'.format(Av))

    print('    ... Building Phot')
    phot = {}
    usedphot = {}
    for pp in photbands.keys():
        if ((data['phot'][pp] > 5.0) &
            (data['phot'][pp] < 90.0) & 
            (np.abs(data['phot'][pp+'_ERR']) < 90.0) & 
            ~np.isnan(data['phot'][pp]) & 
            ~np.isnan(data['phot'][pp+'_ERR'])
            ):
            filtersys = photbands[pp].split('_')[0]
            filtername = photbands[pp].split('_')[1]

            if filtersys == 'PS':
                if data['phot'][pp] <= 14.0:
                    continue
                photdata = data['phot'][pp]
                photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.02**2.0)))
            elif filtersys == '2MASS':
                if data['phot'][pp] <= 5.0:
                    continue
                photdata = data['phot'][pp]
                photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.05**2.0)))
            elif (filtersys == 'WISE') or (filtersys == 'UNWISE'):
                if data['phot'][pp] <= 8.0:
                    continue
                photdata = data['phot'][pp]
                photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.05**2.0)))
            elif filtersys == 'SDSS':
                if data['phot'][pp] <= 12.0:
                    continue
                if filtername == 'u':
                    photdata = data['phot'][pp] - 0.04
                    photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.05**2.0)))
                elif filtername == 'i':
                    photdata = data['phot'][pp] + 0.02
                    photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.02**2.0)))
                else:
                    photdata = data['phot'][pp]
                    photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.02**2.0)))
            elif filtersys == 'GaiaEDR3':
                if filtername == 'G':
                    photdata = data['phot'][pp+'_CORRECTED']
                    photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.05**2.0)))
                if filtername == 'BP':
                    photdata = data['phot'][pp]
                    photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.05**2.0)))
                if filtername == 'RP':
                    photdata = data['phot'][pp]
                    photerr = np.sqrt((data['phot'][pp+'_ERR']**2.0)+((0.05**2.0)))
            else:
                photdata = data['phot'][pp]
                photerr = data['phot'][pp+'_ERR']

            usedphot[photbands[pp]] = pp
            phot[photbands[pp]] = [float(photdata),float(photerr)]


    print('    ... Building Spec')
    specdata = data['spec']
    spec = {}
    
    spec['WAVE']   = specdata['wave']
    spec['FLUX']   = specdata['flux']
    spec['E_FLUX'] = errscale/np.sqrt(specdata['ivar'])
    spec['WRESL']  = specdata['wresl']

    medflux = np.median(spec['FLUX'])

    print('    ... Building Input Dict')
    # build input dict
    inputdict = {}

    inputdict['specANNpath'] = specNN
    inputdict['contANNpath'] = contNN
    inputdict['NNtype'] = NNtype
    inputdict['photANNpath'] = photNN
    inputdict['MISTpath'] = MISTgrid
    inputdict['isochrone_prior'] = True
    inputdict['ageweight'] = True
    inputdict['mistdif'] = True
    inputdict['Rvfree'] = False

    inputdict['phot'] = phot

    inputdict['spec'] = {}
    inputdict['spec']['obs_wave']  = spec['WAVE']
    inputdict['spec']['obs_flux']  = spec['FLUX']
    inputdict['spec']['obs_eflux'] = spec['E_FLUX']
    inputdict['spec']['modpoly'] = True
    inputdict['spec']['convertair'] = False
    # set explicitly: MINESweeper's default changed to 'instrumental' on 2026-10-13 (69608ea)
    inputdict['spec']['lsf_mode'] = cfg['lsf_mode']
    if cfg['inst_r'] is not None:
        # Inst_R is then a free scale factor on this per-pixel sigma array
        inputdict['spec']['wresl_array'] = spec['WRESL']

    maxdist = 250000#1000.0/(parallax-10.0*parallax_error). GETS OVERRIDDEN LATER
    #if maxdist < 0.0:
    #    maxdist = np.inf
    mindist = 1000.0/(parallax+10.0*parallax_error)

    print('    ... Building Sampler Options')

    # set parameter for sampler
    inputdict['sampler'] = dict(cfg['sampler'])
    inputdict['sampler']['npoints'] = npoints
    if cfg['seed'] is not None:
        # distinct but reproducible seed per star and stratum
        sidx = 0 if stratum is None else msconfig.STRATA_ORDER.index(stratum) + 1
        inputdict['sampler']['seed'] = int((int(data['phot']['GAIAEDR3_ID']) % 100000) * 100 + cfg['seed'] * 10 + sidx)

    ############## Priors ################
    print('    ... Building Prior Options')
    inputdict['priordict'] = {}

    inputdict['priordict']['EEP'] = {'pv_uniform':[eep_lo,eep_hi]}
    inputdict['priordict']['initial_Mass'] = {'pv_uniform':[0.2,3.0]}
    inputdict['priordict']['initial_[Fe/H]'] = {'pv_uniform':[-4.0,0.5]}
    inputdict['priordict']['initial_[a/Fe]'] = {'pv_uniform':[-0.2,0.6]}
    inputdict['priordict']['Dist']   = {'pv_uniform':[max([1.0,mindist]), maxdist]}
    inputdict['priordict']['Av']     = msconfig.av_prior(cfg, Av)

    #inputdict['priordict']['Age'] = {'uniform':[1.0,17.0]}
    selection = data['phot']['tdb_selection'] if 'tdb_selection' in data['phot'].colnames else ''
    if isinstance(selection, bytes):
        selection = selection.decode()
    inputdict['priordict']['Age'] = msconfig.age_prior(cfg, str(selection))
    #inputdict['priordict']['Age'] = {'uniform':[4.0,14.0]}
    inputdict['priordict']['Parallax'] =  {'gaussian':[parallax,parallax_error]}

    inputdict['priordict']['blaze_coeff'] = [list(c) for c in cfg['blaze']]
    inputdict['priordict']['Vrad'] = {'pv_uniform':[RVest - RVrange, RVest + RVrange]}
    # inputdict['priordict']['Vrot'] = {'pv_tgaussian':[0.0, 200.0, 25.0, 25.0]}
    # inputdict['priordict']['Vrot'] = {'pv_uniform':[0.0, 100.0]}
    inputdict['priordict']['Vrot'] = dict(cfg['vrot'])
    if cfg['inst_r'] is None:
        inputdict['priordict']['Inst_R'] = {'fixed':spec['WRESL']}
    else:
        inputdict['priordict']['Inst_R'] = dict(cfg['inst_r'])
    # inputdict['priordict']['Inst_R'] = {'fixed':3000.0}

    inputdict['priordict']['IMF'] = {'IMF_type':'Kroupa'}
    
    #inputdict['priordict']['GAL'] = {'lb_coords':[float(data['phot']['L']),float(data['phot']['B'])]}

    # inputdict['priordict']['GALAGE'] = {}
    # inputdict['priordict']['GALAGE']['lb_coords'] = [float(data['phot']['L']),float(data['phot']['B'])]
    # inputdict['priordict']['GALAGE']['pars'] = ({
    #    'thin': {'min':1.0,'max':14.0},
    #    'thick':{'min':6.0,'max':14.0,'mean':10.0,'sigma':2.0},
    #    'halo': {'min':6.0,'max':14.0,'mean':10.0,'sigma':5.0},
    #    })

    # inputdict['priordict']['VROT'] = {'giant':{'a':-10.0,'c':7.0,'n':1.0},'dwarf':{'a':-10.0,'c':10.0,'n':0.4}}

    inputdict['output'] = outputfile
    print('    ... Writing to: {}'.format(inputdict['output']))

    print('---------------')
    if 'spec' in inputdict.keys():
        print('    SPEC:')
        print('       Median Spec Flux: ')
        print('          {0}'.format(np.median(inputdict['spec']['obs_flux']*medflux)))
        print('       Median Spec Err_Flux:')
        print('          {0}'.format(np.median(inputdict['spec']['obs_eflux']*medflux)))
        print('       Fitting Wavelengths:')
        print('          {0} -- {1}'.format(
            min(inputdict['spec']['obs_wave']),
            max(inputdict['spec']['obs_wave'])))
        print('       Min Resolution of Spectrum: {0:n}'.format((1/2.355) * np.min(spec['WAVE']/(spec['WRESL']))))
        print('       Max Resolution of Spectrum: {0:n}'.format((1/2.355) * np.max(spec['WAVE']/(spec['WRESL']))))        
        print('       Mean Resolution of Spectrum: {0:n}'.format((1/2.355) * np.median(spec['WAVE']/(spec['WRESL']))))
        print('       Fitting w/ ANN: {0}'.format(inputdict['NNtype']))

    print('---------------')
    if 'phot' in inputdict.keys():
        print('    PHOT:')
        for kk in inputdict['phot'].keys():
            print('       {0} = {1} +/- {2}'.format(kk,inputdict['phot'][kk][0],inputdict['phot'][kk][1]))

    print('---------------')
    print('    PRIORS:')
    for kk in inputdict['priordict'].keys():
      if kk == 'blaze_coeff':
           pass
      elif kk in ['IMF','GAL','GALAGE','VROT','VTOT','ALPHA']:
           print('       Turned on {0} prior'.format(kk))
      else:
           try:
                for kk2 in inputdict['priordict'][kk].keys():
                     if (kk2 == 'uniform') or (kk2 == 'pv_uniform'):
                          print('       {0}: min={1} max={2}'.format(kk,inputdict['priordict'][kk][kk2][0],inputdict['priordict'][kk][kk2][1]))
                     if (kk2 == 'gaussian') or (kk2 == 'pv_gaussian'):
                          print('       {0}: N({1},{2})'.format(kk,inputdict['priordict'][kk][kk2][0],inputdict['priordict'][kk][kk2][1]))
                     if (kk2 == 'tgaussian') or (kk2 == 'pv_tgaussian'):
                          print('       {0}: N({1},{2}) [{3} - {4}]'.format(
                               kk,inputdict['priordict'][kk][kk2][2],inputdict['priordict'][kk][kk2][3],
                               inputdict['priordict'][kk][kk2][0],inputdict['priordict'][kk][kk2][1]))
                     if kk2 == 'pv_exp':
                          print('       {0}: EXP({1},{2})'.format(kk,inputdict['priordict'][kk][kk2][0],inputdict['priordict'][kk][kk2][1]))
                     if kk2 == 'pv_loguniform':
                          print('       {0}: log(uniform({1},{2}))'.format(kk,inputdict['priordict'][kk][kk2][0],inputdict['priordict'][kk][kk2][1]))
                     if kk2 == 'fixed':
                          if kk == 'Inst_R':
                            if not isinstance(inputdict['priordict'][kk][kk2],float):
                                print('       {0}: fixed'.format(kk))
                            else:
                                print('       {0}: fixed({1})'.format(kk,inputdict['priordict'][kk][kk2]))
                          else:
                            print('       {0}: fixed({1})'.format(kk,inputdict['priordict'][kk][kk2]))

           except:
                print('       {0}: {1}'.format(kk,inputdict['priordict'][kk]))

    print('--------------')


    sys.stdout.flush()
    FS = fitstar.FitMS()
    results = FS.run(inputdict=inputdict)
    # completion marker: the sample file is written incrementally, so its existence alone does
    # not mean the run finished
    with open(outputfile + '.done', 'w') as f:
        f.write('%s\n' % msconfig.MS_COMMIT)
    return outputfile

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    # parser.add_argument('--survey',help='SEGUE Survey ID',type=str,
    #     choices=['SEGUE','SEGUE_clusters'],default='SEGUE')
    # parser.add_argument('--tileID',help='tile ID number',type=int,default=1660)
    parser.add_argument('--index',help='Index of star in acat',type=int,default=None)
    parser.add_argument('--GaiaID',help='Gaia EDR3 ID of star',type=int,default=None)
    # parser.add_argument('--FiberID',help='Fiber ID of star',type=int,default=None)
    # parser.add_argument('--mjd',help='MJD of plate to run',type=int,default=None)
    parser.add_argument("--version", "-v", help="run version",type=str,default='VX')
    parser.add_argument('--date',help='observation date (night) of the star',type=str,default=None)
    parser.add_argument('--catalog',help='catalog',type=str,default='mage')
    parser.add_argument('--stratum',help='EEP stratum for stratified versions',type=str,default=None)
    parser.add_argument("--npoints", "-n", help="number of dynesty points",type=int,default=None)
    args = parser.parse_args()
    run(
        acat_id=args.index,
        GaiaID=args.GaiaID,
        date=args.date,
        catalog=args.catalog,
        stratum=args.stratum,
        version=args.version,
        npoints=args.npoints)
