import numpy as np
from astropy.table import Table,hstack,vstack,join
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy import units as u
import glob
import matplotlib.pyplot as plt
from scipy import constants
import scipy.signal

speedoflight = constants.c / 1000.0

res_fac = 0.5 # legacy default (V0.08): sigma_arc x 0.5. Newer versions pass res_fac from msconfig

datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'

with open('/n/home03/vchandra/outerhalo/08_mage/pipeline/control/redux.txt', 'r') as file:
    redux = file.read().replace('\n','')

_acat_cache = {}

def _read_acat(catalog):
    if catalog not in _acat_cache:
        _acat_cache[catalog] = Table.read(datadir + 'catalogs/%s_acat.fits' % catalog).filled(99.0)
    return _acat_cache[catalog]

def getdata(GaiaID = None, acat_id = None, date = None, catalog = 'mage',
                res_fac = res_fac, mask_hbeta = False):
    """Photometry row + cleaned spectrum for one observation of the `catalog` acat.

    Prefer GaiaID + date: that pair identifies an observation in every catalogue and survives
    ACAT_ID renumbering. acat_id is looked up within `catalog` itself (sub-catalogue IDs are not
    mage_acat IDs). wresl is the arc-measured LSF sigma times res_fac."""

    acat = _read_acat(catalog)

    if GaiaID is not None and date is not None:
        row = acat[(acat['GAIAEDR3_ID'] == int(GaiaID)) & (acat['date'] == date)]
    elif acat_id is not None:
        row = acat[acat['ACAT_ID'] == acat_id]
    # elif index is not None:
    #     row = acat[acat['ACAT_ID'] == index][0]
    else:
        print('must pass either GaiaID+date or ACAT index!!')
        raise

    if len(row) == 1:
        row = row[0]
    elif len(row) == 0:
        print('no matches in table! cannot get data...')
        raise
    elif len(row) > 1:
        print('getdata query does not return unique row in ACAT')
        raise
    
    filepath = row['specfile']

    with fits.open(filepath) as f:

        wave = f[1].data['wave']
        flux = f[1].data['flux']
        ivar = f[1].data['ivar']
        mask = f[1].data['mask']

    ivar[mask == 0] = 0

    cond = (
        np.isfinite(flux) & 
        (ivar > 0.0) & 
        (wave > 4800) &
        (wave < 5500.0) &
        (ivar > 0)
    )

    wave   = wave[cond]
    flux   = flux[cond]
    ivar = ivar[cond]
    mask = mask[cond]

    # REMOVE BAD PIXEL VIA SMOOTHED SIGMA REJECTION

    mfl = scipy.signal.medfilt(flux, 5)
    diff = (flux - mfl)
    std = (np.quantile(diff, 0.84) - np.quantile(diff, 0.16)) / 2
    nsigma = np.abs(diff / std)
    badpix = nsigma > 10
    cond = ~badpix

    wave   = wave[cond]
    flux   = flux[cond]
    ivar = ivar[cond]
    mask = mask[cond]

    res_p = np.loadtxt('/n/home03/vchandra/outerhalo/08_mage/pipeline/control/res_sigma_p.txt')
    wresl = res_p[0] * wave + res_p[1]

    # FUDGE FACTOR 

    wresl *= res_fac
    print('LSF: sigma_arc x %.2f' % res_fac)

    medflux = np.median(flux)

    flux /= medflux
    ivar *= medflux**2

    return {'phot':row,'spec': {'wave': wave,
                                'flux': flux,
                                'ivar': ivar,
                                'wresl': wresl}}