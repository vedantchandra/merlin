import numpy as np
import glob
import os
from tqdm import tqdm
from astropy.table import Table
from astropy.io import fits
import astropy
import argparse

ver = 'v0'

# nights to leave out of spall entirely. b2024_03_31 is a byte-identical re-ingest of survey
# night 2024_03_31 (same raw frames, reduced twice); keep only the 2024_03_31 copy.
exclude_nights = ['b2024_03_31']

parser = argparse.ArgumentParser()
parser.add_argument('--transfer', action='store_true')
parser.add_argument('--no-transfer', dest='transfer', action='store_false')
parser.set_defaults(transfer=True)
args = parser.parse_args()

dotransfer = args.transfer
print(dotransfer)

datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'

outdir = datadir + 'data/reduced/%s/' % ver
plotdir1 = datadir + 'plots/%s/'% ver
plotdir2 = datadir + 'plots/%s/reduction/' % ver

################################
# COLLATE SPECTRA
################################

if dotransfer:
    try:
        os.mkdir(outdir)
    except:
        print('dir exists')

    try:
        os.mkdir(plotdir1)
    except:
        print('dir exists')

    try:
        os.mkdir(plotdir2)
    except:
        print('dir exists')

    specfiles = glob.glob(datadir + 'data/*202*/reduced_%s/magellan_mage_A/Science/coadd/*.fits' % ver)
    specfiles = [f for f in specfiles if f.split('/')[-6] not in exclude_nights]

    print('there are %i co-added spectra' % len(specfiles))

    for file in (specfiles):
        name = file.split('/')[-1].split('_')[0].replace('.fits', '')

        print('name is %s' % name)

        date = file.split('/')[-6]

        if name == 'j2035m2245': # mis-named file in header
            name = 'j2035m2445'
        
        outname = date + '_' + name + '.fits'
        
        cmd = 'rsync -vzr %s %s%s' % (file, outdir, outname)
        
        os.system(cmd)
else:
    print('skipping coadd file transfer...')

################################
# COLLATE PLOTS
################################

plotfiles = glob.glob(datadir + 'data/*202*/reduced_%s/magellan_mage_A/plots/*.png' % ver)
plotfiles = [f for f in plotfiles if f.split('/')[-5] not in exclude_nights]
if dotransfer:
    for file in (plotfiles):
        name = file.split('/')[-1].replace('.png', '')
        date = file.split('/')[-5]

        if name == 'j2035m2245': # mis-named file in header
            name = 'j2035m2445'
        
        outname = date + '_' + name + '.png'
        
        cmd = 'rsync -vzr %s %s%s' % (file, plotdir2, outname)
        
        os.system(cmd)
else:
    print('skipping plot transfer...')

################################
# MAKE SPALL
################################

specfiles = glob.glob(outdir + '*.fits')
specfiles = [f for f in specfiles if not any(os.path.basename(f).startswith(n + '_') for n in exclude_nights)]

keys = ['RA', 'DEC', 'TARGET', 'DECKER', 'BINNING', 'MJD', 'AIRMASS', 
       'EXPTIME']

spall_dict = dict(

    name = [],
    date = [],
    specfile = [],

)

for ii,file in enumerate(specfiles):
    name = file.split('/')[-1].split('_')[-1].replace('.fits', '')
    date = '_'.join(file.split('/')[-1].split('_')[-4:-1])
    
    spall_dict['name'].append(name)
    spall_dict['date'].append(date)
    spall_dict['specfile'].append(file)
    
    with fits.open(file) as f:
        
        if ii == 0:
            for key in keys:
                spall_dict['mage_' + key.lower()] = [];
        
        for key in keys:
            spall_dict['mage_' + key.lower()].append(f[0].header[key])


spall = Table(spall_dict)
print('there are %i observations in spall, for %i unique targets...' % (len(spall), len(np.unique(spall['name']))))


################################
# MATCH TO TARGETDB
################################

tdb = Table.read(datadir + 'catalogs/tdb/targetdb_2022b.fits')
tdb23a = Table.read(datadir + 'catalogs/tdb/targetdb_2023a.fits')
tdb23b = Table.read(datadir + 'catalogs/tdb/targetdb_2023b.fits')
tdb24a = Table.read(datadir + 'catalogs/tdb/targetdb_2024a.fits')
tdb_bonaca = Table.read(datadir + 'catalogs/tdb/targetdb_bonaca.fits')
tdb26a = Table.read(datadir + 'catalogs/tdb/targetdb_2026a.fits') # b2026_02_07 + b2026_04_06, built by 01_make_tdb_2026.py
tdb26b = Table.read(datadir + 'catalogs/tdb/targetdb_2026b.fits') # b2026_04_25 + b2026_05_22, 01_make_tdb_2026.py --semester=2026b

print(len(tdb_bonaca))

tdb = astropy.table.unique(astropy.table.vstack((tdb, tdb23a, tdb23b, tdb24a, tdb_bonaca, tdb26a, tdb26b)), keys = 'name')

print(np.unique(tdb['selection']))

for key in list(tdb.columns):
    if key == 'name':
        continue
    
    tdb.rename_column(key, 'tdb_' + key)

spall_tdb = astropy.table.join(spall, tdb, keys = 'name', join_type = 'left')
isnan = spall_tdb['tdb_ra'].mask

print('there are %i rows after matching to targetDB...' % len(spall_tdb))
print('there are %i NaN coordinates, removing from spall:' % np.sum(isnan))
print('NaN selections:')
print(spall_tdb['tdb_selection'][isnan])
print(list(spall_tdb[isnan]['name']))
print(np.unique(spall_tdb['tdb_selection']))
print('%i in ylgr' % (np.sum(spall_tdb['tdb_selection'] == 'ylgr')))

spall_tdb= spall_tdb[~isnan]
print('there are %i rows after removing nans...' % len(spall_tdb))

spall_tdb.write(datadir + 'catalogs/spall.fits', overwrite = True)