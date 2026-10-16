# xmatches supplied clean table to all-band photometry on Cannon

import numpy as np
from astropy.io import ascii
from astropy.table import Table
import glob
import astropy
import os
from astropy import units as u
from astropy.coordinates import SkyCoord
import sys

print('starting script')

#infile = '/n/holyscratch01/conroy_lab/vchandra/mage/MS/ms_input/source_ids.txt'

datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'

infile = datadir + 'catalogs/spall.fits'
outfolder = datadir + 'catalogs/xgall/'

try:
	os.mkdir(outfolder)
except:
	print('folder exists!')

# XMATCH Charlie's Gaia EDR3 photometric tables to my magE stars
# Loop over Charlie's files, match my file, save as h5

charlie_cats = '/n/holystore01/LABS/conroy_lab/Lab/gaia/edr3/gall2/catalogs/'
charlie_cats = glob.glob(charlie_cats + '*')

galidx = int(sys.argv[1])
bigcat = charlie_cats[galidx]
table = Table.read(infile)

# isnan = np.isnan(table['tdb_ra']) | np.isnan(table['tdb_dec'])

#outtab = Table();

c = SkyCoord(ra=table['tdb_ra'] * u.degree, dec = table['tdb_dec']*u.degree)

# for bigcat in charlie_cats:
print('-----------')
print('Big Catalog: %s' % bigcat.split('/')[-1])

bs = bigcat.split('/')[-1].split('b')[-1].split('_')
b1 = float(bs[0])
b2 = float(bs[1][:5])
bs = np.arange(b1, b2 + 1).astype(int)

print(b1, b2)

bigtable = Table.read(bigcat)

max_sep = np.repeat(3.0, len(table)) * u.arcsec
notgaia = (table['tdb_selection'] == 'rvs') | (table['tdb_selection'] == 'tell')
max_sep[notgaia] = 20 * u.arcsec

catalog = SkyCoord(ra=bigtable['RA'] * u.degree, dec = bigtable['DEC'] * u.degree)
idx, d2d, d3d = c.match_to_catalog_sky(catalog)
sep_constraint = d2d < max_sep

# 1. targets with a Gaia source_id in their target DB: match on the ID, not on position
idcol = 'GAIAEDR3_ID' if 'GAIAEDR3_ID' in bigtable.colnames else None
if idcol is not None and 'tdb_source_id' in table.colnames:
	tid = np.asarray(table['tdb_source_id']).astype(np.int64)
	hasid = (tid > 0) & (tid != 999999)
	pos = {g: i for i, g in enumerate(np.asarray(bigtable[idcol]).astype(np.int64))}
	for j in np.where(hasid)[0]:
		k = pos.get(tid[j])
		if k is not None:
			idx[j] = k
			sep_constraint[j] = True
		# otherwise keep the positional match (older target DBs may carry DR2 source_ids)
	print('%i targets matched by source_id' % np.sum(hasid & sep_constraint))

# 2. rvs/tell standards without a source_id: within 20", take the brightest source, not the
#    nearest (6th-7th mag HIP stars were matched to G = 18-20 neighbours)
gcol = 'GAIAEDR3_G' if 'GAIAEDR3_G' in bigtable.colnames else None
if gcol is not None:
	nostd = np.where(notgaia & ~(hasid if idcol is not None and 'tdb_source_id' in table.colnames else np.zeros(len(table), bool)))[0]
	if len(nostd):
		i1, i2, sep, _ = catalog.search_around_sky(c[nostd], 20 * u.arcsec)
		for jj in np.unique(i1):
			cand = i2[i1 == jj]
			g = np.asarray(bigtable[gcol][cand], dtype=float)
			g[~np.isfinite(g)] = 99.0
			idx[nostd[jj]] = cand[np.argmin(g)]
			sep_constraint[nostd[jj]] = True
		print('%i standards matched to the brightest source within 20 arcsec' % len(np.unique(i1)))

c_matches = table[sep_constraint]
cat_matches = bigtable[idx[sep_constraint]]

outtab = astropy.table.hstack((c_matches, cat_matches))

#outtab = astropy.table.vstack((outtab, tab))

del bigtable

print('output table has %i rows' % len(outtab))
print('writing output!')
outtab.write(outfolder + 'mage_xgall_%i.fits' % galidx, overwrite = True)