"""
Build catalogs/cal_acat.fits: the calibration sample used to validate MINESweeper versions.

  - every acat row whose Gaia EDR3 ID is in the H3 rcat (V4.0.5): H3 labels and distances
    (this includes the Sextans 'sxt' targets)
  - Jet stream targets (tdb_selection 'jet'): BHB distance track of Ferguson et al. 2022
  - Crater 2 targets ('cra2') and Sextans targets ('sxt'): dwarf-galaxy distances

Rows are copies of mage_acat rows (same columns, same ACAT_ID). Fits look stars up by
(GAIAEDR3_ID, date), so the file can be rebuilt after mage_acat is renumbered without breaking
runs in progress; it is written atomically.

    python 99_make_cal_acat.py
"""
import os
import numpy as np
from astropy.table import Table

datadir = '/n/holystore01/LABS/conroy_lab/Lab/vchandra/mage/'
H3RCAT = '/n/holystore01/LABS/conroy_lab/Lab/h3/catalogs/rcat_V4.0.5.latest_MSG.h5'
SELECTIONS = ['jet', 'cra2', 'sxt']

acat = Table.read(datadir + 'catalogs/mage_acat.fits')
h3 = Table.read(H3RCAT)
sel = np.array([str(s).strip() for s in acat['tdb_selection']])
in_h3 = np.isin(acat['GAIAEDR3_ID'], h3['GAIAEDR3_ID'])
keep = in_h3 | np.isin(sel, SELECTIONS)
cal = acat[keep]
cal['cal_group'] = np.where(np.isin(sel[keep], SELECTIONS), sel[keep], 'h3')
cal['in_h3'] = in_h3[keep]
print('calibration sample: %i rows' % len(cal))
print(dict(zip(*np.unique(cal['cal_group'], return_counts=True))))
print('of which in H3: %i' % cal['in_h3'].sum())

out = datadir + 'catalogs/cal_acat.fits'
tmp = out + '.tmp.fits'
cal.write(tmp, overwrite=True)
os.replace(tmp, out)
print('wrote %s' % out)
