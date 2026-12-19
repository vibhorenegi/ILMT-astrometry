
#from ephem import compat as ephem
from astropy.coordinates import FK5
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
import numpy as np
import sys
from novas import compat as novas
from astropy.wcs import WCS
from astropy.io import fits
import glob
import os

from config import plot_path, extras_path, offsets_path, GAIA_CATALOG



filename = sys.argv[1]
data_raw, header_raw = fits.getdata(filename,0,header=True)

date_obs = header_raw['DATE-OBS']


ast_ra,ast_dec,x,y,g_mag,pm_ra,pm_dec,parallax,N_comp=[],[],[],[],[],[],[],[],[]
with open(extras_path + "full_gaia_query_pm_1arcsec_no_companion.txt") as ip:
	crd=ip.read().splitlines(True)
for line in crd[2:]:
	row = line.split()
	ast_ra.append(float(row[3]))
	ast_dec.append(float(row[4]))
	x.append(float(row[1]))
	y.append(float(row[2]))
	pm_ra.append(float(row[8]))
	pm_dec.append(float(row[9]))
	parallax.append(float(row[10]))
	N_comp.append(int(row[11]))



from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
import numpy as np

def precess_new_astropy(ra, dec, epoch_old, epoch_new):
    """
    Precess RA/Dec from epoch_old to epoch_new.
    
    Parameters
    ----------
    ra, dec : array-like, degrees
    epoch_old : tuple (day, month, year)
    epoch_new : tuple (day, month, year)
    
    Returns
    -------
    ra_new, dec_new : ndarray, degrees
    """
    # Convert to strings for astropy Time
    #old_time = Time(f"{epoch_old[2]}-{epoch_old[1]:02d}-{epoch_old[0]:02d}", scale='utc')
    new_time = Time(f"{epoch_new[2]}-{epoch_new[1]:02d}-{epoch_new[0]:02d}", scale='utc')
    
    # Create SkyCoord object in old epoch
    #c_old = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, frame='icrs', obstime=old_time)
    c_old = SkyCoord(ra=ra*u.deg, dec=dec*u.deg, pm_ra_cosdec=pm_ra*u.mas/u.yr,
				  pm_dec=pm_dec*u.mas/u.yr, frame='icrs', obstime=Time(2016.0, format='decimalyear'))

    # Transform to new epoch
    c_new = c_old.transform_to(SkyCoord(ra=c_old.ra, dec=c_old.dec, frame='icrs', obstime=new_time))
    
    return c_new.ra.deg, c_new.dec.deg

corrected_radec = precess_new_astropy(
    ast_ra, ast_dec,
    (1, 1, 2000),
    (int(date_obs[8:10]), int(date_obs[5:7]), int(date_obs[0:4]))
)



with open(extras_path + "gaia_epoch_corrected_final_1arcsec_no_companion.txt", "w+") as d:
	d.write('id\tx\ty\t\tAst_ra\t\tAst_dec\t\tCorrected_ra\tCorrected_dec')
	for x1 in range(len(x)):
		d.write("\n%.2d\t "%(x1+1))
		d.write("%4.2f\t "%(x[x1]))
		d.write("%4.2f\t "%(y[x1]))
		d.write("%.8f\t"%(ast_ra[x1]))
		d.write("%.8f\t "%(ast_dec[x1]))
		d.write("%.8f\t "%(corrected_radec[0][x1]))
		d.write("%.8f\t "%(corrected_radec[1][x1]))
		d.write("%d\t "%(N_comp[x1]))


