
import numpy as np
#from lmfit import Model
from astropy.io.fits import getdata
import sep
from astropy.wcs import WCS
#from astropy import wcs
#from astropy.coordinates import SkyCoord
import glob
import sys
#from astropy import units as u
from astroquery.gaia import Gaia
import warnings
warnings.filterwarnings('ignore')#,category=DeprecationWarning)
import matplotlib.pyplot as plt
from astropy.stats import sigma_clip
import matplotlib.patches as mpatches
from scipy.stats import norm
import warnings
import os
from scipy.optimize import curve_fit
warnings.filterwarnings('ignore')
import time
start = time.time()
#**************************************************************************


def circ_mean_deg(ra_deg):
    z = np.exp(1j * np.deg2rad(ra_deg))
    return (np.rad2deg(np.angle(np.mean(z))) + 360.0) % 360.0

def unwrap_around_ref(ra, ra_ref):
    # continuous values near ra_ref (no 360→0 break)
    return ra_ref + ((ra - ra_ref + 180.0) % 360.0 - 180.0)



from config import plot_path, extras_path, offsets_path, GAIA_CATALOG



filename = sys.argv[1]
print('\n Filename ',filename)
data, header = getdata(filename,0,header=True)

data = np.asarray(data,dtype=float)
#data = data.byteswap().newbyteorder()
x_matrix,y_matrix=[],[]
bkg=sep.Background(data)#,bw=1000,bh=1000,fw=3,fh=3)
bkg_image=bkg.back()
bkg_rms = bkg.rms()
back_sub_data = data - bkg_image
try:
	sep.set_extract_pixstack(600000)
	objects=sep.extract(back_sub_data,5,err=bkg.globalrms,maskthresh=20000,minarea=10)
except:
	sep.set_extract_pixstack(1500000)
	objects=sep.extract(back_sub_data,15,err=bkg.globalrms,maskthresh=20000,minarea=10)
x_matrix.append(objects['x'])
y_matrix.append(objects['y'])
xy = list(zip(x_matrix[0],y_matrix[0]))

print(len(xy),' sources detected in image.')

w1 = WCS(header)
ra_dec = w1.pixel_to_world(x_matrix[0],y_matrix[0])
ra_det = ra_dec.icrs.ra.value
dec_det = ra_dec.icrs.dec.value


ra_ref = circ_mean_deg(ra_det)                # use detections to anchor
ra_det_unw = unwrap_around_ref(ra_det, ra_ref)
ra_dec_det = list(zip(ra_det,dec_det))
ra_min, ra_max = np.min(ra_det_unw), np.max(ra_det_unw)


print('RA range: ',ra_min,ra_max)

from astropy.table import Table
gaia_dat = Table.read(GAIA_CATALOG, format='fits')
gaia_all_ra,gaia_all_dec,gaia_all_mag = gaia_dat['ra'].data, gaia_dat['dec'].data,gaia_dat['phot_g_mean_mag'].data
gaia_all_pmra, gaia_all_pmdec, gaia_all_parallax = gaia_dat['pmra'].data,gaia_dat['pmdec'].data,gaia_dat['parallax'].data
gaia_all_bp_rp = gaia_dat['bp_rp']
gaia_all_ra_unw = unwrap_around_ref(gaia_all_ra, ra_ref)

id_range = np.where( (gaia_all_ra_unw > ra_min-0.1) & (gaia_all_ra_unw < ra_max+0.1))[0]
gaia_all_ra_unw = gaia_all_ra_unw[id_range]
gaia_all_ra,gaia_all_dec,gaia_all_mag = gaia_all_ra[id_range],gaia_all_dec[id_range],gaia_all_mag[id_range]
gaia_all_pmra, gaia_all_pmdec, gaia_all_parallax = gaia_all_pmra[id_range], gaia_all_pmdec[id_range], gaia_all_parallax[id_range]
gaia_all_bp_rp = gaia_all_bp_rp[id_range]


from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u

t_obs = Time(header['DATE-OBS'] + 'T' + header['UTSTART'])
gaia0 = SkyCoord(
    ra=gaia_all_ra*u.deg, dec=gaia_all_dec*u.deg,
    pm_ra_cosdec=gaia_all_pmra*u.mas/u.yr,
    pm_dec=gaia_all_pmdec*u.mas/u.yr,
    obstime=Time(2016.0, format='decimalyear')
)
gaia_obs = gaia0.apply_space_motion(new_obstime=t_obs)

from astropy.coordinates import FK5
gaia_fk5 = gaia_obs.transform_to(FK5(equinox=Time(header['EQUINOX'], format='decimalyear')))


# Overwrite arrays with epoch-matched values
gaia_all_ra  = gaia_obs.ra.deg
gaia_all_dec = gaia_obs.dec.deg



'''######### Added new stuff for epoch conversion

from astropy.coordinates import SkyCoord, Distance
from astropy.time import Time
from astropy import units as u

##################################################################################

def sdss_query(ra,dec,rad = 2.0):
    tar_ra_unw = unwrap_around_ref(ra, ra_ref)
    tar_dec = dec
    sep_ra = abs(gaia_all_ra_unw - tar_ra_unw ) * np.cos(np.radians((gaia_all_dec + tar_dec)/2))
    sep_dec  = abs(gaia_all_dec - tar_dec)
    sep = np.sqrt( (sep_ra)**2 + (sep_dec)**2)
    #print(np.min(sep))
    id_cntrprt = np.where(sep <= (rad/3600))
    gaia_ra,gaia_dec,gaia_mag = gaia_all_ra[id_cntrprt],gaia_all_dec[id_cntrprt],gaia_all_mag[id_cntrprt]
    gaia_pmra,gaia_pmdec,gaia_parallax = gaia_all_pmra[id_cntrprt], gaia_all_pmdec[id_cntrprt], gaia_all_parallax[id_cntrprt]
    gaia_bp_rp = gaia_all_bp_rp[id_cntrprt]
    #print(tar_ra,tar_dec,'\t',gaia_ra,gaia_dec, len(gaia_ra),len(gaia_dec))
    n_comp = len(gaia_ra)
    return [gaia_ra[0], gaia_dec[0],gaia_mag[0],gaia_pmra[0],gaia_pmdec[0],gaia_parallax[0],n_comp,gaia_bp_rp[0]]

ra_dec_cat,ra_dec_ref,xy_ref =[],[],[]

#for i in range(20):
for i in range(len(xy)):
    try:
        ra_dec_cat.append(sdss_query(ra_dec_det[i][0],ra_dec_det[i][1]))
        ra_dec_ref.append(ra_dec_det[i])
        xy_ref.append(xy[i])
    except:
        pass


print(len(ra_dec_cat),' sources matched with GAIA ',' out of ',len(ra_dec_det))
'''


from scipy.spatial import cKDTree
import numpy as np

# --- Parameters ---
rad_arcsec = 2.0  # matching radius in arcseconds

# --- Prepare detection coordinates (already unwrapped) ---
det_ra_unw  = unwrap_around_ref(ra_det, ra_ref)
det_dec     = np.array([r[1] for r in ra_dec_det])

# --- Prepare Gaia coordinates (use unwrapped RA after epoch propagation) ---
gaia_ra_unw = unwrap_around_ref(gaia_all_ra, ra_ref)
gaia_dec    = gaia_all_dec

# --- Project to Cartesian for small-angle matching ---
gaia_xy = np.c_[gaia_ra_unw * np.cos(np.radians(gaia_dec)), gaia_dec]
det_xy  = np.c_[det_ra_unw  * np.cos(np.radians(det_dec)), det_dec]

# --- Remove any NaN or inf values in Gaia ---
mask_finite = np.isfinite(gaia_xy).all(axis=1)
if not np.all(mask_finite):
    #print(f"⚠️ Removing {np.sum(~mask_finite)} invalid Gaia entries (NaN/inf).")
    gaia_xy          = gaia_xy[mask_finite]
    gaia_all_ra      = gaia_all_ra[mask_finite]
    gaia_all_dec     = gaia_all_dec[mask_finite]
    gaia_all_mag     = gaia_all_mag[mask_finite]
    gaia_all_pmra    = gaia_all_pmra[mask_finite]
    gaia_all_pmdec   = gaia_all_pmdec[mask_finite]
    gaia_all_parallax= gaia_all_parallax[mask_finite]
    gaia_all_bp_rp   = gaia_all_bp_rp[mask_finite]

# --- Build KDTree for Gaia catalog ---
tree = cKDTree(gaia_xy)

# --- Query all detections at once within 2 arcsec ---
dist, idx = tree.query(det_xy, distance_upper_bound=rad_arcsec/3600.0)

# --- Valid matches ---
valid = np.isfinite(dist) & (dist < rad_arcsec/3600.0)

ra_dec_cat, ra_dec_ref, xy_ref = [], [], []

# --- Collect matched entries (equivalent to sdss_query) ---
for i in np.where(valid)[0]:
    j = idx[i]
    ra_dec_cat.append([
        gaia_all_ra[j],
        gaia_all_dec[j],
        gaia_all_mag[j],
        gaia_all_pmra[j],
        gaia_all_pmdec[j],
        gaia_all_parallax[j],
        1,  # one match per detection (same as n_comp=1)
        gaia_all_bp_rp[j]
    ])
    ra_dec_ref.append([det_ra_unw[i], det_dec[i]])
    xy_ref.append(xy[i])

print(len(ra_dec_cat), "sources matched with GAIA", "out of", len(ra_dec_det))



'''ra_dec_cat,ra_dec_ref,xy_ref =[],[],[]


from scipy.spatial import cKDTree

# Convert all Gaia and detection coordinates to projected (x, y) space
det_ra = np.array([r[0] for r in ra_dec_det])
det_dec = np.array([r[1] for r in ra_dec_det])


# Build KDTree for Gaia
gaia_xy = np.c_[gaia_all_ra * np.cos(np.radians(gaia_all_dec)), gaia_all_dec]

# --- Remove any NaN or inf values ---
mask_finite = np.isfinite(gaia_xy).all(axis=1)
if not np.all(mask_finite):
    #print(f"⚠️ Removing {np.sum(~mask_finite)} invalid Gaia entries (NaN/inf) before KDTree.")
    gaia_xy = gaia_xy[mask_finite]
    gaia_all_ra = gaia_all_ra[mask_finite]
    gaia_all_dec = gaia_all_dec[mask_finite]
    gaia_all_mag = gaia_all_mag[mask_finite]
    gaia_all_pmra = gaia_all_pmra[mask_finite]
    gaia_all_pmdec = gaia_all_pmdec[mask_finite]
    gaia_all_parallax = gaia_all_parallax[mask_finite]
    gaia_all_bp_rp = gaia_all_bp_rp[mask_finite]

tree = cKDTree(gaia_xy)


# Query all detections at once (within 1 arcsec)
det_xy = np.c_[det_ra * np.cos(np.radians(det_dec)), det_dec]
dist, idx = tree.query(det_xy, distance_upper_bound=1.0/3600)

# Valid matches
valid = np.isfinite(dist) & (dist < 1.0/3600)

for i in np.where(valid)[0]:
    j = idx[i]
    ra_dec_cat.append([
        gaia_all_ra[j],
        gaia_all_dec[j],
        gaia_all_mag[j],
        gaia_all_pmra[j],
        gaia_all_pmdec[j],
        gaia_all_parallax[j],
        1,  # one match per detection here
        gaia_all_bp_rp[j]
    ])
    ra_dec_ref.append([det_ra[i], det_dec[i]])
    xy_ref.append(xy[i])

print(len(ra_dec_cat), "sources matched with GAIA", "out of", len(ra_dec_det))
'''


#*****************************************************************************************
def plot_astrometry(xpix, ypix, RA_new, DEC_new, RA_cat, DEC_cat, save_file_name):
    fnt_sz, leg_sz = 12, 10
    plt.figure(1, figsize=(14,8))
    plt.subplots_adjust(wspace=0.35, hspace=0.45)

    # 1) on-sky residuals (RA includes cos(Dec))
    ra_res_as  = (RA_new - RA_cat) * np.cos(np.radians(DEC_cat)) * 3600.0
    dec_res_as = (DEC_new - DEC_cat) * 3600.0

    # 2) single mask so arrays keep identical length
    base_valid = (np.isfinite(xpix) & np.isfinite(ypix) &
                  np.isfinite(ra_res_as) & np.isfinite(dec_res_as))

    # 3) sigma-clip and apply SAME keep mask to x/y and residuals
    ra_clip = sigma_clip(ra_res_as[base_valid],  sigma=3)
    de_clip = sigma_clip(dec_res_as[base_valid], sigma=3)
    keep = (~ra_clip.mask) & (~de_clip.mask)

    xfv  = xpix[base_valid][keep]
    yfv  = ypix[base_valid][keep]
    rra  = ra_res_as[base_valid][keep]
    rde  = dec_res_as[base_valid][keep]

    # Panel 1: RA residual vs Y pixel
    ax1 = plt.subplot(2, 2, 1)
    plt.xlabel('Along RA pixel (y)', fontsize=fnt_sz)
    plt.ylabel('RA_cal − RA_cat (arcsec)', fontsize=fnt_sz)
    sc1 = plt.scatter(yfv, rra, c=xfv, marker='.', s=2)
    plt.colorbar(sc1, label="X pixel", orientation="vertical")

    # Panel 2: RA histogram + Gaussian fit
    ax2 = plt.subplot(2, 2, 2)
    nbins = 75
    n, bins, _ = ax2.hist(rra, nbins, density=True, facecolor='grey', alpha=0.5)
    centers = 0.5*(bins[1:]+bins[:-1])
    mu_ra = float(np.nanmean(rra)); sig_ra = float(np.nanstd(rra))
    # soft fit (won't crash)
    try:
        pars, _ = curve_fit(lambda x, mu, sig: norm.pdf(x, loc=mu, scale=sig),
                            centers, n, p0=[mu_ra, max(sig_ra,1e-3)], maxfev=10000)
        mu_ra, sig_ra = pars[0], pars[1]
        ax2.plot(centers, norm.pdf(centers,*pars), 'k--', linewidth=2)
    except Exception:
        pass
    plt.xlabel('RA_cal − RA_cat (arcsec)', fontsize=fnt_sz); plt.ylabel('PDF', fontsize=fnt_sz)
    handles, labels = plt.gca().get_legend_handles_labels()
    empty_patch = mpatches.Patch(color='none'); handles.append(empty_patch)
    labels.append(r'$\mu$=' + f'{mu_ra:.2f}\n' + r'$\sigma$=' + f'{sig_ra:.2f}')
    plt.legend(handles, labels, frameon=False, loc='upper left', prop={'size': leg_sz})

    # Panel 3: Dec residual vs X pixel
    ax3 = plt.subplot(2, 2, 3)
    plt.xlabel('Along DEC pixel (x)', fontsize=fnt_sz)
    plt.ylabel('Dec_cal − Dec_cat (arcsec)', fontsize=fnt_sz)
    sc3 = plt.scatter(xfv, rde, c=yfv, marker='.', s=2)
    plt.colorbar(sc3, label="Y pixel", orientation="vertical")

    # Panel 4: Dec histogram + Gaussian fit
    ax4 = plt.subplot(2, 2, 4)
    n, bins, _ = ax4.hist(rde, nbins, density=True, facecolor='grey', alpha=0.5)
    centers = 0.5*(bins[1:]+bins[:-1])
    mu_de = float(np.nanmean(rde)); sig_de = float(np.nanstd(rde))
    try:
        pars, _ = curve_fit(lambda x, mu, sig: norm.pdf(x, loc=mu, scale=sig),
                            centers, n, p0=[mu_de, max(sig_de,1e-3)], maxfev=10000)
        mu_de, sig_de = pars[0], pars[1]
        ax4.plot(centers, norm.pdf(centers,*pars), 'k--', linewidth=2)
    except Exception:
        pass
    plt.xlabel('Dec_cal − Dec_cat (arcsec)', fontsize=fnt_sz); plt.ylabel('PDF', fontsize=fnt_sz)
    handles, labels = plt.gca().get_legend_handles_labels()
    empty_patch = mpatches.Patch(color='none'); handles.append(empty_patch)
    labels.append(r'$\mu$=' + f'{mu_de:.2f}\n' + r'$\sigma$=' + f'{sig_de:.2f}')
    plt.legend(handles, labels, frameon=False, loc='upper left', prop={'size': leg_sz})

    plt.suptitle('Initial (from coarse astrometry) astrometric offsets in J2000 ')
    plt.savefig(save_file_name, bbox_inches='tight')
    plt.clf(); plt.cla(); plt.close()

#print(len(xy_ref[0]),len(xy_ref[1]),len(ra_dec_ref[0]),len(ra_dec_ref[1]),len(ra_dec_cat[0]),len(ra_dec_cat[1]))
# Extract RA/DEC from ra_dec_ref
RA_new = np.array([r[0] for r in ra_dec_ref])
DEC_new = np.array([r[1] for r in ra_dec_ref])

# Extract RA/DEC from ra_dec_cat (sdss_query output)
RA_g = np.array([r[0] for r in ra_dec_cat])
DEC_g = np.array([r[1] for r in ra_dec_cat])

# Extract x/y pixels
xpix = np.array([xy[0] for xy in xy_ref])
ypix = np.array([xy[1] for xy in xy_ref])

#plot_astrometry(xy_ref[0],xy_ref[1],ra_dec_ref[0],ra_dec_ref[1],ra_dec_cat[0],ra_dec_cat[1],'/Users/vibhorenegi/Codes/ILMT/ILMT_astrometry/plots/%s_final_offsets_plot.pdf'%(os.path.basename(filename)[0:-5]))

plot_astrometry(xpix, ypix, RA_new, DEC_new, RA_g, DEC_g,
                plot_path+'%s_initial_plot.pdf' % (os.path.basename(filename)[0:-5]))





with open(extras_path + "full_gaia_query_pm_1arcsec_no_companion.txt", "w+") as d:
    d.write('id\tx\ty\tGaia_ra\t\tGAIA_dec\t\tAstro_ra\tAstro_dec\tSDSS_gmag\tPM_RA\tPM_DEC\tParallax\tN_comp\tBP_RP\n')
    for x in range(len(ra_dec_cat)):
        d.write("\n%.2d\t "%(x+1))
        d.write("%4.2f\t "%(xy_ref[x][0]))
        d.write("%4.2f\t "%(xy_ref[x][1]))
        d.write("%.9f\t"%(ra_dec_cat[x][0]))
        d.write("%.9f\t "%(ra_dec_cat[x][1]))
        d.write("%.9f\t "%(ra_dec_ref[x][0]))
        d.write("%.9f\t "%(ra_dec_ref[x][1]))
        d.write("%.9f\t "%(ra_dec_cat[x][2]))
        d.write("%.9f\t "%(ra_dec_cat[x][3]))
        d.write("%.9f\t "%(ra_dec_cat[x][4]))
        d.write("%.9f\t "%(ra_dec_cat[x][5]))
        d.write("%d\t "%(ra_dec_cat[x][6]))
        d.write("%.5f\t "%(ra_dec_cat[x][7]))


print('written to file: full_gaia_query_pm_1arcsec_no_companion.txt')
end = time.time()
print(end-start,' secs taken')


#*****************************************************************************************
