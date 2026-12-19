
# for checking 25 stars and plotting histogram
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from lmfit import Model
import math
from lmfit import Model
from itertools import combinations as comb
from scipy.stats import norm
from astropy.io.fits import getdata
import sep
from astropy.io import fits
import os

from config import plot_path, extras_path, offsets_path, GAIA_CATALOG


x,y,gaia_ra,gaia_dec,cor_ra,cor_dec,g_mag=[],[],[],[],[],[],[]
pm_ra,pm_dec,parallax,N_comp=[],[],[],[]
z = extras_path + 'gaia_epoch_corrected_final_1arcsec_no_companion.txt'
with open(z) as ip:
    f = ip.read().splitlines(True)
    for line in f[1:]:  
        row = line.split()
        x.append(float(row[1]))
        y.append(float(row[2]))
        gaia_ra.append(float(row[3]))
        gaia_dec.append(float(row[4]))
        cor_ra.append(float(row[5]))
        cor_dec.append(float(row[6]))
        N_comp.append(int(row[7]))


id_nans = np.argwhere(~np.isnan(cor_ra))
x,y,gaia_ra,gaia_dec,cor_ra,cor_dec,N_comp = np.array(x)[id_nans],np.array(y)[id_nans],np.array(gaia_ra)[id_nans],np.array(gaia_dec)[id_nans],np.array(cor_ra)[id_nans],np.array(cor_dec)[id_nans],np.array(N_comp)[id_nans]

id_isolated = np.where(np.array(N_comp)==1)[0]
x,y,gaia_ra,gaia_dec,cor_ra,cor_dec,N_comp = np.array(x)[id_isolated],np.array(y)[id_isolated],np.array(gaia_ra)[id_isolated],np.array(gaia_dec)[id_isolated],np.array(cor_ra)[id_isolated],np.array(cor_dec)[id_isolated],np.array(N_comp)[id_isolated]


#**********************************************************************************************************************************
x1 = np.array(x)
y1 = np.array(y)

y0 = 18432.0
x0 = 2048.0

#*******************************************************************************************
#**************************** Using LMFit **************************************************

#*******************************************************************************************

def func(X,g1,f1,g2,f2,g3,f3,g5):
    x = X[0]
    y = X[1]

    ra  = f1 + ((x-x0) * f2) + ((y-y0) * f3)
    dec = g1 + ((y-y0) * g2) + ((x-x0) * g3) + ((x-x0)*(x-x0)*g5)

    return np.concatenate((ra,dec))


# --- minimal fix: unwrap RA around a reference so there's no 360→0 break ---
# circular-mean reference RA
z = np.exp(1j * np.deg2rad(cor_ra))
ra_ref = (np.rad2deg(np.angle(np.mean(z))) + 360) % 360
# unwrapped target RA
cor_ra_unw = ra_ref + ((cor_ra - ra_ref + 180) % 360 - 180)



fmodel=Model(func)
params= fmodel.make_params(g1=10,f1=10,g2=10,f2=10,g3=10,f3=10,g5=10)
#result=fmodel.fit(np.concatenate((cor_ra,cor_dec)),params,X=(x1,y1))
result = fmodel.fit(np.concatenate((cor_ra_unw, cor_dec)), params, X=(x1, y1))



# safer: pull params by name in intended order
best = result.best_values
popt = [best[k] for k in ('g1','f1','g2','f2','g3','f3','g5')]




p5 = func((x1, y1), *popt)
hf = int(len(p5) / 2)

# split predictions
ras_unw = p5[:hf]
decs    = p5[hf:]

# re-wrap RA to [0, 360) if you need conventional angles
ras = ras_unw % 360.0
#*******************************************************************************************

#*****************Plots******************

RA_deg_all = ras
DEC_deg_all = decs



from astropy.stats import sigma_clip

import seaborn as sns
from scipy import stats
import matplotlib.patches as mpatches
import glob
import sys
filename = sys.argv[1]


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

    plt.suptitle('Astrometric offsets in the observation epoch ')
    plt.savefig(save_file_name, bbox_inches='tight')
    plt.clf(); plt.cla(); plt.close()

plot_astrometry(x,y,RA_deg_all,DEC_deg_all,cor_ra,cor_dec,'%s%s_obs_plot.pdf'%(plot_path,os.path.basename(filename)[0:-5]))

fitsname = filename
data, header = getdata(fitsname,0,header=True)
header.append('f1')
header['f1']= popt[1]
header.append('f2')
header['f2']= popt[3]
header.append('f3')
header['f3']= popt[5]
header.append('g1')
header['g1']= popt[0]
header.append('g2')
header['g2']= popt[2]
header.append('g3')
header['g3']= popt[4]
header.append('g5')
header['g5']= popt[6]
header.append('relation')
header['relation']= 'RA = f1 + ((x-x0) * f2) + ((y-y0) * f3)  and DEC = g1 + ((y-y0) * g2) + ((x-x0) * g3) + ((x-x0)*(x-x0)*g5)'
fits.writeto(extras_path + '%s_ast.fits'%(os.path.basename(fitsname)[:-5]),data,header,overwrite=True)
