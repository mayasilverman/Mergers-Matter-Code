# Figure D.1

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib import rc, rcParams
# from matplotlib.gridspec import GridSpec
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
import numpy as np
from astropy import units as u
import os
import re

import halo_analysis as halo
import utilities as ut
import sys
import gizmo_analysis as gizmo

my_directory = '/Users/maya/Documents/UCI/SIDMHydro/'
base_dir = '/Users/maya/Documents/UCI/SIDMHydro/data/dwarfs_paper1/'
simulation = 'm10b_r250_S70_DMO_k0p0005_eta0p0005'
# 'm10b_r250_S70_DMO_k0p0005_eta0p0005'
# 'm10b_r250_S30_DMO_k0p0005_e0p0005'
# 'm10b_r250_s147v24_DMO_k0p0005_e0p0005'

title= 'm10b-s70'
# 'm10b-s30'
# 'm10b-s70'
# 'm10b-vdSIDM'

figwidth = 12.0
figheight = 5.0

def find_all_scale_file(directory):
    # Regular expression to match the filenames and extract the scale value
    pattern = re.compile(r"hostdensityprofile_scale([\d\.]+)\.txt")

    # List comprehension to create a list of tuples (scale, filename) for all matching files
    scale_files = [(float(match.group(1)), filename) for filename in os.listdir(directory) if (match := pattern.match(filename))]
    
    # Use max to find the tuple with the largest scale
    if scale_files:
        # sort by scale factor (smallest → largest)
        scale_files.sort(key=lambda x: x[0])
        return scale_files
    else:
        return None

fig, axs = plt.subplots(1, 2, figsize=(figwidth, figheight),
                        gridspec_kw={'wspace': 0.3})

# --- Build custom colormap ---

vmin = 0.0
vmax = 13.8
vcenter = 8.0 # 8.7 #9.4

f = (vcenter - vmin) / (vmax - vmin)  # fractional position

# Sample each half proportional to space you want them to take
n_total = 256
n_purple = int(n_total * f)
n_green  = n_total - n_purple

# Sample only a *subset* of each colormap to avoid very dark colors
purples = plt.colormaps['Blues'](np.linspace(0.0, 0.95, n_purple))
greens  = plt.colormaps['Oranges'](np.linspace(0.95, 0.30, n_green))  
# note reversed direction for greens (dark → light)

# Stack them
colors = np.vstack((purples, greens))

custom_cmap = LinearSegmentedColormap.from_list(
    "PurpleGreen_soft", colors
)
norm = Normalize(vmin=vmin, vmax=vmax) # np.min(massforcolor) np.max(massforcolor)
# norm = TwoSlopeNorm(
#     vmin=0, #5,3.6
#     vcenter=8.7, #9.4,  8.7 # <-- white midpoint
#     vmax=13.8     # <-- max age in your data
# )
cmap = plt.colormaps['PRGn'] # viridis_r magma_r Purples

scale_files = find_all_scale_file(base_dir + simulation + '/')
for i, scale in enumerate(scale_files):
    scale_value, filename = scale
    filepath = base_dir + simulation + '/' + filename
    data = np.genfromtxt(filepath, 
                         names="r, rho, vdisp, vcirc, vmean, nptl", 
                        #  skip_header=1
                         )
    # Read the first line to get tage
    with open(filepath, 'r') as f:
        first_line = f.readline()
        tage = float(first_line.strip().split('=')[1])

    # if tage == 4.930126193690637  or tage == 8.710242190457533 or tage == 13.595226222287293 : 
    # if tage > 0 and tage < 14: 
    if tage == 8.037574214316868: # 8.710242190457533: #8.710242190457533: #9.477243838973928:
        # find where data is resolved
        nptl_cumu = np.cumsum(data['nptl'])
        resolved_indices = np.where(nptl_cumu > 200)[0]
        
        # Plot the density profile
        axs[0].plot(data['r'][resolved_indices], data['rho'][resolved_indices],
                #  label=f'Scale {scale_value:.2f}', 
                color='k')
        # plot velocity dispersion profile
        axs[1].plot(data['r'][resolved_indices], data['vdisp'][resolved_indices], 
                #  label=f'Scale {scale_value:.2f}', 
                color='k')
    else:
        # find where data is resolved
        nptl_cumu = np.cumsum(data['nptl'])
        resolved_indices = np.where(nptl_cumu > 200)[0]
        
        # Plot the density profile
        axs[0].plot(data['r'][resolved_indices], data['rho'][resolved_indices],
                #  label=f'Scale {scale_value:.2f}', 
                color=custom_cmap(norm(tage)))
        # plot velocity dispersion profile
        axs[1].plot(data['r'][resolved_indices], data['vdisp'][resolved_indices], 
                #  label=f'Scale {scale_value:.2f}', 
                color=custom_cmap(norm(tage)))


# Add a colorbar on the right
sm = plt.cm.ScalarMappable(cmap=custom_cmap, norm=norm)
sm.set_array([])  # Only needed for the colorbar
# cbar = plt.colorbar(sm, ax=[axs[2], axs[5]]) #, pad=0.2)

cbar_ax = fig.add_axes([0.90, 0.15, 0.02, 0.7])  # [left, bottom, width, height]
cbar = fig.colorbar(sm, cax=cbar_ax)
cbar.set_label(r"$t$", rotation=270, labelpad=30)


axs[0].text(0.95, 0.95, title, transform=axs[0].transAxes,
            ha='right', va='top', fontsize=20, color='k')
axs[1].text(0.95, 0.95, title, transform=axs[1].transAxes,
            ha='right', va='top', fontsize=20, color='k')

axs[0].set_xlabel(r"$r\mathrm{~[kpc]}$")
axs[0].set_ylabel(r"$\rho ~\left[ \mathrm{M_{\odot}~kpc^{-3}} \right]$")

axs[0].set_yscale('log')
axs[0].set_xscale('log')
axs[0].set_xlim(0.05, 30)
axs[0].set_ylim(1e4, 1e9)

axs[1].set_xlabel(r"$r\mathrm{~[kpc]}$")
axs[1].set_ylabel(r"$v$ [km s$^{-1}$]")

# axs[1].set_yscale('log')
axs[1].set_xscale('log')
axs[1].set_xlim(0.05, 30)
axs[1].set_ylim(20, 60)

# axs.legend(fontsize=17, loc=4)
# axs[1].legend(fontsize=10)

fig.subplots_adjust(hspace=0.0)
fig.savefig(my_directory + f"plots/{simulation}_hostdispersionprofile_custom.pdf", bbox_inches='tight')
