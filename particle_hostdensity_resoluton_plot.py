# Figure B.1

import halo_analysis as halo
import utilities as ut
import gizmo_analysis as gizmo
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.cm import get_cmap
from matplotlib.colors import LogNorm
from matplotlib.colorbar import ColorbarBase
from matplotlib import font_manager
import matplotlib.patches as patches
from matplotlib.lines import Line2D

from scipy.interpolate import interp1d
import os
import re
import h5py
from colossus.cosmology import cosmology
from colossus.halo import profile_nfw
import pandas as pd

from astropy.cosmology import FlatLambdaCDM
import astropy.units as u

base_dir = '/Users/maya/Documents/UCI/SIDMHydro/data/dwarfs_paper1/'

simulations = [
    # 'm10b_dmo_S70_fixed20_G2024_highres',
    # 'm10b_r250_S70_DMO_k0p0005_eta0p0005',
    # 'm10b_S70_DMO_L12_k0p0005_e0p0005',
    # 'm10b_S70_DMO_L11_k0p0005_e0p0005',
    # 'm10i_S70',
    'm10i_r250_S70_DMO_k0p0005_eta0p0005',
    'm10i_S70_DMO_L12_k0p0005_e0p0005',
    'm10i_S70_DMO_L11_k0p0005_e0p0005',
]

labels = [
    # 'L13 (Fiducial)',
    # 'L12',
    # 'L11',
    'res3 (Fiducial)',
    'res4',
    'res5',
]

CB_color = [
    "#377eb8",
    "#ff7f00",
    "#4daf4a",
    "#f781bf",
    "#a65628",
    "#984ea3",
    "#999999",
    "#e41a1c",
    "#dede00",
    "#CA3542",
    "#276748",
    "#005AB5",
    "#DC3220",
    "#A11E22",
    "#DF6747",
    "#EBA631",
]

colors = [
        #   CB_color[2],
        #   "#2b7b2b",
        #   "#0d2e0d",
          CB_color[15],
          "#B97B0E",
          "#5C3A0A",
]

fig, axs = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
plt.subplots_adjust(wspace=0) # , hspace=0.25
axs[0].set_xlim(0.1, 50)
axs[1].set_xlim(0.1, 50)
axs[0].set_ylim(1e3, 1e10)


# Optional: To remove redundant y-tick labels
for ax in [axs[1]]:
    plt.setp(ax.get_yticklabels(), visible=False)


for i, sim in enumerate(simulations):
    simulation_directory = os.path.join(base_dir, sim)
    sim_basename = os.path.basename(simulation_directory)
    early_file = os.path.join(base_dir, sim, 
                              f'hostdensityprofile_scale0.2375.txt')
                            #   f'hostdensityprofile_scale0.4174603.txt')
    data_den_early = np.genfromtxt(
        early_file,
        names="r, den, veldisp, vcirc, vmean, nptl", 
    ).view(
        np.recarray
    )  # created in master.py
    tage_early = float(open(early_file).readline().split('=')[1])

    # find where data is resolved
    nptl_cumu_early = np.cumsum(data_den_early.nptl)
    resolved_indices_early = np.where(nptl_cumu_early > 200)[0]
    power_indices_early = np.where(nptl_cumu_early > 2500)[0][0]  # find where nptl > 2500
    power_rad_early = data_den_early.r[power_indices_early]
    axs[0].plot(data_den_early.r[resolved_indices_early], data_den_early.den[resolved_indices_early], label=labels[i], color=colors[i])
    # axs[0].axvline(x=power_rad_early, color=colors[i], linestyle='--', linewidth=1.5)

    # if os.path.exists(base_dir + sim_basename + f'hostdensityprofile_scale0.4761905.txt'): #f'/hostdensityprofile_scale0.9904459.txt'):
    late_file = os.path.join(base_dir, sim_basename, 
                              f'hostdensityprofile_scale0.4539683.txt')
                            #   f'hostdensityprofile_scale0.6671975.txt')
    data_den_late = np.genfromtxt(
        late_file,
        names="r, den, veldisp, vcirc, vmean, nptl", 
    ).view(
        np.recarray
    )  # created in master.py
    tage_late = float(open(late_file).readline().split('=')[1])

    # find where data is resolved
    nptl_cumu_late = np.cumsum(data_den_late.nptl)
    resolved_indices_late = np.where(nptl_cumu_late > 200)[0]
    power_indices_late = np.where(nptl_cumu_late > 2500)[0][0]  # find where nptl > 2500
    power_rad_late = data_den_late.r[power_indices_late]

    axs[1].plot(data_den_late.r[resolved_indices_late], data_den_late.den[resolved_indices_late], label=labels[i], color=colors[i])
    # axs[1].axvline(x=power_rad_late, color=colors[i], linestyle='--', linewidth=1.5)




# axs[0].plot([0.1, 1], [2e7, 2e7], color='gray', linestyle='--', zorder=0)
# axs[0].plot([0.1, 1], [7e7, 7e7], color='gray', linestyle='--', zorder=0)
# axs[0].plot([0.1, 0.1], [2e7, 7e7], color='gray', linestyle='--', zorder=0)
# axs[0].plot([1, 1], [2e7, 7e7], color='gray', linestyle='--', zorder=0)
# axs[0].plot([1, 100], [7e7, 2e9], color='gray', linestyle='--', zorder=0)
# axs[0].plot([1, 100], [2e7, 2e6], color='gray', linestyle='--', zorder=0)

# axs.plot(data_den.r, data_den.den, color=CB_color[0], label=f'{sim_title}')
axs[0].set_xlabel(r"$r\mathrm{~[kpc]}$")
axs[1].set_xlabel(r"$r\mathrm{~[kpc]}$")
axs[0].set_ylabel(r"$\rho ~\left[\mathrm{M_{\odot}~kpc^{-3}}\right]$")
axs[0].set_yscale('log')
axs[1].set_yscale('log')
axs[0].set_xscale('log')
axs[1].set_xscale('log')
# axs[1,0].set_xscale('log')
# axs[1,1].set_xscale('log')
# axs[0].set_title(r'$t_{\rm age} = 2.0 $ Gyr', pad=10, fontsize=22)
# axs[1].set_title(r'$t_{\rm age} = 5.2 $ Gyr', pad=10, fontsize=22)
axs[0].set_title(fr'$t = {tage_early:.1f} $ Gyr', pad=10, fontsize=22)
axs[1].set_title(fr'$t = {tage_late:.1f} $ Gyr', pad=10, fontsize=22)
# axs[0].legend(ncol=2, columnspacing=0.5, fontsize=18)
axs[0].text(0.95, 0.95, "m10i-s70", transform=axs[0].transAxes,
            ha='right', va='top', fontsize=20, color='k')
axs[1].legend(ncol=1, loc='upper right', fontsize=18)
# axs.set_ybound(1e2, 1e10)

# axs[0].xaxis.set_major_locator(ticker.FixedLocator([0.1, 1, 10, 100]))
# axs[0].xaxis.set_major_formatter(ticker.FixedFormatter(['0.1', '1', '10', '']))
# axs[1].xaxis.set_major_locator(ticker.FixedLocator([0.1, 1, 10, 100]))
# axs[1].xaxis.set_major_formatter(ticker.FixedFormatter(['0.1', '1', '10', '100']))

# axs[0].yaxis.set_minor_locator(ticker.FixedLocator([1e3, 1e5, 1e7, 1e9]))
# axs[0].yaxis.set_minor_formatter(ticker.FixedFormatter(['', '', '', '']))
axs[0].yaxis.set_major_locator(ticker.FixedLocator([1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10]))


fig.savefig("/Users/maya/Documents/UCI/SIDMHydro/plots/m10i_ke0005_resolution_densityevo_tage_nopow.pdf", bbox_inches='tight')
