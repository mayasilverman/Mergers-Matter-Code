# Figure C.1.b

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib import rc, rcParams
# from matplotlib.gridspec import GridSpec
from matplotlib import font_manager
import matplotlib.patches as patches
from matplotlib.ticker import MultipleLocator
import numpy as np
from astropy import units as ut
import os
from colossus.halo import profile_nfw
import halo_analysis as halo
import utilities as ut
import sys
import gizmo_analysis as gizmo

my_directory = '/Users/maya/Documents/UCI/SIDMHydro/'
base_dir = '/Users/maya/Documents/UCI/SIDMHydro/data/dwarfs_paper1/'

xpositionsmaj = [0.1, 1, 10, 100]
xlabelsmaj = ["0.1", "1", "10", "100"]
xpositionsmin = [
    1,
    2,
    3,
    4,
    6,
    7,
    8,
    9,
    11,
    12,
    13,
    14,
]
xlabelsmin = [
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
    "",
]
# ypositionsmaj = [1, 10, 100, 1000]
# ylabelsmaj = ["1", "10", ""]
# ypositionsmin = [2,3,4,5,6,7,8,9]
# ylabelsmin = ['2', '3', '4', '5','','','','']
ypositionsmaj = [1, 10]
ylabelsmaj = ["1", "10"]
ypositionsmin = [2,3,4,5,6,7,8,9]
ylabelsmin = ['2', '3', '4', '5','','','','']
ticklabelsize = 16
xlimmin = 0.05
xlimmax = 200
ylimmax = 11
ylimmin = 0.8
figwidth = 5.0
figheight = 5.0


simulations = [
    # 'm10q_dmo_S70_rerun',
    # 'm10d_dmo_S70',
    # 'm10i_S70',
    # # 'm10b_dmo_S70_511snaps',
    # 'm10b_dmo_S70_fixed20_G2024_highres',
    # 'm10f_dmo_S70_rerun',
    # 'm10j_S70',
    'm10q_r250_S70_DMO_k0p0005_eta0p0005',
    'm10d_r250_S70_DMO_k0p0005_eta0p0005',
    'm10i_r250_S70_DMO_k0p0005_eta0p0005',
    'm10b_r250_S70_DMO_k0p0005_eta0p0005',
    'm10b_r250_S30_DMO_k0p0005_e0p0005',
    # 'm10b_r250_s147v24_DMO_k0p0005_e0p0005',
    'm10f_r250_S70_DMO_k0p0005_eta0p0005',
    'm10j_r250_S70_DMO_k0p0005_eta0p0005',
    ]

labels = [
    'm10q-s70',
    'm10d-s70',
    'm10i-s70',
    # 'm10b-s70-511snaps',
    'm10b-s70',
    'm10b-s30',
    # 'm10b-vdSIDM',
    'm10f-s70',
    'm10j-s70',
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
          CB_color[7], 
          CB_color[1], 
          CB_color[15],
        #   CB_color[15],
        #   CB_color[15],
        #   CB_color[3],
          CB_color[2],
          CB_color[2],
        #   CB_color[2],
          CB_color[0],
          CB_color[5],
]

linestyles = [
    '-',
    '-',
    # # ':',
    # # '--',
    '-',
    '-',
    ':',
    '-',
    '-',
    # (0, (3, 1, 1, 1, 1, 1)),
    # '-',
]

shapes = [
    'o',
    's',
    'D',
    'v',
    '^',
    '*',
]

fig, axs = plt.subplots(1, 1, figsize=(figwidth, figheight))

# first plot the analytic core density and radius
# read data from csv file
analytic_data = np.genfromtxt(
        '/Users/maya/Documents/UCI/SIDMHydro/data/analyticmodel_rhocrcnorm.csv',
        skip_header=1, delimiter=',',
        names="t, rhoc_norm, r_norm", 
    ).view(
        np.recarray
    )

for i, sim in enumerate(simulations):

    # read core density evolution
    try:
        core_data = np.genfromtxt(
            base_dir + sim + '/analyticdenfit.txt',
            names="a, tage, rhoc, r0, rcore, vdispc, chi2, x, y, z", 
        ).view(
            np.recarray
        )  # created in master.py
    except:
        try:
            core_data = np.genfromtxt(
                base_dir + sim + '/analyticdenfit.txt',
                names="a, tage, rhoc, r0, rcore, chi2, x, y, z", 
            ).view(
                np.recarray
            )  # created in master.py
        except:
            core_data = np.genfromtxt(
                base_dir + sim + '/analyticdenfit.txt',
                names="a, tage, rhoc, r0, rcore, chi2", 
            ).view(
                np.recarray
            )  # created in master.py

    # calculate y axis values
    a = 4./np.sqrt(np.pi)
    G = 4.301e-6  # (km/s)^2 kpc / M_solar
    h = 0.702
    yval = np.sqrt(4/9 * np.pi * G * core_data.rhoc * core_data.rcore**2 / (core_data.vdispc**2))
    # yval = core_data.rcore / core_data.r0

    tage_mask = core_data.tage > 2
    axs.plot(
        core_data.tage[tage_mask],
        yval[tage_mask],
        color=colors[i],
        label=labels[i],
        ls=linestyles[i],
        # alpha=0.5,
        # marker=shapes[i],
    )
    print(labels[i], yval[tage_mask])

axs.axhline(y=np.sqrt(5.17/9), #np.sqrt(2**(2/3)-1), # 0.7664209365408798
    color='gray',
    linestyle='--',
    # linewidth=1.0,       # thinner line
    # label=rf'Model$\hfill\\y={np.sqrt(5.17/9):.3f}$',
    # label=r'$r_{\rm core} = r_0 \sqrt{2^{2/3}-1}$',
    # label=r'$r_{\rm core} = 0.757 ~r_0 $',
)
axs.text(11, np.sqrt(5.17/9)-0.002, 
         r'$0.757$', 
         color='gray', 
         va='top', ha='left',
         fontsize=15
        )
# axs.legend(fontsize=15, loc='lower right', ncol=2 , columnspacing=0.5)
# axs.legend(fontsize=15, ncol=2, loc='lower center', columnspacing=0.5) # bbox_to_anchor=(1.03, 1),
axs.legend(
    fontsize=20, 
    ncol=2, 
    # bbox_to_anchor=(1.05, 1), 
    loc='lower right', columnspacing=0.5,
    frameon=False,)


# axs.set_xscale('log')
# axs.set_yscale('log')

axs.set_xlim(2, 13.9)
axs.set_ylim(0.54,0.78)

axs.set_xlabel(r'$t$ [Gyr]')
# axs.set_xlabel(r"$\Delta \overline{T}/\overline{T}$")
axs.set_ylabel(r'$4\pi$ G $\rho_{\rm c} r_{\rm core}^2/v_{\rm c}^2$')
# axs.set_ylabel(r'$r_{\rm core}/r_0$')
axs.set_ylabel(r'$r_{\rm core}/r_{\rm 0, iso}$')
# axs.set_ylabel(r'$r_{\rm core}~\frac{\sqrt{4 \pi G \rho_{\rm c}}}{3 v_{\rm c}}$')

# Set major x-ticks to be multiples of 2
axs.yaxis.set_major_locator(MultipleLocator(0.05))

fig.savefig(my_directory + "plots/m10qdibfj_ke0005_rc_r0_vst_wbs30_ylabel.pdf", bbox_inches='tight')
# m10qbdfij_S70_rhoc_rc_vc.pdf
