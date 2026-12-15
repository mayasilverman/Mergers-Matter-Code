# Figure C.1.a

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.cm import get_cmap
from matplotlib.colors import LogNorm
from matplotlib.colors import Normalize
from matplotlib.colorbar import ColorbarBase
import matplotlib.patches as patches
import numpy as np
import pandas as pd

my_directory = '/Users/maya/Documents/UCI/SIDMHydro/'

simlist = [
    # 'm10q_dmo_S70_rerun',
    # 'm10d_dmo_S70',
    # 'm10i_S70',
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
    'm10b-s70',
    'm10b-s30',
    # 'm10b-vdSIDM',
    'm10f-s70',
    'm10j-s70',
]

linestyles = [
    '-',
    # ':',
    # (0, (3, 1, 1, 1, 1, 1)),
    '-',
    '-',
    '-',
    ':',
    '-',
    '-',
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
          CB_color[2],
          CB_color[2],
        #   CB_color[2],
          CB_color[0],
          CB_color[5],
]

xpositionsmaj = [
    0,
    5, 
    10
]
xlabelsmaj = [
    "0",
    "5",
    "10",
]

figwidth = 5
figheight = 5

fig, axs = plt.subplots(1, 1, figsize=(figwidth, figheight)) #, sharex=True, sharey=True)
plt.subplots_adjust(wspace=0, hspace=0)

for i, sim in enumerate(simlist):

    data_rc_fit = np.genfromtxt(
        my_directory + 'data/dwarfs_paper1/' + sim + '/analyticdenfit.txt', #"plots/data/m10q_r250_DMO_S200_eta002densityevo_rc0.2.txt",
        
        names="a, tage, rhoc, r0, rcore, chi2, x, y, z", 
    ).view(
        np.recarray
    )  # created in master.py

    massive_mergers = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/massivemergers_sub_infall.csv')

    axs.plot(data_rc_fit.tage, data_rc_fit.rcore, color=colors[i], linestyle=linestyles[i], label=f"{labels[i]}") 
    

axs.set_yscale("log")
# axs.set_xscale("log")
axs.set_ylim(7e-2, 7)
axs.set_xlim(2, 13.9)
axs.xaxis.set_major_locator(ticker.FixedLocator(xpositionsmaj))
axs.xaxis.set_major_formatter(ticker.FixedFormatter(xlabelsmaj))

axs.yaxis.set_major_locator(ticker.FixedLocator([0.1, 1]))
axs.yaxis.set_major_formatter(ticker.FixedFormatter(['0.1', '1']))


axs.set_ylabel(r"$r_{\mathrm{core}}$ [kpc]")
axs.set_xlabel(r"$t$ [Gyr]")

# axs.legend()

# axs.legend(fontsize=25, ncol=2, bbox_to_anchor=(1.03, 1), loc='lower right', columnspacing=0.5)
fig.savefig(my_directory + f"plots/m10qdibfj_ke0005_coreradius.pdf", bbox_inches='tight')
