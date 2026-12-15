# Figure B.2

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib import rc, rcParams
# from matplotlib.gridspec import GridSpec
from matplotlib import font_manager
import numpy as np
from astropy import units as ut
import os
# from smfp_calc import dynamical_time
# from smfp_calc import scattering_time
# from smfp_calc import ratio


my_directory = '/Users/maya/Documents/UCI/SIDMHydro/'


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


simlist = [
    # 'm10i_S70',
    'm10q_L12_S70_DMO',
    'm10q_r250_S70_DMO_k0p0005_eta0p0005',
    # 'm10i_S70_DMO_L12_k0p0005_e0p0005',
    # 'm10i_S70_DMO_L12_k0p0005_e0p0005_smallsoft',
    # 'm10q_L10_S70_DMO',
    # 'm10q_L09_S70_DMO',
    # 'm10i_S70_DMO_L11_k0p0005_e0p0005_smallsoft',
]

# simnames = [
#     # r"$\sigma/m = 0\ \mathrm{cm^2/g}$",
#     r"$\sigma/m = 30\ \mathrm{cm^2/g}$",
#     r"$\sigma/m = 70\ \mathrm{cm^2/g}$",
#     r"$\sigma_0 = 147\ \mathrm{cm^2/g}$" + "\n" + r"$w = 24\ \mathrm{km/s}$"
#     ]

simnames = [
    # 's30',
    # 's70',
    # 'vdSIDM',
    # 'm10i-s70-L13-old',
    'res2',
    'res3 (Fiducial)',
    # 'm10i-s70-L12',
    # 'm10i-s70-L12 - smallsoft',
    # 'm10q-s70-L10',
    # 'm10q-s70-L09',
    # 'm10i-s70-L11 - smallsoft',
    ]


linestyle=[
    '-','-', 
    # '--', 
    '-', '-', '-',
    ':', '-', (0, (3, 1, 1, 1, 1, 1)), '-']

linewidths = [
    2,
    4,
]

colors = [
        #   'gray', 
        #   'k',
        #   'k',
          "#fcae91",
          CB_color[7], 
          "#a50f12",
          "k",
        ]

# colors = ['k', 'k', 'k', 'k']  # For black lines
data_save = []

def plot_den(sim, simname, ind):
    if sim == 'm10q_L12_S70_DMO':
        zorder=100
    else:
        zorder = -10
    
    if sim == 'm10q_L12_S70_DMO' or sim == 'm10q_r250_S70_DMO_k0p0005_eta0p0005':
        # data_rc = np.genfromtxt(
        #     my_directory + 'data/dwarfs_paper1/' + sim + '/densityevo_rchalf.txt',
        #     names="a, tage, rhoc, vc, nptl, rc, rho_shell, n_shell, vmean", 
        # ).view(
        #     np.recarray
        # )  # created in master.py
        data_rc = np.genfromtxt(
            my_directory + 'data/dwarfs_paper1/' + sim + '/analyticdenfit.txt',
            names="a, tage, rhoc, r0, rcore, chi2, x, y, z", 
        ).view(
            np.recarray
        )  # created in master.py
    
    if sim == 'm10q_r250_S70_DMO_k0p0005_eta0p0005':
        data_rc = data_rc[(data_rc['tage'] != 1.4939563273164835)] # & (data_rc['tage'] != 1.6425672648327927)] # remove point that is miscentered

    data_save.append(data_rc.rhoc[data_rc.tage <= 4])

    window = 0.6  # Gyr

    rhoc_smoothed = []
    tage_smoothed = []

    for n in range(len(data_rc.tage)):

        # select all points within the previous 0.5 Gyr
        mask = (
            (data_rc.tage >= data_rc.tage[n] - (0.5*window)) &
            (data_rc.tage <= data_rc.tage[n] + (0.5*window))
        )

        rhoc_smoothed.append(
            np.mean(data_rc.rhoc[mask])
        )

        tage_smoothed.append(
            np.mean(data_rc.tage[mask])
        )

    rhoc_smoothed = np.array(rhoc_smoothed)
    tage_smoothed = np.array(tage_smoothed)

    rhoc0 = np.min(rhoc_smoothed)
    # print("rhoc0: ", rhoc0/1e8)
    tcore = tage_smoothed[rhoc_smoothed == rhoc0][0]
    rho_coll = rhoc0 * 10
    # print("10 rhoc0: ", rho_coll/1e8)
    # print("rhoc[-1]: ", data_rc_fit.rhoc[-1]/1e8)
    if data_rc.rhoc[-1] < rho_coll:
        rho_coll_index = -1
        # print("rhocoll less than 10 at end")
    else:
        # print(np.max(data_rc.rhoc)/1e8)
        rho_coll_index = np.where((data_rc.rhoc >= rho_coll) & (data_rc.tage > tcore))[0][0]

    # print("rho_coll_index: ", rho_coll_index)
    t_coll = data_rc.tage[rho_coll_index]
    rho_coll = data_rc.rhoc[rho_coll_index]

    print("tcore: ", tcore)
    print('rhoc0: ', rhoc0)
    # axs.scatter(tcore, rhoc0, color='k', s=70)
    # axs.text(tcore, 0.8*rhoc0,
    #     r"$(t_{\mathrm{core, sim}}, \rho_{\mathrm{c,0}})$",
    #     ha='left', va='top',
    # )
    # axs.scatter(t_coll, rho_coll, color='k', s=70)
    # axs.text(t_coll-0.2, rho_coll,
    #     r"$(t_{\mathrm{coll, sim}}, 10\rho_{\mathrm{c,0}})$",
    #     ha='right', va='bottom',
    # )

    # perc_dec = (data_rc.rhoc[:-1] - data_rc.rhoc[1:]) / data_rc.rhoc[:-1] * 100
    # print("perc_dec:", perc_dec)
    # print("tage:", data_rc.tage[1:])
    # print("nptl: ", np.min(data_rc.nptl), np.max(data_rc.nptl), data_rc.nptl[-1])

    G = 4.301e-6*ut.km**2 /ut.s**2 * ut.kpc / ut.Msun  # (km/s)^2 kpc / M_solar
    
    tdyn = ((4* np.pi * G * (data_rc.rhoc[1:]*ut.Msun / ut.kpc**3))**(-1/2)).to(ut.Gyr)
    # axs.plot(data_rc.tage[1:], tdyn, color=colors[ind], linestyle=linestyle[ind], label="{}".format(simname)) 
    axs.plot(data_rc.tage[1:], data_rc.rhoc[1:], color=colors[ind], linestyle=linestyle[ind], label="{}".format(simname), zorder = zorder)  #linewidth=linewidths[ind], 
    # print(data_rc.rhoc[1:])

  
fig, axs = plt.subplots(1, 1, figsize=(figwidth, figheight))
        

for i, sim in enumerate(simlist):
    plot_den(sim, simnames[i], i)


axs.text(0.05, 0.95, "m10q-s70", transform=axs.transAxes,
            ha='left', va='top', fontsize=20, color='k')

axs.set_xlabel(r"$t_{\rm age} ~\left[\mathrm{Gyr}\right]$")
axs.set_ylabel(r"$\rho_{\rm c} ~\left[\mathrm{M_{\odot}/kpc}^3\right]$")
# axs.set_ylabel(r"$t_{\rm dynamical}$ [Gyr]")
axs.set_yscale("log")
axs.legend(loc='best', fontsize=15)
axs.set_xlim(0, 13.9)
axs.set_ylim(2e7, 3e9)

# fig.savefig(my_directory + "plots/m10q_r250_DMO_S70_fixedvsadapt_density_evolution_rc200_nonorm.png")
# fig.savefig(my_directory + "plots/m10b_DMO_suite_centered_dynamicaltime_evolution_rchalf_color.png", bbox_inches='tight')
fig.savefig(my_directory + "plots/m10q_DMO_ke0005_resolution_density_evolution_denfit.pdf", bbox_inches='tight')

# print(data_save[0], data_save[1])

# y1 = data_save[0]
# y2 = data_save[1]

# # Calculate RMSE
# rmse = np.sqrt(np.mean((data_save[0] - data_save[1])**2))

# print(f"RMSE = {rmse:.4f}")

# nrmse_percent = rmse / np.mean(data_save[0]) * 100

# print(f"NRMSE = {nrmse_percent:.2f}%")

# # RMS fractional difference, expressed as a percentage
# rms_fractional_difference = 100 * np.sqrt(
#     np.mean(((y1 - y2) / y1)**2)
# )

# final = (y1[-1] - y2[-1]) / y1[-1] * 100
# print(final)

# print(y1[-1]/y2[-1])

# print(f"RMS fractional difference = {rms_fractional_difference:.1f}%")
