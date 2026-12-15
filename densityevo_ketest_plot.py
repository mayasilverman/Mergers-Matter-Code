# Figure A.1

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
figwidth = 8.0
figheight = 8.0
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

a = 4./np.sqrt(np.pi)
C = 0.71

# simlist = [
#     # 'm10q_dmo_S70_kappa0p1_eta0p02',
#     # 'm10q_dmo_S70_kappa0p1_eta0p002',
#     # 'm10q_dmo_S70_kappa0p01_eta0p02',
#     # 'm10q_dmo_S70_kappa0p01_eta0p002',
#     # 'm10q_k008e02',
#     'm10q_dmo_S70_rerun',
#     'm10q_dmo_S70_kappa0p002_eta0p002',
#     # 'm10q_k0005e02',
#     # 'm10q_s70_k0p002_e0p002_dev',
#     'm10q_s70_k0p002_p0p002',
#     # 'm10q_k002e08',
# ]

# simnames = [
#     # r"$\kappa = 0.1$", # , \eta = 0.05$",
#     # r"$\kappa = 0.1, \eta = 0.002$",
#     # r"$\kappa = 0.01$", #, \eta = 0.05$",
#     # r"$\kappa = 0.01, \eta = 0.002$",
#     # r"$\kappa = 0.008, \eta = 0.02$",
#     # r"$\kappa = 0.002$ (Fiducial)", #, \eta = 0.05 ~\mathrm{(Fid)}$",
#     # r"$\kappa = 0.002, \eta = 0.002$",
#     # r"$\kappa = 0.0005$", #, \eta = 0.05$",
#     # r"$\kappa = 0.002, \eta = 0.002 dev$",
#     # r"$\kappa = 0.002, \eta = 0.02, \rm prob = 0.002$",
#     r"timestep.c = 0.002, sidm_core_flux_computation.h = 0.02",
#     r"timestep.c = 0.002, sidm_core_flux_computation.h = 0.02",
#     r"timestep.c = 0.002, sidm_core_flux_computation.h = 0.002",
    # ]

simnames = [
    # 'CDM ',
    # 's30',
    # 's70-old',
    # 's70-ke0005',
    # 's30-old',
    # 's30-ke0005',
    # 's140-old',
    # 's140-ke0005',
    # r'$\kappa = (0.002, 0.02); \eta=0.05$',
    r'$\kappa = 0.01;\ \eta=0.01$',
    r'$\kappa = 0.01;\ \eta=0.002$',
    r'$\kappa = 0.002;\ \eta=0.01$',
    r'$\kappa = 0.002;\ \eta=0.002$',
    r'$\kappa = 0.002;\ \eta=0.0005$',
    r'$\kappa = 0.0005;\ \eta=0.002$',
    r'$\kappa = 0.0005;\ \eta=0.0005$'+'\n(Fiducial)',
    # r's30 $\kappa = (0.002, 0.02); \eta=0.05$',
    # r's30 $\kappa = 0.0005; \eta=0.0005$',
    # 's140',
    # 's70 kappa 0.002 e 0.002 dev',
    # 's70 kappa 0.002 e 0.02 prob 0.002',
    # 's140',
    ]

simlist = [
    # 'm10q_dmo_S70_rerun',
    'm10q_r250_S70_DMO_k0p01_eta0p01',
    'm10q_r250_S70_DMO_k0p01_eta0p002',
    'm10q_r250_S70_DMO_k0p002_eta0p01',
    'm10q_r250_S70_DMO_k0p002_eta0p002',
    'm10q_r250_S70_DMO_k0p002_eta0p0005',
    'm10q_r250_S70_DMO_k0p0005_eta0p002',
    'm10q_r250_S70_DMO_k0p0005_eta0p0005',
    # 'm10q_dmo_S140_rerun',
    # 'm10q_r250_S140_DMO_k0p002_eta0p002',
    # 'm10q_r250_S140_DMO_k0p002_e0p0005',
    # 'm10q_r250_S140_DMO_k0p0005_eta0p002',
    # 'm10q_r250_S140_DMO_k0p0005_e0p0005',
    # 'm10q_s70_k0p002_e0p002_dev',
    # 'm10q_s70_k0p002_p0p002',
    # 'm10q_dmo_S140_rerun',
    # 'm10q_dmo_S140_rerun',
]

linestyles = [
    # ':',
    ':',
    ':',
    '--',
    '--',
    '--',
    '-',
    '-',
]

linewidths = [
    # 2,
    2,
    2,
    2,
    2,
    2,
    2,
    4,
]

sigmamlist = [70, 70, 70, 70, 70, 70, 70, 70, 70, 70, 70] 


colors = [
        #   'k',
          CB_color[0], 
          CB_color[1], 
          CB_color[0], 
          CB_color[1],
          'k',
        #   CB_color[2], 
          CB_color[1],
        #   CB_color[2],
          'k',
        ]


def plot_den(sim, simname, sigmam, ind, t_half_mass_acc, normalized=True):
    
    datadir = 'data/dwarfs_paper1/'
    dir = os.path.join(my_directory, datadir, sim)
    print('dir:', dir)
    file = 'densityevo_rchalf.txt'
    dir_to_use = os.path.join(dir, file)
    
    # data_rc = np.genfromtxt(
    #     dir_to_use,
    #     names="a, tage, rhoc, vc, nptl, rc, rho_shell, n_shell, vmean",
    # ).view(
    #     np.recarray
    # )  # created in master_speedy.py

    data_rc = np.genfromtxt(
        my_directory + 'data/dwarfs_paper1/' + sim + '/analyticdenfit.txt',
        names="a, tage, rhoc, r0, rcore, chi2, x, y, z", 
    ).view(
        np.recarray
    )  # created in master.py

    data_rc = data_rc[data_rc['tage'] != 1.4939563273164835] # remove point that is miscentered
    

    axs.plot(data_rc.tage[1:], data_rc.rhoc[1:], linestyle=linestyles[ind], linewidth=linewidths[ind], color=colors[ind], label="{}".format(simname)) # linestyle=linestyle[ind], lw=lws[ind], 
    # axs.plot(SIDM1.tage, SIDM1.rho_shell, 'k--', label="Ave density in 20 pc shell around rc")
    # plot the time of half mass
    # if ind == 0:
        #     axs.axvline(x=t_half_mass_acc, color=CB_color[ind], linestyle='--', label='t_half = {:.2f} Gyr'.format(t_half_mass_acc))

    _, _, _, _ = make_plot(data_rc, sigmam, 5, t_half_mass_acc=t_half_mass_acc)




# analytic = np.genfromtxt(
#     my_directory + "plots/data/analytic_collapse_timescale.csv", # "plots/data/m10v_r250/m10v_r250_DMO_S200densityevo_r500.txt",
#     delimiter=',',
#     names="time, density",
# ).view(
#     np.recarray
# ) 

def moving_average(data, window_size):
    weights = np.repeat(1.0, window_size) / window_size
    smoothed = np.convolve(data, weights, 'valid')
    return smoothed


def make_plot(data, sigmam, window_size, t_half_mass_acc=None):
    
    # calculate the smoothed core density
    rhoc_smoothed = moving_average(data.rhoc, window_size)

    if t_half_mass_acc:
        rho_0 = data.rhoc[np.where((data.tage<t_half_mass_acc))][-1]
        rho_0_smoothed = rhoc_smoothed[np.where((data.tage<t_half_mass_acc))][-1]
        t_core = t_half_mass_acc

    else:
        # pick min density of noisy data and smoothed data
        rho_0 = min(data.rhoc[np.where((data.tage>1))]) # use 3 Gyr as approximate limit to ignore any noise at very early times
        rho_0_smoothed = min(rhoc_smoothed)
        print(f'min den = {rho_0/1e7:.4f}, {rho_0_smoothed/1e7:.4f}')
        if abs(rho_0_smoothed - rho_0)/ rho_0 > 0.3:
            raise ValueError('Smoothed min density is more than 30\% different than not smoothed min density.')
        # find time at min density
        t_core = data.tage[data.rhoc == rho_0][-1]
    edge = int((window_size - 1) / 2)
    t_core_smoothed = data.tage[edge:-edge][rhoc_smoothed == rho_0_smoothed][-1]
    print(f'time at min den = {t_core:.4f}, {t_core_smoothed:.4f}')
    # v_0 = data.vc[data.rhoc == rho_0][-1]
    # v_0_smoothed = data.vc[edge:-edge][rhoc_smoothed == rho_0_smoothed][-1]
    # # t_c01 = 2/(3*a * C * (sigmam_0)*(rho_01)*(v_01))
    # t_c0 = (2/(3*a * C * (sigmam*ut.cm**2/ut.g)*(rho_0*ut.Msun/ut.kpc**3)*(v_0*ut.km/ut.s))).to_value('Gyr')
    # t_c0_smoothed = (2/(3*a * C * (sigmam*ut.cm**2/ut.g)*(rho_0_smoothed*ut.Msun/ut.kpc**3)*(v_0_smoothed*ut.km/ut.s))).to_value('Gyr')
    # print('tc0_smoothed = ', t_c0_smoothed)
    # tplot = (data.tage - t_core) / t_c0
    # tplot_smoothed = (data.tage[edge:-edge] - t_core_smoothed) / t_c0_smoothed

    return(rhoc_smoothed, rho_0, rho_0_smoothed, t_core)



# data_rc = np.genfromtxt(
#         my_directory + 'plots/data/' + simlist[0] + '/densityevo_rc0.2.txt', #"plots/data/m10q_r250_DMO_S200_eta002densityevo_rc0.2.txt",
#         names="a, tage, rhoc, vc, nptl, rc, rho_shell, n_shell, vmean",
#     ).view(
#         np.recarray
#     )
# tplot, tplot_smoothed, rhoc_smoothed, rho_0, rho_0_smoothed, t_c0, t_core = make_plot(data_rc, 70, 5, t_half_mass_acc=None)
# analytic_t_toplot = analytic.time*0.64*t_c0 + t_core
# analytic_den_toplot = analytic.density/2.4 * rho_0
# axs.plot(analytic_t_toplot, analytic_den_toplot, 'k--', label='analytic model')
  
fig, axs = plt.subplots(1, 1, figsize=(figwidth, figheight))
# axs2 = axs.twinx()
# calculte smfp lmfp ratio
# r1 = ratio(SIDM1.rhoc, SIDM1.vc, 200)
# r2 = ratio(SIDM2.rhoc, SIDM2.vc, 200)
# axs2.plot(SIDM1.tage, r1, color='k', linestyle='dashed', label="rate")
# # axs2.plot(SIDM2.tage, r2, color='r', linestyle='dashed')
# axs2.axhline(y=1, color='grey')
        

for i, sim in enumerate(simlist):
    plot_den(sim, simnames[i], sigmamlist[i], i, None, normalized=False) # sigmamlist[i]

# axs.set_xlabel(r"$\mathrm{(t_{age} - t_{core})/t_{c, 0}}$")
# axs.set_ylabel(r"$\rho_{\mathrm{c}}/\rho_{\mathrm{c, 0}}$")
axs.set_xlabel(r"$t$ [Gyr]")
axs.set_ylabel(r"$\rho_{\rm c} ~\left[\mathrm{M_{\odot}~kpc^{-3}}\right]$")
axs.set_yscale("log")
axs.set_xlim(0, 13.9)
axs.set_ylim(1.6e7, 4e10)

axs.xaxis.set_major_locator(ticker.FixedLocator([0, 5, 10]))
axs.xaxis.set_major_formatter(ticker.FixedFormatter(['0', '5', '10']))

# axs.legend(fontsize=20, ncol=1, bbox_to_anchor=(0, 1), loc='lower left')
axs.legend(fontsize=22, loc='upper left', ncol=1, columnspacing=0.5)
# axs.set_title(r"$\sigma$/m=70 cm$\mathit{^2}$ g$^{-1}$")
axs.text(0.95, 0.95, "m10q-s70",
    transform=axs.transAxes,  # Use axes-relative coordinates
    ha='right', va='top')        # Align text to the top-right
# axs.set_title("m10q")

# axs2.set_ylabel(r"(dynamical time/scattering time)$^2$")
# axs2.set_yscale('log')
# axs.set_ylim(3e7,1e9)

# axs.tick_params(
#     which="major",
#     top=True,
#     # right=True,
#     direction="in",
#     labelsize=16,
#     length=ticklenmaj,
#     width=tickwidth,
# )
# axs.tick_params(
#     which="minor",
#     top=True,
#     # right=True,
#     direction="in",
#     labelsize=16,
#     length=ticklenmin,
#     width=tickwidth,
# )

# axs2.tick_params(
#     which="major",
#     top=True,
#     right=True,
#     left=False,
#     direction="in",
#     labelsize=16,
#     length=ticklenmaj,
#     width=tickwidth,
# )

# axs2.tick_params(
#     which="minor",
#     top=True,
#     # right=True,
#     left=False,
#     direction="in",
#     labelsize=16,
#     length=ticklenmin,
#     width=tickwidth,
# )
# axs.yaxis.set_major_locator(ticker.FixedLocator(ypositionsmaj))
# axs.yaxis.set_major_formatter(ticker.FixedFormatter(ylabelsmaj))
# axs.xaxis.set_minor_locator(ticker.FixedLocator(xpositionsmin))
# axs.xaxis.set_minor_formatter(ticker.FixedFormatter(xlabelsmin))
# axs.set_ylim(ylimmin, ylimmax)
# fig.savefig(my_directory + "plots/m10q_r250_DMO_S70_fixedvsadapt_density_evolution_rc200_nonorm.png")
fig.savefig(my_directory + "plots/m10q_DMO_S70_kpscan_new_centered_density_evolution_rchalf.pdf", bbox_inches='tight')

