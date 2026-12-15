# Figure 1

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.cm import get_cmap
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from matplotlib.colors import Normalize
from matplotlib.colorbar import ColorbarBase
import matplotlib.patches as patches
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
# from make_tcoll_plot import tcollapse_simulation
import matplotlib.transforms as mtransforms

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
    'm10f_r250_S70_DMO_k0p0005_eta0p0005',
    'm10j_r250_S70_DMO_k0p0005_eta0p0005',
    'm10b_r250_S30_DMO_k0p0005_e0p0005',
]

labels = [
    'm10q-s70',
    'm10d-s70',
    'm10i-s70',
    'm10b-s70',
    'm10f-s70',
    'm10j-s70',
    'm10b-s30',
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

norm = LogNorm(vmin=1/100, vmax=1) # 1/10 30 np.max(massforcolor)
cmap = plt.colormaps['viridis_r'] # viridis_r magma_r cividis_r

# vmin, vcenter, vmax = 1e-2, 1e-1, 1

# # Sample only the middle/darker parts so the transition has similar darkness
# blues = plt.cm.Blues(np.linspace(0.10, 0.75, 128))
# # oranges = plt.cm.Oranges(np.linspace(0.55, 1.0, 128))
# # Oranges: quickly reach dark orange
# orange_gradient = plt.cm.Oranges(np.linspace(0.55, 1.0, 80))

# # Hold constant dark orange afterward
# dark_orange = np.tile(orange_gradient[-1], (48, 1))

# oranges = np.vstack([orange_gradient, dark_orange])


# colors = np.vstack([blues, oranges])

# cmap = LinearSegmentedColormap.from_list("blue_orange", colors)
# norm = LogNorm(vmin=vmin, vmax=vmax)

fig, axs = plt.subplots(2, 3, figsize=(17, 11)) #, sharex=True, sharey=True)
axs = axs.reshape(-1)  # Flatten to axs[0], axs[1], ..., axs[5]
plt.subplots_adjust(wspace=0, hspace=0)

for i, sim in enumerate(simlist):
    color='k'
    ls='-'
    if i == 6: # for m10b-s30, plot on same one as m10b-s70
        i = 3
        # color='gray'
        ls = ':'

    massive_mergers = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/massivemergers_sub_infall.csv')
    massive_mergers_vtan = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/massivemergers_vtanvtot_infall.csv')
    # data_rc = np.genfromtxt(
    #     my_directory + 'data/dwarfs_paper1/' + sim + '/densityevo_rchalf.txt', #"plots/data/m10q_r250_DMO_S200_eta002densityevo_rc0.2.txt",
        
    #     names="a, tage, rhoc, vc, nptl, rc, rho_shell, n_shell, vmean", 
    # ).view(
    #     np.recarray
    # )  # created in master.py
    try:
        data_rc_fit = np.genfromtxt(
            my_directory + 'data/dwarfs_paper1/' + sim + '/analyticdenfit.txt', #"plots/data/m10q_r250_DMO_S200_eta002densityevo_rc0.2.txt",
            
            names="a, tage, rhoc, r0, rcore, chi2, x, y, z", 
        ).view(
            np.recarray
        )  # created in master.py
    except:
        data_rc_fit = np.genfromtxt(
            my_directory + 'data/dwarfs_paper1/' + sim + '/analyticdenfit.txt', #"plots/data/m10q_r250_DMO_S200_eta002densityevo_rc0.2.txt",
            
            names="a, tage, rhoc, r0, rcore, chi2", 
        ).view(
            np.recarray
        )  # created in master.py

    if sim == 'm10q_r250_S70_DMO_k0p0005_eta0p0005':
        data_rc_fit = data_rc_fit[data_rc_fit['tage'] != 1.4939563273164835] # remove point that is miscentered

    # smooth core density data
    # n=6
    # rhoc_smoothed = np.array([data_rc_fit.rhoc[i-n : i+1] for i in range(n, len(data_rc_fit.rhoc))]).mean(1)
    # tage_smoothed = np.array([data_rc_fit.tage[i-n : i+1] for i in range(n, len(data_rc_fit.tage))]).mean(1)
    
    # smooth core density data using a 0.6 Gyr moving window

    window = 0.6  # Gyr

    rhoc_smoothed = []
    tage_smoothed = []

    for n in range(len(data_rc_fit.tage)):

        # select all points within the previous 0.5 Gyr
        mask = (
            (data_rc_fit.tage >= data_rc_fit.tage[n] - (0.5*window)) &
            (data_rc_fit.tage <= data_rc_fit.tage[n] + (0.5*window))
        )

        rhoc_smoothed.append(
            np.mean(data_rc_fit.rhoc[mask])
        )

        tage_smoothed.append(
            np.mean(data_rc_fit.tage[mask])
        )

    rhoc_smoothed = np.array(rhoc_smoothed)
    tage_smoothed = np.array(tage_smoothed)
    
    # print('rhoc:', data_rc_fit.rhoc)
    # print([data_rc_fit.rhoc[i+n : i+1] for i in range(4, len(data_rc_fit.rhoc))])
    # print('rhoc_smoothed:', rhoc_smoothed)


    # axs[i].plot(data_rc.tage, data_rc.rhoc, color='k')
    axs[i].plot(data_rc_fit.tage, data_rc_fit.rhoc, color=color, ls=ls)
    # axs[i].plot(tage_smoothed, rhoc_smoothed, '--', color='r')

    # axs2 = axs[i].twinx()  # Create a new axes that shares the same x-axis
    # axs2.plot(data_rc_fit.tage, data_rc_fit.rcore, color='blue', label=r"$r_{\mathrm{core}}$")
    
    if i != 3:
        axs[i].text(0.95, 0.95, labels[i],
                transform=axs[i].transAxes,  # Use axes-relative coordinates
                ha='right', va='top') # Align text to the top-right
    
    # axs[i].text(0.05,0.95, f"rhoc0 = {np.min(data_rc_fit.rhoc):.2e} M$_\odot$/kpc$^3$ \nrhoc0 fit = {np.min(rhoc_smoothed):.2e} M$_\odot$/kpc$^3$",
    #         transform=axs[i].transAxes,  # Use axes-relative coordinates
    #         ha='left', va='top',        # Align text to the top-right
    #         fontsize=15)
    # tcore = data_rc_fit.tage[data_rc_fit.rhoc==np.min(data_rc_fit.rhoc)][0]
    tcorefit = tage_smoothed[rhoc_smoothed == np.min(rhoc_smoothed)][0]
    # axs[i].text(0.05,0.8, f"tcore = {tcore:.2f} Gyr \ntage fit = {tcorefit:.2f} Gyr",
    #         transform=axs[i].transAxes,  # Use axes-relative coordinates
    #         ha='left', va='top',        # Align text to the top-right
    #         fontsize=15)

    if i == 0 or i == 1:
        # plot point at min density
        rhoc0 = np.min(rhoc_smoothed)
        # print("rhoc0: ", rhoc0/1e8)
        tcore = tage_smoothed[rhoc_smoothed == rhoc0][0]
        rho_coll = rhoc0 * 10
        print("10 rhoc0: ", rho_coll/1e8)
        # print("rhoc[-1]: ", data_rc_fit.rhoc[-1]/1e8)
        if data_rc_fit.rhoc[-1] < rho_coll:
            rho_coll_index = -1
            # print("rhocoll less than 10 at end")
        else:
            print(np.max(data_rc_fit.rhoc)/1e8)
            rho_coll_index = np.where((data_rc_fit.rhoc >= rho_coll) & (data_rc_fit.tage > tcore))[0][0]

        print("rho_coll_index: ", rho_coll_index)
        t_coll = data_rc_fit.tage[rho_coll_index]
        rho_coll = data_rc_fit.rhoc[rho_coll_index]
        # t_coll, rhoc0, vdisp0 = tcollapse_simulation(data_rc_fit.rhoc, data_rc_fit.r0, data_rc_fit.tage, smooth=True)
        # assert rhoc0 == np.min(rhoc_smoothed) # check that both ways get the same
        axs[i].scatter(tcore, rhoc0, color='k', s=70)
        axs[i].text(tcore, 0.8*rhoc0,
            r"$(t_{\mathrm{core, sim}}, \rho_{\mathrm{c,0}})$",
            ha='left', va='top',
        )
        axs[i].scatter(t_coll, rho_coll, color='k', s=70)
        axs[i].text(t_coll-0.2, rho_coll,
            r"$(t_{\mathrm{coll, sim}}, 10\rho_{\mathrm{c,0}})$",
            ha='right', va='bottom',
        )
    elif i == 2:
        # plot point at min density
        rhoc0 = np.min(rhoc_smoothed)
        tcore = tage_smoothed[rhoc_smoothed == rhoc0][0]
        rho_coll = rhoc0 * 10
        if data_rc_fit.rhoc[-1] < rho_coll:
            rho_coll_index = -1
        else:
            rho_coll_index = np.where((data_rc_fit.rhoc >= rho_coll) & (data_rc_fit.tage > tcore))[0][0]

        t_coll = data_rc_fit.tage[rho_coll_index]
        rho_coll = data_rc_fit.rhoc[rho_coll_index]
        # t_coll, rhoc0, vdisp0 = tcollapse_simulation(data_rc_fit.rhoc, data_rc_fit.r0, data_rc_fit.tage, smooth=True)
        # assert rhoc0 == np.min(rhoc_smoothed) # check that both ways get the same
        axs[i].scatter(tcore, rhoc0, color='k', s=70)
        axs[i].text(tcore, 0.8*rhoc0,
            r"$(t_{\mathrm{core, sim}}, \rho_{\mathrm{c,0}})$",
            ha='left', va='top',
        )
        axs[i].scatter(t_coll, rho_coll, color='k', s=70)
        axs[i].text(t_coll+0.2, rho_coll,
            r"$(t_{\mathrm{coll, sim}}, 10\rho_{\mathrm{c,0}})$",
            ha='left', va='top',
        )
    
    # read csv file with core mass information
    host_data = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/host_mass_evolution.csv')
    # Get the final bound mass
    final_mass = host_data['mass.bound'].iloc[0]
    # Define the 60% threshold
    threshold_mass = 0.6 * final_mass
    # Find the first age where bound mass is <= 60% of the final mass
    mask = host_data['mass.bound'] >= threshold_mass
    if mask.any():
        tage_at_60 = host_data.loc[mask, 'tage'].iloc[-1]

    # axs[i].axvline(tage_at_60, color='grey', linestyle='--', zorder=0, label=r"$t_{60}$") #, alpha=0.5) "$t(M=60\%M_{\rm final})$"
    
    # Create a solid triangle arrow pointing down
    if sim != 'm10b_r250_S30_DMO_k0p0005_e0p0005': # for m10b-s30, plot on same one as m10b-s70
        for t_infall, mass_ratio, vtan in zip(massive_mergers['sub_infall_first_time'], 
                                    massive_mergers['host_infall_first_mass_ratio'],
                                    massive_mergers_vtan["vtan.vtot.infall.first"]):
            color = cmap(norm(mass_ratio))
            transf = mtransforms.blended_transform_factory(axs[i].transData, axs[i].transAxes)

            if vtan <= 0.2: # on radial orbit
                arrow = patches.FancyArrowPatch(
                    posA=(t_infall, 0.15),  # y=0.8 in normalized [0,1] coords
                    posB=(t_infall, 0.01),  # y=0.4 in normalized [0,1] coords
                    arrowstyle='-|>',
                    mutation_scale=20,
                    color=color,
                    linewidth=2,  # Thicker line
                    transform=transf
                )
                axs[i].add_patch(arrow)
            else:
                arrow = patches.FancyArrowPatch(
                    posA=(t_infall, 0.08), # 0.1),
                    posB=(t_infall, 0.01), #0.01),
                    arrowstyle='-|>',
                    mutation_scale=20,
                    color=color,
                    linewidth=2,  # Thicker line
                    transform=transf
                )
                axs[i].add_patch(arrow)
    
    axs[i].set_yscale("log")
    # axs[i].set_xscale("log")
    # axs[i].set_ylim(0, 1.1)
    axs[i].set_ylim(3e6, 1e10)
    axs[i].set_xlim(0, 13.9)
    axs[i].xaxis.set_major_locator(ticker.FixedLocator(xpositionsmaj))
    axs[i].xaxis.set_major_formatter(ticker.FixedFormatter(xlabelsmaj))

    # axs2.set_yscale("log")
    # axs2.set_ylim(7e-2, 7)
    # axs2.set_xlim(0, 13.9)
    # axs2.set_ylim(7e-2, 7)

    if i==0 or i==3:
        # axs[i].set_ylabel(r"$\rho_{\rm c} ~\left[\mathrm{M_{\odot}~kpc}^{-3}\right]$")
        axs[i].set_ylabel(r"$\rho_{\rm c} ~\left[\mathrm{M_{\odot}~kpc^{-3}}\right]$")
    else:
        axs[i].yaxis.set_major_locator(ticker.FixedLocator([1e7, 1e8, 1e9,]))
        axs[i].yaxis.set_major_formatter(ticker.FixedFormatter(['', '', '']))

    
    if i <3:
        axs[i].xaxis.set_major_locator(ticker.FixedLocator([0, 5, 10]))
        axs[i].xaxis.set_major_formatter(ticker.FixedFormatter(['', '', '']))

    # if i==2 or i==5:
    #      axs2.set_ylabel(r"$r_{\mathrm{core}}$ [kpc]")
    # else:
    #     axs2.yaxis.set_major_locator(ticker.FixedLocator([0.1, 1]))
    #     axs2.yaxis.set_major_formatter(ticker.FixedFormatter(['', '']))

# axs[0].set_ylabel(r"Mass $ (< r)\mathrm{[M_{\odot}]}$")
# axs[3].set_ylabel(r"Mass $ (< r)\mathrm{[M_{\odot}]}$")

# Add a colorbar on the right
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])  # Only needed for the colorbar
# cbar = plt.colorbar(sm, ax=[axs[2], axs[5]]) #, pad=0.2)
cbar_ax = fig.add_axes([0.90, 0.15, 0.02, 0.7])  # [left, bottom, width, height]
cbar = fig.colorbar(sm, cax=cbar_ax)

# Set ticks explicitly
cbar.set_ticks([1e-2, 1e-1, 1])

# Custom labels
cbar.set_ticklabels([r'$10^{-2}$', r'$10^{-1}$', r'$1$'])

# cbar.set_label(r"$\mathrm{M_{peak} [M_{\odot}]}$")
cbar.set_label(r"$(M_{\rm sub} / M_{\rm host})_{\rm infall}$", rotation=270, labelpad=30)

axs[3].set_xlabel(r"$t~ [\mathrm{Gyr}]$")
axs[4].set_xlabel(r"$t~ [\mathrm{Gyr}]$")
axs[5].set_xlabel(r"$t~ [\mathrm{Gyr}]$")

# make legend for m10b-s30 vs m10b-s70
legend_elements = [
    Line2D([0], [0], color='black', lw=2,
        #    linestyle='-', label=r'$\sigma/m = 70~\mathrm{cm^2\,g^{-1}}$'),
           linestyle='-', label='m10b-s70'),

    Line2D([0], [0], color='black', lw=2,
           linestyle=':', label='m10b-s30')
]

axs[3].legend(handles=legend_elements, frameon=False,
                loc='upper right',
                # bbox_to_anchor=(0.02, 0.92)
            )

# axs[2].legend(loc='lower right')
fig.savefig(my_directory + f"plots/m10qbdfij_ke0005_coredensevo_nonorm_annotated_radialarrows_firstinf_smoothed{window}Gyrnotshown_wbs30.pdf", bbox_inches='tight')
