# Figure 2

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
import matplotlib.transforms as mtransforms

my_directory = '/Users/maya/Documents/UCI/SIDMHydro/'
# simlist = [
#     'm10q_dmo_S70_rerun',
#     'm10d_dmo_S70',
#     'm10i_S70',
#     'm10b_dmo_S70_fixed20_G2024_highres',
#     'm10f_dmo_S70_rerun',
#     'm10j_S70',
#     # 'm10b_dmo_S30',
#     # 'm10b_dmo_s147v24_gizmo',
#     # 'm10d_cdm',
#     # 'm10f_cdm',
#     # 'm10i_cdm',
#     # 'm10j_cdm',
# ]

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
]

labels = [
    'm10q-s70',
    'm10d-s70',
    'm10i-s70',
    'm10b-s70',
    'm10f-s70',
    'm10j-s70',
    # 'm10b-s30',
    # 'm10b-s147v24',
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

fig, axs = plt.subplots(2, 3, figsize=(17, 11)) #, sharex=True, sharey=True)
axs = axs.reshape(-1)  # Flatten to axs[0], axs[1], ..., axs[5]
plt.subplots_adjust(wspace=0, hspace=0)

for i, sim in enumerate(simlist):
    print(sim)

    # read csv file with core mass information
    # core_data = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/mass_core_MFP.csv')

    data_ke = np.genfromtxt(
        my_directory + 'data/dwarfs_paper1/' + sim + '/kinetic_energy.txt',
        names="a, tage, ke1, nke1, ke2, nke2, ke5, nke5, ke10, nke10, ke0.2, nke0.2, kercore, nkercore, ke2rcore, nke2rcore, ke4rcore, nke4rcore, mdm", 
        # scale factor, tage, , ke2, nplt2, ke5, nptl5, ke10, nptl10, ke0.2, nptl0.2, kercore, nptl rcore, ke2rcore, nptl 2rcore, ke4rcore, nptl 4rcore, dark matter particle mass [Msolar]
    ).view(
        np.recarray
    )  # created in master_speedy.py

    massive_mergers = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/massivemergers_sub_infall.csv')
    massive_mergers_vtan = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/massivemergers_vtanvtot_infall.csv')

    #  (M(1kpc)*KE(2 kpc) - M(2kpc)*KE(1 kpc)) / (dM*M(1kpc)) were dM=M(2kpc)-M(1kpc)
    # gradient2 = (( (data_ke.nke1 * data_ke.ke2) - (data_ke.nke2 * data_ke.ke1) ) / ((data_ke.nke2 - data_ke.nke1) * data_ke.nke1) ) / (data_ke.ke1 / data_ke.nke1)  # normalize by the energy at 1 kpc
    # gradient3 = (( (data_ke.nke1 * data_ke.ke3) - (data_ke.nke3 * data_ke.ke1) ) / ((data_ke.nke3 - data_ke.nke1) * data_ke.nke1) ) / (data_ke.ke1 / data_ke.nke1)
    # gradient4 = (( (data_ke.nke1 * data_ke.ke4) - (data_ke.nke4 * data_ke.ke1) ) / ((data_ke.nke4 - data_ke.nke1) * data_ke.nke1) ) / (data_ke.ke1 / data_ke.nke1)
    # gradient25 = (( (data_ke.nke2 * data_ke.ke5) - (data_ke.nke5 * data_ke.ke2) ) / ((data_ke.nke5 - data_ke.nke2) * data_ke.nke2) ) / (data_ke.ke2 / data_ke.nke2)
    gradient5 = (( (data_ke.nke1 * data_ke.ke5) - (data_ke.nke5 * data_ke.ke1) ) / ((data_ke.nke5 - data_ke.nke1) * data_ke.nke1) ) / (data_ke.ke1 / data_ke.nke1)
    # grad_new = data_ke.ke5/data_ke.ke1 - 2
    # gradient10 = (( (data_ke.nke1 * data_ke.ke10) - (data_ke.nke10 * data_ke.ke1) ) / ((data_ke.nke10 - data_ke.nke1) * data_ke.nke1) ) / (data_ke.ke1 / data_ke.nke1)
    # gradientrcore = (( (data_ke.nkercore * data_ke.ke2rcore) - (data_ke.nke2rcore * data_ke.kercore) ) / ((data_ke.nke2rcore - data_ke.nkercore) * data_ke.nkercore) ) / (data_ke.kercore / data_ke.nkercore)
    # gradient4rcore = (( (data_ke.nkercore * data_ke.ke4rcore) - (data_ke.nke4rcore * data_ke.kercore) ) / ((data_ke.nke4rcore - data_ke.nkercore) * data_ke.nkercore) ) / (data_ke.kercore / data_ke.nkercore)

    # print('gradientrcore:', gradientrcore)

    core_data = np.genfromtxt(
        my_directory + 'data/dwarfs_paper1/' + sim + '/analyticdenfit.txt',
        names="a, tage, rhoc, r0, rcore, vdispc, chi2, x, y, z"
    ).view(np.recarray)
    # gradientrcore /= core_data.rcore
    # gradient4rcore /= core_data.rcore

    # print('gradientrcore:', gradientrcore)

    # axs[i].plot(core_data['tage'], gradient25, '--', color='k', label=r"$r=2$ kpc")
    # axs[i].plot(core_data['tage'], gradient3, '--', color='k', label=r"$r=3$ kpc")
    # axs[i].plot(core_data['tage'], gradient10, '-.', color='k', label=r"$r=10$ kpc")
    axs[i].plot(data_ke['tage'], gradient5, '-', color='k', label=r"$r=5$ kpc")
    # axs[i].plot(data_ke['tage'], grad_new, '-', color='r', label=r"new")
    # axs[i].plot(data_ke['tage'], gradientrcore, '-', color='blue', label=r"$r=2r_{\rm core}$")
    # axs[i].plot(data_ke['tage'], gradient4rcore, '--', color='blue', label=r"$r=4r_{\rm core}$")

    axs[i].axhline(0, color='gray', linestyle='--', zorder=0, label=r"$y=0$")  # Add a horizontal line at y=0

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

    axs[i].text(0.95, 0.95, labels[i],
            transform=axs[i].transAxes,  # Use axes-relative coordinates
            ha='right', va='top')        # Align text to the top-right
    
    # Create a solid triangle arrow pointing down
    
    norm = LogNorm(vmin=1/100, vmax=1) # 1/10 30 np.max(massforcolor)
    cmap = plt.colormaps['viridis_r'] # viridis_r magma_r

    # massive_mergers_vtan = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/massivemergers_vtanvtot_infall.csv')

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
    # Create a solid triangle arrow pointing down
    # for t_infall, mass_ratio in zip(massive_mergers['sub_infall_time'], 
    #                                 massive_mergers['host_infall_mass_ratio']):
    #     color = cmap(norm(mass_ratio))
    #     transf = mtransforms.blended_transform_factory(axs[i].transData, axs[i].transAxes)
    #     arrow = patches.FancyArrowPatch(
    #         posA=(t_infall, 0.1),  # y=0.8 in normalized [0,1] coords
    #         posB=(t_infall, 0.01),  # y=0.4 in normalized [0,1] coords
    #         arrowstyle='-|>',
    #         mutation_scale=20,
    #         color=color,
    #         linewidth=2,  # Thicker line
    #         transform=transf
    #     )
    #     axs[i].add_patch(arrow)


    # axs[i].set_yscale("log")
    # axs[i].set_xscale("log")

    axs[i].set_ylim(-0.25, 0.25)
    axs[i].set_xlim(0, 13.9)
    axs[i].xaxis.set_major_locator(ticker.FixedLocator(xpositionsmaj))
    axs[i].xaxis.set_major_formatter(ticker.FixedFormatter(xlabelsmaj))
    if i==0 or i==3:
        # axs[i].set_ylabel(r"$\Delta \left( \frac{K}{M}\right)_{r=1~\mathrm{kpc}}/\left( \frac{K}{M}\right)_{r<1~\mathrm{kpc}}$")
        # axs[i].set_ylabel(r"$\Delta \overline{T}/\overline{T}$")
        # axs[i].set_ylabel(r"$\left(\frac{\overline{T}_{\rm outer}}{M_{\rm outer}} - \frac{\overline{T}_{\rm inner}}{M_{\rm inner}}\right)/\frac{\overline{T}_{\rm inner}}{M_{\rm inner}}$")
        axs[i].set_ylabel(r"$\left(\widetilde{T}_{\rm outer} - \widetilde{T}_{\rm inner}\right)/\widetilde{T}_{\rm inner}$")
        
    else:
        axs[i].yaxis.set_major_locator(ticker.FixedLocator([-0.6,-0.400,-0.200,0,0.200,0.400,0.600]))
        axs[i].yaxis.set_major_formatter(ticker.FixedFormatter(['', '', '', '', '', '', '']))
        axs[i].yaxis.set_major_locator(ticker.FixedLocator([-0.2,-0.1,0,0.1,0.2]))
        axs[i].yaxis.set_major_formatter(ticker.FixedFormatter(['', '', '', '', '']))

    # if i==2 or i==5:
    #     axs2.set_ylabel(r"$\mathrm{E_{kin}/N_{ptl} (< 1 kpc)}$ [$\mathrm{(km/s)^2}$]", color='blue')
    # else:
    #     axs2.yaxis.set_major_locator(ticker.FixedLocator([1e3]))
    #     axs2.yaxis.set_major_formatter(ticker.FixedFormatter(['']))

    if i < 3:
        data_rc_fit = np.genfromtxt(
            my_directory + 'data/dwarfs_paper1/' + sim + '/analyticdenfit.txt', #"plots/data/m10q_r250_DMO_S200_eta002densityevo_rc0.2.txt",
            
            names="a, tage, rhoc, r0, rcore, chi2, x, y, z", 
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
        # plot point at min density
        rhoc0 = np.min(rhoc_smoothed)
        # print("rhoc0: ", rhoc0/1e8)
        tcore = tage_smoothed[rhoc_smoothed == rhoc0][0]
        rho_coll = rhoc0 * 10
       
        rho_coll_index = np.where((data_rc_fit.rhoc >= rho_coll) & (data_rc_fit.tage > tcore))[0][0]

        t_coll = data_rc_fit.tage[rho_coll_index]
        rho_coll = data_rc_fit.rhoc[rho_coll_index]
        # t_coll, rhoc0, vdisp0 = tcollapse_simulation(data_rc_fit.rhoc, data_rc_fit.r0, data_rc_fit.tage, smooth=True)
        # assert rhoc0 == np.min(rhoc_smoothed) # check that both ways get the same
        idx_core = np.argmin(np.abs(data_ke['tage'] - tcore))
        ycore = gradient5[idx_core]
        idx_coll = np.argmin(np.abs(data_ke['tage'] - t_coll))
        ycoll = gradient5[idx_coll]
        axs[i].scatter(tcore, ycore, color='k', s=70)
        axs[i].text(tcore, 0.02,
            r"$t_{\mathrm{core, sim}}$",
            ha='left', va='bottom',
        )
        axs[i].scatter(t_coll, ycoll, color='k', s=70)
        axs[i].text(t_coll-0.4, ycoll,
            r"$t_{\mathrm{coll, sim}}$",
            ha='right', va='bottom',
        )
        axs[i].xaxis.set_major_locator(ticker.FixedLocator(xpositionsmaj))
        axs[i].xaxis.set_major_formatter(ticker.FixedFormatter(['', '', '']))

# axs[0].set_ylabel(r"Mass $ (< r)\mathrm{[M_{\odot}]}$")
# axs[3].set_ylabel(r"Mass $ (< r)\mathrm{[M_{\odot}]}$")
# axs[0].yaxis.set_major_locator(ticker.FixedLocator([-0.6,-0.400,-0.200,0,0.200,0.400,0.600]))
# axs[0].yaxis.set_major_formatter(ticker.FixedFormatter(['', '-0.4', '-0.2', '0.0', '0.2', '0.4', '0.6']))
# axs[3].yaxis.set_major_locator(ticker.FixedLocator([-0.6,-0.400,-0.200,0,0.200,0.400,0.600]))
# axs[3].yaxis.set_major_formatter(ticker.FixedFormatter(['-0.6', '-0.4', '-0.2', '0.0', '0.2', '0.4', '0.6']))
axs[0].yaxis.set_major_locator(ticker.FixedLocator([-0.2,-0.1,0,0.1,0.2]))
axs[0].yaxis.set_major_formatter(ticker.FixedFormatter(['-0.2', '-0.1', '0.0', '0.1', '0.2']))
axs[3].yaxis.set_major_locator(ticker.FixedLocator([-0.2,-0.1,0,0.1,0.2]))
axs[3].yaxis.set_major_formatter(ticker.FixedFormatter(['-0.2', '-0.1', '0.0', '0.1', '0.2']))


axs[3].set_xlabel(r"$t\mathrm{~ [Gyr]}$")
axs[4].set_xlabel(r"$t\mathrm{~ [Gyr]}$")
axs[5].set_xlabel(r"$t\mathrm{~ [Gyr]}$")

# add arrows for heat flow
arrow = patches.FancyArrowPatch(
            posA=(10, 0.01), # 0.1),
            posB=(10, 0.08), #0.01),
            arrowstyle='-|>',
            mutation_scale=20,
            color='gray',
            # mutation_scale=20,  # Adjust the size of the arrow
            linewidth=1.5  # Thicker line
        )
axs[2].add_patch(arrow)
arrow = patches.FancyArrowPatch(
            posA=(10, -0.01), # 0.1),
            posB=(10, -0.08), #0.01),
            arrowstyle='-|>',
            mutation_scale=20,
            color='gray',
            # mutation_scale=20,  # Adjust the size of the arrow
            linewidth=1.5  # Thicker line
        )
axs[2].add_patch(arrow)

axs[2].text(10, 0.1, 'Heat Flow In',
            ha='center', va='bottom', fontsize=20, color='gray')  # Align text to the top-right
axs[2].text(10, -0.1, 'Heat Flow Out',
            ha='center', va='top', fontsize=20, color='gray')  # Align text to the top-right



# Add a colorbar on the right
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])  # Only needed for the colorbar
# cbar = plt.colorbar(sm, ax=[axs[2], axs[5]]) #, pad=0.2)
cbar_ax = fig.add_axes([0.9, 0.15, 0.02, 0.7])  # [left, bottom, width, height]
cbar = fig.colorbar(sm, cax=cbar_ax)
# Set ticks explicitly
cbar.set_ticks([1e-2, 1e-1, 1])

# Custom labels
cbar.set_ticklabels([r'$10^{-2}$', r'$10^{-1}$', r'$1$'])
# cbar.set_label(r"$\mathrm{M_{peak} [M_{\odot}]}$")
cbar.set_label(r"$(M\mathrm{_{sub}} / M\mathrm{_{host})_{infall}}$", rotation=270, labelpad=30)

# axs[5].legend(loc='lower right')
# axs2.legend(loc='lower right')
fig.savefig(my_directory + f"plots/m10qbdfij_ke0005_energygrad5kpc_newlabel.pdf", bbox_inches='tight')
