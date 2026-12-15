# Figure 3

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib import rc, rcParams
# from matplotlib.gridspec import GridSpec
from matplotlib import font_manager
import matplotlib.patches as patches
import numpy as np
from astropy import units as ut
import os
from colossus.halo import profile_nfw
import halo_analysis as halo
import utilities as ut
import sys
import gizmo_analysis as gizmo
from astropy import units as u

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
figwidth = 17
figheight = 8

# simulations = [
#     'm10q_dmo_S70_rerun',
#     'm10d_dmo_S70',
#     'm10i_S70',
#     'm10b_dmo_S70_fixed20_G2024_highres',
#     'm10f_dmo_S70_rerun',
#     'm10j_S70',
#     ]

simulations = [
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
          CB_color[0],
          CB_color[5],
]

shapes = [
    'o',
    's',
    'D',
    'v',
    '^',
    '*',
]



fig, axs = plt.subplots(2, 3, figsize=(18.5, 12)) #, sharex=True, sharey=True)
axs = axs.reshape(-1)  # Flatten to axs[0], axs[1], ..., axs[5]
plt.subplots_adjust(wspace=0, hspace=0)

# first plot the analytic core density and radius
# read data from csv file
analytic_data = np.genfromtxt(
        '/Users/maya/Documents/UCI/SIDMHydro/data/analyticmodel_rhocrcnorm.csv',
        skip_header=1, delimiter=',',
        names="t, rhoc_norm, r_norm", 
    ).view(
        np.recarray
    )

# smooth the data
# n=2
# r_smoothed = np.array([analytic_data.r_norm[i-n : i+1] for i in range(n, len(analytic_data.r_norm))]).mean(1)
# rho_smoothed = np.array([analytic_data.rhoc_norm[i-n : i+1] for i in range(n, len(analytic_data.rhoc_norm))]).mean(1)


# Starting point
x1 = 6e-2
y1 = 300

# Log-log slope
slope = -2.38

# Step in log10(x)
dx_log = 0.1
x2 = x1 * 10**dx_log  # move 0.1 dex to the right
y2 = y1 * 10**(slope * dx_log)  # apply the log-log slope

# Add the arrow
arrow = patches.FancyArrowPatch(
    posA=(x2, y2),
    posB=(x1, y1),
    arrowstyle='-|>',
    mutation_scale=15,
    color='gray'
)
axs[1].add_patch(arrow)

# Add text at the tail (posA)
axs[1].text(
    x2, y2,                 # Coordinates of the tail
    r'$t$',      # Replace with your desired text
    ha='left',             # Horizontal alignment (adjust as needed)
    va='center',            # Vertical alignment
    # fontsize=17,            # Customize font size
    color='gray'            # Match arrow color if desired
)

# Starting point
x1 = 4e-2
y1 = 35

# Log-log slope
slope = -1.19

# Step in log10(x)
dx_log = 0.14
x2 = x1 * 10**dx_log  # move 0.1 dex to the right
y2 = y1 * 10**(slope * dx_log)  # apply the log-log slope

# Add the arrow
arrow = patches.FancyArrowPatch(
    posA=(x1, y1),
    posB=(x2, y2),
    arrowstyle='-|>',
    mutation_scale=15,
    color='gray'
)
axs[1].add_patch(arrow)

# Add text at the tail (posA)
axs[1].text(
    x1, y1,                 # Coordinates of the tail
    r'$t$',      # Replace with your desired text
    ha='right',             # Horizontal alignment (adjust as needed)
    va='center',            # Vertical alignment
    # fontsize=17,            # Customize font size
    color='gray'            # Match arrow color if desired
)

axs[1].scatter(0.45, 2.4, facecolors='none', edgecolors='gray', marker='o', s=150)
axs[1].text(0.47, 2.6, 
            r'$t_{\rm core, mod}$', 
            color='gray', 
            # fontsize=15
            ha='left',             # Horizontal alignment (adjust as needed)
            va='bottom',            # Vertical alignment
            )



def tcore_simulation(rho, tage, smooth=False):

    if smooth:
        # smooth core density data
        # n=5
        # rhoc_smoothed = np.array([rho[i-n : i+1] for i in range(n, len(rho))]).mean(1)
        # tage_smoothed = np.array([tage[i-n : i+1] for i in range(n, len(tage))]).mean(1)
        # rhoc0 = np.min(rhoc_smoothed)
        # minden = np.where(rhoc_smoothed == rhoc0)[0][0]
        # tcore = tage_smoothed[minden]

        # smooth core density data using a 0.6 Gyr moving window
        window = 0.6  # Gyr

        rhoc_smoothed = []
        tage_smoothed = []

        for n in range(len(tage)):

            # select all points within the surrounding 0.6 Gyr
            mask = (
                (tage >= tage[n] - (0.5*window)) &
                (tage <= tage[n] + (0.5*window))
            )

            rhoc_smoothed.append(
                np.mean(rho[mask])
            )

            tage_smoothed.append(
                np.mean(tage[mask])
            )

        rhoc_smoothed = np.array(rhoc_smoothed)
        tage_smoothed = np.array(tage_smoothed)
        rhoc0 = np.min(rhoc_smoothed)
        minden = np.where(rhoc_smoothed == rhoc0)[0][0]
        tcore = tage_smoothed[minden]
        assert np.isclose(tcore, tage[np.argmin(np.abs(tage - tcore))], atol=0.1)

    else:
        minden = np.where(rho == np.min(rho))[0][0]
        rhoc0 = rho[minden]
        tcore = tage[minden]
    return tcore, rhoc0, minden

def tcollapse_model_CDM_fit(data_den, C=0.71, sigmam=70):
    a = 4./np.sqrt(np.pi)
    G = 4.301e-6  # (km/s)^2 kpc / M_solar
    h = 0.702

    vmax = np.max(data_den.vcirc)
    rmax = data_den.r[np.where(data_den.vcirc == vmax)][0]
    rs = rmax / 2.16
    rhos = 1/G *(vmax / (1.64 * rs))**2

    CDMpNFW = profile_nfw.NFWProfile(
        rs = rs * h , rhos = rhos / h**2, z=0)  # units of Mvir/h
    NFW_fit_mask = np.where((data_den.r > 0.5) & (data_den.r < 30))[0]
    print("check!!! before", CDMpNFW.par['rhos'])
    print(CDMpNFW.par['rs'])
    CDMpNFWfit = CDMpNFW.fit(data_den.r[NFW_fit_mask]*h, data_den.den[NFW_fit_mask]/h**2, 'rho')
    rhos = CDMpNFW.par['rhos']
    rs = CDMpNFW.par['rs']
    print("check!!! after", CDMpNFW.par['rhos'])
    print(CDMpNFW.par['rs'])
    
    vmax_fit, _ = CDMpNFW.Vmax() # get the vmax value from the fitted NFW profile
    vc0_fit = 0.64 * vmax_fit  # from the Outmezguine paper
    print(f'CDM vc0_fit: {vc0_fit:.2f}')
    rhos = rhos * h**2  # convert back to physical units
    rs = rs / h # convert back to physical units
    # get vmax from CDMpNFW 
    print(f'CDM rhos: {rhos/1e7:.2f}; CDM rs: {rs:.2f}')
    
    rhoc0 = 2.4 * rhos


    tc0 = (2/(3*a * C * (sigmam*u.cm**2/u.g)*(rhoc0*u.Msun/u.kpc**3)*(vc0_fit*u.km/u.s))).to_value('Gyr')

    tcoll = 50 * tc0 # 400

    print(f'Model t_coll: {tcoll:.3f} Gyr')
    print(f'Model t_collapse: {tc0*400:.3f} Gyr')
    print(f'N: {7.55/tc0:.3f} Gyr')

    return tcoll, tc0

for i, sim in enumerate(simulations):

    min_den = np.where(analytic_data.rhoc_norm == min(analytic_data.rhoc_norm))[0][0]
    axs[i].plot(
        analytic_data.r_norm[min_den:],
        analytic_data.rhoc_norm[min_den:],
        color='dimgray',
        linestyle='--',
        # label='Model',
    )
    axs[i].plot(
        analytic_data.r_norm[:min_den],
        analytic_data.rhoc_norm[:min_den],
        color='lightgray',
        linestyle='--',
        # label='Model',
    )

    axs[i].axhline(y=2.4,
        color='gray',
        linestyle=':',
        linewidth=1.0,       # thinner line
        # label='Model',
    )
    axs[i].axvline(x=0.45,
        color='gray',
        linestyle=':',
        linewidth=1.0,       # thinner line
        # label='Model',
    )

    # read core density evolution
    try:
        core_data = np.genfromtxt(
            base_dir + sim + '/analyticdenfit.txt',
            names="a, tage, rhoc, r0, rcore, chi2, x, y, z", 
        ).view(
            np.recarray
        )  # created in master.py
    except:
        try:
            core_data = np.genfromtxt(
                base_dir + sim + '/analyticdenfit.txt',
                names="a, tage, rhoc, r0, rcore, vdispc, chi2, x, y, z", 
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

    if sim == 'm10q_r250_S70_DMO_k0p0005_eta0p0005':
        core_data = core_data[core_data['tage'] != 1.4939563273164835] # remove point that is miscentered
    
    # get CDM rhos and rs from tree
    if labels[i] == 'm10q-s70':
        CDMdir = f'{base_dir}m10q_cdm_fiducial'
    else:
        CDMdir = f'{base_dir}{labels[i][:4]}_CDM'
    
    halt = halo.io.IO.read_tree(simulation_directory=CDMdir)

    #get the host halo from merger trees
    hindices_today = np.where(halt['snapshot'] == 60)[0] # all halos today
    tree_host_index = halt['host.index'][hindices_today][0] # host halo index today
    
    #calculate CDM rhos and rs
    # CDM_rs = halt['scale.radius'][tree_host_index]
    # CDM_mvir = halt['mass'][tree_host_index]
    # CDM_rvir = halt['radius'][tree_host_index]
    # CDM_c = CDM_rvir / CDM_rs
    # denom = 4 * np.pi * CDM_rs**3 * (np.log(1 + CDM_c) - CDM_c / (1 + CDM_c))
    # CDM_rhos = CDM_mvir / denom  # Units: same as M_vir / (length)^3

    # do better job calculating CDM rhos and rs by fitting the NFW profile
    CDM_name = CDMdir.split('/')[-1]
    data_den = np.genfromtxt(
        my_directory + f'data/dwarfs_paper1/{CDM_name}/hostdensityprofile_scale1.0.txt',
        names="r, den, veldisp, vcirc, vmean, nptl"
    ).view(np.recarray)

    a = 4./np.sqrt(np.pi)
    G = 4.301e-6  # (km/s)^2 kpc / M_solar
    h = 0.702

    CDM_vmax = np.max(data_den.vcirc)
    CDM_rmax = data_den.r[np.where(data_den.vcirc == CDM_vmax)][0]
    CDM_rs = CDM_rmax / 2.16
    CDM_rhos = 1/G *(CDM_vmax / (1.64 * CDM_rs))**2

    CDMpNFW = profile_nfw.NFWProfile(
        rs = CDM_rs * h , rhos = CDM_rhos / h**2, z=0)  # units of Mvir/h
    NFW_fit_mask = np.where((data_den.r > 0.5) & (data_den.r < 30))[0]
    CDMpNFWfit = CDMpNFW.fit(data_den.r[NFW_fit_mask]*h, data_den.den[NFW_fit_mask]/h**2, 'rho')
    CDM_rhos = CDMpNFW.par['rhos']
    CDM_rs = CDMpNFW.par['rs']
    CDM_rhos = CDM_rhos * h**2  # convert back to physical units
    CDM_rs = CDM_rs / h # convert back to physical units

    # axs.scatter(
    #     core_data.rcore/CDM_rs,
    #     core_data.rhoc/CDM_rhos,
    #     s=12,
    #     color=colors[i],
    #     label=labels[i],
    #     marker=shapes[i],
    # )
    # iplot = i//3
    axs[i].plot(
        core_data.rcore/CDM_rs,
        core_data.rhoc/CDM_rhos,
        color='k',
        label=labels[i],
        # alpha=0.5,
        # marker=shapes[i],
    )

    axs[i].scatter(
        core_data.rcore[-1]/CDM_rs,
        core_data.rhoc[-1]/CDM_rhos,
        facecolor='k',
        # edgecolor='k',
        # label=labels[i],
        marker='o',
        s=50,
        zorder=100,
        # alpha=0.5,
        # marker=shapes[i],
    ) 
    # # Add the arrow
    # arrow = patches.FancyArrowPatch(
    #     posA=(core_data.rcore[-2]/CDM_rs, core_data.rhoc[-2]/CDM_rhos), 
    #     posB=(core_data.rcore[-1]/CDM_rs, core_data.rhoc[-1]/CDM_rhos),
    #     arrowstyle='->',
    #     mutation_scale=20,
    #     color=colors[i],
    #     zorder=100,
    # )
    # axs.add_patch(arrow)
    axs[i].scatter(
        core_data.rcore[0]/CDM_rs,
        core_data.rhoc[0]/CDM_rhos,
        facecolor='k',
        # edgecolor='k',
        # label=labels[i],
        marker='|',
        s=150,
        zorder=100,
        # alpha=0.5,
        # marker=shapes[i],
    )

    axs[i].text(0.95, 0.95, labels[i],
            transform=axs[i].transAxes,  # Use axes-relative coordinates
            ha='right', va='top') # Align text to the top-right
    
    # calculate the time it takes to reach min density
    smooth = labels[i] in ['m10q-s70', 'm10d-s70', 'm10i-s70'] # smooth is True for these sims
    tcoresim, rhoc0sim, minden = tcore_simulation(core_data.rhoc, core_data.tage, smooth=smooth)
    tcoremodel, tc0CDM = tcollapse_model_CDM_fit(data_den)

    perc_err_CDM = 100 * np.abs(tcoremodel - tcoresim) / tcoresim

    print(f'{labels[i]}: t_core_model = {tcoremodel:.1f} Gyr; t_core_sim = {tcoresim:.1f} Gyr; % error = {perc_err_CDM:.1f}%')

    # axs[i].text(0.05, 0.03, f'$t_{{\\rm core, sim}}={tcoresim:.2f}$ Gyr \n$t_{{\\rm core}}(\\rho_{{\\rm c,0}}, v_{{\\rm c,0}})={tcoremodel:.2f}$ Gyr ',
    axs[i].text(0.05, 0.05, f'$t_{{\\rm core, mod}}={tcoremodel:.1f}$ Gyr \n$t_{{\\rm core, sim}}={tcoresim:.1f}$ Gyr',
                transform=axs[i].transAxes,  # Use axes-relative coordinates
                ha='left', va='bottom') # Align text to the top-right

    if labels[i] == 'm10d-s70':
        axs[1].scatter(core_data.rcore[minden]/CDM_rs, 
                       rhoc0sim/CDM_rhos, 
                       facecolors='none', edgecolors='gray', marker='o', s=150)
        axs[1].text(core_data.rcore[minden]/CDM_rs + 0.1, 
                    rhoc0sim/CDM_rhos - 0.2, 
                    r'$t_{\rm core, sim}$', 
                    color='gray', 
                    # fontsize=15
                    ha='center',             # Horizontal alignment (adjust as needed)
                    va='top',            # Vertical alignment
                    )


    axs[i].set_xscale('log')
    axs[i].set_yscale('log')

    axs[i].set_xlim(3e-2, 1.5)
    axs[i].set_ylim(3e-1, 1e3)

    if i == 0 or i==3:
        axs[i].set_ylabel(r'$\rho_{\mathrm{c}}/\rho_{\mathrm{s, CDM}}$')
    else:
        axs[i].yaxis.set_major_locator(ticker.FixedLocator([1e0, 1e1, 1e2,1e3]))
        axs[i].yaxis.set_major_formatter(ticker.FixedFormatter(['', '', '', '']))
    if i == 3 or i==4 or i==5:
        axs[i].set_xlabel(r'$r_{\mathrm{core}}/r_{\mathrm{s, CDM}}$')

    def log_slope_fit(X, Y):
        """
        Fit log X = m log Y + b and compute scatter around fit.

        Returns
        -------
        m : float
            Log-log slope
        b : float
            Intercept
        residuals : ndarray
            Residuals in dex
        scatter_std : float
            Standard deviation of residuals (dex)
        scatter_rms : float
            RMS residual (dex)
        mad : float
            Mean absolute deviation (dex)
        """
        
        X = np.asarray(X)
        Y = np.asarray(Y)

        if X.shape != Y.shape:
            raise ValueError("X and Y must have the same shape")

        # Mask invalid values
        mask = (X > 0) & (Y > 0)
        X = X[mask]
        Y = Y[mask]

        logX = np.log10(X)
        logY = np.log10(Y)

        m, b = np.polyfit(logX, logY, 1)

        # predicted values
        logY_fit = m * logX + b

        # residuals
        residuals = logY - logY_fit

        scatter_std = np.std(residuals)
        scatter_rms = np.sqrt(np.mean(residuals**2))
        mad = np.mean(np.abs(residuals))

        return m, residuals, scatter_std, scatter_rms, mad, b
    
    slope, residuals, scatter_std, scatter_rms, mad, b = log_slope_fit(core_data.rcore[minden:]/CDM_rs, core_data.rhoc[minden:]/CDM_rhos)
    slope_core, residuals_core, scatter_std_core, scatter_rms_core, mad_core, b_core = log_slope_fit(core_data.rcore[:minden]/CDM_rs, core_data.rhoc[:minden]/CDM_rhos)
    
    mod_minden = np.where(analytic_data.rhoc_norm == min(analytic_data.rhoc_norm))[0][0]
    mod_start = np.where(analytic_data.r_norm > 0.05)[0][0]
    slope_mod, residuals_mod, scatter_std_mod, scatter_rms_mod, mad_mod, b_mod = log_slope_fit(analytic_data.r_norm[mod_minden:], analytic_data.rhoc_norm[mod_minden:])
    slope_mod_core, residuals_mod_core, scatter_std_mod_core, scatter_rms_mod_core, mad_mod_core, b_mod_core = log_slope_fit(analytic_data.r_norm[:mod_minden], analytic_data.rhoc_norm[:mod_minden])
    print('slope model collapse ', slope_mod)
    print('slope model core ', slope_mod_core)
    print('slope scatter std model collapse ', scatter_std_mod)
    print('slope scatter std model core ', scatter_std_mod_core)
    
    print(f'{labels[i]}: log-log slope collapse = {slope:.5f}')
    print('slope/model slope ', slope/slope_mod)
    print('slope scatter std ', scatter_std)
    
    print(f'{labels[i]}: log-log slope core = {slope_core:.5f}')
    print('slope/model slope ', slope_core/slope_mod_core)
    print('slope scatter std ', scatter_std_core)
    
    xslope = np.logspace(np.log10(core_data.rcore[0]/CDM_rs),np.log10(core_data.rcore[minden]/CDM_rs), 10)
    # yslope = (xslope / 10**b_core)**(1/slope_core)
    yslope = 10**b_core * xslope**slope_core
    axs[i].plot(xslope, yslope, color='red', linestyle='--')
    xslope_mod = np.logspace(np.log10(0.05),np.log10(core_data.rcore[minden]/CDM_rs), 10)
    # yslope_mod = (xslope / 10**b_mod_core)**(1/slope_mod_core)
    yslope_mod = 10**b_mod_core * xslope_mod**slope_mod_core
    axs[i].plot(xslope_mod, yslope_mod, color='green', linestyle='--')
    
    
    print(f'{labels[i]}: log-log slope model = {slope_mod:.5f}')
    print('minden', core_data.rhoc[minden]/CDM_rhos)
    print('min r', core_data.rcore[minden]/CDM_rs)
    print('minden inverse ratio', 1/(core_data.rhoc[minden]/CDM_rhos/2.4))
    print('min r frac', (core_data.rcore[minden]/CDM_rs/0.45))
    print('endden', core_data.rcore[-1]/CDM_rs, core_data.rhoc[-1]/CDM_rhos)
    dx = core_data.rcore[-1]/CDM_rs - core_data.rcore[minden]/CDM_rs
    dy = core_data.rhoc[minden]/CDM_rhos - core_data.rcore[minden]/CDM_rs
    print('dx', dx)
    print('dy', dy)
    print('dx/dy', dx/dy)
    


fig.savefig(my_directory + "plots/m10qbdfij_S70_ke0005_rhoc_rc_line_NFWfit_separateplots_size_smoothed0.6Gyr_wslopefit.png", bbox_inches='tight') #qbdfij
