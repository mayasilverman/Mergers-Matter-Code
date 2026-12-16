# Table 1 and Table 3

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib import rc, rcParams
# from matplotlib.gridspec import GridSpec
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np
from astropy import units as u
import os

import halo_analysis as halo
import utilities as ut
import sys
import gizmo_analysis as gizmo
from colossus.halo import profile_nfw
import contextlib
import io

my_directory = '/Users/maya/Documents/UCI/SIDMHydro/'
base_dir = '/Users/maya/Documents/UCI/SIDMHydro/data/dwarfs_paper1/'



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
    # 'm10q-s30',
    'm10q-s70',
    # 'm10q-s140',
    'm10d-s70',
    'm10i-s70',
    # 'm10b-s30',
    'm10b-s70',
    'm10f-s70',
    'm10j-s70',
]



sigmas = [
    # 30,
    70,  # m10i
    # 140,
    70,  # m10j
    70,  # m10b
    # 30,
    70,  # m10d
    70,  # m10q
    70,  # m10f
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
        #   CB_color[0],
          CB_color[0],
        #   CB_color[0],
          CB_color[5],
]



def tcollapse_model_SIDM(rhoc0, vc0, N=400, C=0.71, sigmam=70):

     # Constants
    a = 4./np.sqrt(np.pi)

    tc0 = (2/(3*a * C * (sigmam*u.cm**2/u.g)*(rhoc0*u.Msun/u.kpc**3)*(vc0*u.km/u.s))).to_value('Gyr')

    tcoll = N * tc0 # 400

    return tcoll, tc0


def tcollapse_model_CDM_fit(data_den, N=400, C=0.71, sigmam=70):
    a = 4./np.sqrt(np.pi)
    G = 4.301e-6  # (km/s)^2 kpc / M_solar
    h = 0.702

    vmax = np.max(data_den.vcirc)
    # vc0 = 0.64 * vmax  # from the Outmezguine paper
    rmax = data_den.r[np.where(data_den.vcirc == vmax)][0]
    rs = rmax / 2.16
    rhos = 1/G *(vmax / (1.64 * rs))**2

    CDMpNFW = profile_nfw.NFWProfile(
        rs = rs * h , rhos = rhos / h**2, z=0)  # units of Mvir/h
    NFW_fit_mask = np.where((data_den.r > 0.5) & (data_den.r < 30))[0]
    CDMpNFWfit = CDMpNFW.fit(data_den.r[NFW_fit_mask]*h, data_den.den[NFW_fit_mask]/h**2, 'rho', verbose=False)
    rhos = CDMpNFW.par['rhos']
    rs = CDMpNFW.par['rs']
    
    vmax_fit, _ = CDMpNFW.Vmax() # get the vmax value from the fitted NFW profile
    # print('Vmax: ', vmax, vmax_fit)
    vc0_fit = 0.64 * vmax_fit  # from the Outmezguine paper
    rhos = rhos * h**2  # convert back to physical units
    rs = rs / h # convert back to physical units
    # get vmax from CDMpNFW 
    print(f'CDM rhos: {rhos/1e7:.2f}; CDM rs: {rs:.2f}')
    
    rhoc0 = 2.4 * rhos

    trelax = ((rhos * u.Msun/u.kpc**3 * vmax_fit*u.km/u.s * sigmam*u.cm**2/u.g)**(-1)).to_value('Gyr')

    tc0 = (2/(3*a * C * (sigmam*u.cm**2/u.g)*(rhoc0*u.Msun/u.kpc**3)*(vc0_fit*u.km/u.s))).to_value('Gyr')
    tcoll = N * tc0

    return tcoll, tc0, trelax

def tcollapse_simulation(rho, vdisp, tage, smooth=False):

    if smooth:
        # smooth core density data
        # n=5
        # rhoc_smoothed = np.array([rho[i-n : i+1] for i in range(n, len(rho))]).mean(1)
        # tage_smoothed = np.array([tage[i-n : i+1] for i in range(n, len(tage))]).mean(1)
        # rhoc0 = np.min(rhoc_smoothed)
        # tcore = tage_smoothed[rhoc_smoothed == rhoc0][0]
        # # print('tcore', tcore, tage[np.argmin(np.abs(tage - tcore))])
        # # print(tage)
        # vdisp0 = vdisp[np.argmin(np.abs(tage - tcore))]
        # assert np.isclose(tcore, tage[np.argmin(np.abs(tage - tcore))], atol=0.1)

        # smooth core density data using a 0.6 Gyr moving window
        print('SMOOTHING')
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
        vdisp0 = vdisp[np.argmin(np.abs(tage - tcore))]
        assert np.isclose(tcore, tage[np.argmin(np.abs(tage - tcore))], atol=0.1)

    else:
        minden = np.where(rho == np.min(rho))[0][0]
        rhoc0 = rho[minden]
        vdisp0 = vdisp[minden]
        tcore = tage[minden]

    rho_coll = rhoc0 * 10
    # print('rho_coll = ', rho_coll)
    # print('rhoc0 = ', rho)
    if rho[-1] < rho_coll:
        rho_coll_index = 0
    else:
        rho_coll_index = np.where((rho >= rho_coll) & (tage > tcore))[0][0]

    t_coll = tage[rho_coll_index] # - tcore # subtract the time at which the core density is at its minimum
    if t_coll == tage[0]:
        print('t_coll is zero, setting to max age')
        t_coll = np.max(tage)
    # else:
    #     t_coll -= tcore # subtract the time at which the core density is at its minimum

    return t_coll, tcore, rhoc0, vdisp0



# Loop over simulations and collect tcoll values
for i, sim in enumerate(simulations):
    print(' ')
    print(sim)
    smooth = labels[i] in ['m10q-s70', 'm10d-s70', 'm10i-s70']

    core_data = np.genfromtxt(
        base_dir + sim + '/analyticdenfit.txt',
        names="a, tage, rhoc, r0, rcore, vdispc, chi2, x, y, z"
    ).view(np.recarray)

    if labels[i] == 'm10q-s70' or labels[i] == 'm10q-s30' or labels[i] == 'm10q-s140':
        CDMdir = f'{base_dir}m10q_cdm_fiducial'
    else:
        CDMdir = f'{base_dir}{labels[i][:4]}_CDM'

    CDM_name = CDMdir.split('/')[-1]
    data_den = np.genfromtxt(
        my_directory + f'data/dwarfs_paper1/{CDM_name}/hostdensityprofile_scale1.0.txt',
        names="r, den, veldisp, vcirc, vmean, nptl"
    ).view(np.recarray)


    tcoll_sim, tcoresim, rhoc0, vdispc0 = tcollapse_simulation(core_data.rhoc, core_data.vdispc, core_data.tage, smooth=smooth)

    t_coll_model_CDM, tc0CDM, trelaxCDM = tcollapse_model_CDM_fit(data_den, N=400, C=0.71, sigmam=sigmas[i])
    print(f'{labels[i]}: t_coll_model_CDM = {t_coll_model_CDM:.2f}')
    print(f'{labels[i]}: trelaxCDM = {trelaxCDM:.2f} Gyr; {2/(3* 4./np.sqrt(np.pi) * 0.71 * 2.4 * 0.64)*trelaxCDM:.2f}')
    print(f'factor = {2/(3* 4./np.sqrt(np.pi) * 0.71 * 2.4 * 0.64):.2f}')
    print(f'{labels[i]}: tc0CDM = {tc0CDM:.2f} Gyr')
    
    t_coll_model_SIDM, tc0SIDM = tcollapse_model_SIDM(rhoc0, vdispc0, N=400, C=0.71, sigmam=sigmas[i])
    print(f'{labels[i]}: t_coll_model_SIDM = {t_coll_model_SIDM:.2f}')

    print(f'{labels[i]}: t_coll_sim = {tcoll_sim:.2f} Gyr = {tcoll_sim/tc0CDM:.2f} tc0CDM = {tcoll_sim/tc0SIDM:.2f} tc0SIDM')
    # print(f'{labels[i]}: t_coll_sim = {tcoll_sim/tc0CDM:.2f} tc0CDM')
    # print(f'{labels[i]}: t_coll_sim = {tcoll_sim/tc0SIDM:.2f} tc0SIDM')


    t_core_model_CDM, _ , _= tcollapse_model_CDM_fit(data_den, N=70, C=0.71, sigmam=sigmas[i])
    print(f'{labels[i]}: t_core_model_CDM = {t_core_model_CDM:.2f}')
    
    t_core_model_SIDM, _ = tcollapse_model_SIDM(rhoc0, vdispc0, N=70, C=0.71, sigmam=sigmas[i])
    print(f'{labels[i]}: t_core_model_SIDM = {t_core_model_SIDM:.2f}')

    print(f'{labels[i]}: t_core_sim = {tcoresim:.2f} Gyr = {tcoresim/tc0CDM:.2f} tc0CDM = {tcoresim/tc0SIDM:.2f} tc0SIDM')
    # print(f'{labels[i]}: t_core_sim = {tcoresim/tc0CDM:.2f} tc0CDM')
    # print(f'{labels[i]}: t_core_sim = {tcoresim/tc0SIDM:.2f} tc0SIDM')

    t_gcp_model_CDM, _ , _= tcollapse_model_CDM_fit(data_den, N=350, C=0.71, sigmam=sigmas[i])
    print(f'{labels[i]}: t_gcp_model_CDM = {t_gcp_model_CDM:.2f}')
    
    t_gcp_model_SIDM, _ = tcollapse_model_SIDM(rhoc0, vdispc0, N=350, C=0.71, sigmam=sigmas[i])
    print(f'{labels[i]}: t_gcp_model_SIDM = {t_gcp_model_SIDM:.2f}')

    tgcp_sim = tcoll_sim-tcoresim
    print(f'{labels[i]}: t_gcp_sim = {tgcp_sim:.2f} Gyr = {tgcp_sim/tc0CDM:.2f} tc0CDM = {tgcp_sim/tc0SIDM:.2f} tc0SIDM')
   
    print('CDM fractional diff tgcp = ', np.abs(t_gcp_model_CDM - tgcp_sim)/tgcp_sim)
    print('SIDM fractional diff tgcp = ', np.abs(t_gcp_model_SIDM - tgcp_sim)/tgcp_sim)
    print('-----------------------------------------')

    # perc_err_CDM = 100 * np.abs(t_coll_model_CDM - tcoll_sim) / tcoll_sim
    # perc_err_SIDM = 100 * np.abs(t_coll_model_SIDM - tcoll_sim) / tcoll_sim
    # print(f'{labels[i]}: % error CDM = {perc_err_CDM:.3f}%; % error SIDM = {perc_err_SIDM:.3f}%')

    # def chi2(tobs, tmodel):
    #     return (tobs - tmodel)**2 / tobs
    
    # print(f'{labels[i]}: chi2 CDM = {chi2(tcoll_sim, t_coll_model_CDM):.3f}')
    # print(f'{labels[i]}: chi2 SIDM = {chi2(tcoll_sim, t_coll_model_SIDM):.3f}') 


constants = (2. * np.sqrt(np.pi)) / ( 3 * 4 * 0.6 * 2.4 * 0.64)

print(constants)

print(2/ (3 * 0.45 * np.sqrt(2.4) * 2.4))

Vmaxtov0 = (2.16)**(-0.5) * (np.sqrt(np.log(3.16) - ((2.16)/(3.16))))

print(Vmaxtov0)

tc0tot0 = 2 * ( 3* 0.71 * 2.4 * 0.64 )**(-1)

print(tc0tot0)

print(tc0tot0/Vmaxtov0)

print(20/(tc0tot0/Vmaxtov0))
print(70/(tc0tot0/Vmaxtov0))

print(np.sqrt(2**(2/3)-1)/np.sqrt(3))