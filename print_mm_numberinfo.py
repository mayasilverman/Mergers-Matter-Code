# Table 2

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.cm import get_cmap
from matplotlib.colors import LogNorm
from matplotlib.colors import Normalize
from matplotlib.colorbar import ColorbarBase
import matplotlib.gridspec as gridspec
from astropy import units as u
from astropy import constants as const


import numpy as np
import pandas as pd

my_directory = '/Users/maya/Documents/UCI/SIDMHydro/'

# simlist = [
#     'm10q_dmo_S70_rerun',
#     'm10d_dmo_S70',
#     'm10i_S70',
#     'm10b_dmo_S70_fixed20_G2024_highres',
#     'm10f_dmo_S70_rerun',
#     'm10j_S70',
#     ]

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
    'm10f_r250_S70_DMO_k0p0005_eta0p0005',
    'm10j_r250_S70_DMO_k0p0005_eta0p0005',
]

rho_rs_map = {
    "m10q_r250_S70_DMO_k0p0005_eta0p0005": {"rho_s": 2.53e7 * u.Msun / u.kpc**3, "r_s": 2.72 * u.kpc},
    "m10b_r250_S70_DMO_k0p0005_eta0p0005": {"rho_s": 2.02e7 * u.Msun / u.kpc**3, "r_s": 2.31 * u.kpc},
    "m10b_r250_S30_DMO_k0p0005_e0p0005": {"rho_s": 2.02e7 * u.Msun / u.kpc**3, "r_s": 2.31 * u.kpc},
    "m10d_r250_S70_DMO_k0p0005_eta0p0005": {"rho_s": 3.67e7 * u.Msun / u.kpc**3, "r_s": 1.78 * u.kpc},
    "m10f_r250_S70_DMO_k0p0005_eta0p0005": {"rho_s": 2.44e7 * u.Msun / u.kpc**3, "r_s": 2.45 * u.kpc},
    "m10i_r250_S70_DMO_k0p0005_eta0p0005": {"rho_s": 6.79e7 * u.Msun / u.kpc**3, "r_s": 1.66 * u.kpc},
    "m10j_r250_S70_DMO_k0p0005_eta0p0005": {"rho_s": 6.90e7 * u.Msun / u.kpc**3, "r_s": 1.62 * u.kpc},
}
# rho_s in Msun / kpc^3
# r_s in kpc

fig, axs = plt.subplots(1, 1, figsize=(5,5))

sigma = 70 * u.cm**2 / u.g

all_dt_maps = {}

all_vtanvtot = []

for n, sim in enumerate(simlist):
    mergers = pd.read_csv(my_directory + 'data/dwarfs_paper1/' + sim + '/massivemergers_vtanvtot_infall.csv')
    # sort by infall time
    mergers = mergers.sort_values("infall.time.first").reset_index(drop=True)
    # mergers =  mergers[mergers["sub.mass.infall.norm"] >= 0.01]
    # mergers =  mergers[mergers["vtan.vtot.infall"] <= 0.2]
    massive_mergers = mergers[mergers["sub.mass.infall.first.norm"] >= 0.1]
    major_merger = mergers[mergers["sub.mass.infall.first.norm"] >= 0.3]
    mvmask = (mergers["sub.mass.infall.first.norm"] >= 0.1) & (mergers["vtan.vtot.infall.first"] <= 0.2)
    massinf = mergers["sub.mass.infall.first.norm"][mvmask]
    tinfall = mergers["infall.time.first"][mvmask]
    vtanvtot = mergers["vtan.vtot.infall.first"][mvmask]
    all_vtanvtot.extend(mergers["vtan.vtot.infall.first"].to_numpy())


    # print(mergers["infall.time"])

    print(f"Simulation: {sim}")
    print(f"Total number of mergers: {len(mergers)}")
    print(f"Number of massive mergers (Msub/Mhost > 0.1): {len(massive_mergers)}")
    print(f"Median of vtan/vtot: {np.median(mergers['vtan.vtot.infall.first'])}")
    print(f"Number of major mergers (Msub/Mhost > 0.3): {len(major_merger)}")
    print(f"Mass ratio of massive radial mergers: {massinf.values}")
    print(f"Infall times of massive radial mergers (Gyr): {tinfall.values}")
    print(f"Vtan/Vtot at infall of massive radial mergers: {vtanvtot.values}")
    # print('vtan/vtot\n', mergers['vtan.vtot.infall.first'])
    # print('tinfall\n', mergers['infall.time.first'])
    # print('msub/mhost\n', mergers['sub.mass.infall.first.norm'])
    # print("--------------------------------------------------") 

    rho_s = rho_rs_map[sim]["rho_s"]
    r_s = rho_rs_map[sim]["r_s"]
    v0 = (np.sqrt(4 * np.pi * const.G * rho_s * r_s**2)).to(u.km / u.s)
    t0 = (np.sqrt(16 / np.pi) * rho_s * v0 * sigma) ** -1
    t0 = t0.to_value(u.Gyr)
    times = mergers["infall.time.first"].to_numpy()
    dt = np.diff(times)
    max_gap_over_t0 = np.max(dt) / t0
    print(f"Max gap between mergers / t0: {max_gap_over_t0:.2f}")
    

    # mergers = mergers[mergers["sub.mass.infall.norm"] >= 0.01].copy()
    mergers = mergers.copy()

    # keep original row index so final result can be mapped back if needed
    mergers["orig_idx"] = mergers.index

    times = mergers["infall.time.first"].to_numpy()
    masses = mergers["sub.mass.infall.first.norm"].to_numpy()

    dt_list = []

    for i in range(len(mergers)):
        
        t_i = times[i]

        # only consider mergers at strictly earlier times
        earlier_mask = (times[:i] < t_i) #& (times[:i] > 1)

        if (not np.any(earlier_mask)): #or (not t_i > 1):
            dt_list.append(np.inf)
            continue

        earlier_times = times[:i][earlier_mask]
        earlier_masses = masses[:i][earlier_mask]

        # among strictly earlier mergers, find the most massive one
        j_rel = np.argmax(earlier_masses)
        # print("earlier mases:", earlier_masses)
        # j_rel = np.where(earlier_masses > 0.1)
        # print("j_rel:", j_rel)
        t_ref = earlier_times[j_rel]

        dt_list.append(t_i - t_ref)

    mergers["dt_from_prev_most_massive_earlier"] = dt_list

    # # map by original merger index
    # dt_map = dict(
    #     zip(
    #         mergers["orig_idx"],
    #         mergers["dt_from_prev_most_massive_earlier"]
    #     )
    # )

    # all_dt_maps[sim] = dt_map

    # t = (np.sum(mergers["infall.time"] * mergers["sub.mass.infall.norm"])/(50*t0))

    # mostmassivemerger = mergers["infall.time"][mergers["sub.mass.infall.norm"] >= max(mergers["sub.mass.infall.norm"])]

    # mergers = mergers.sort_values("infall.time").reset_index(drop=True)
    # firsttime = mergers["infall.time"][0]
    # dt_list = []
    # for i in mergers.index:
    #     # if i == 1:
    #     while mergers["infall.time"][i] == firsttime:
    #         dt_list.append(np.inf)   # first event has no previous reference
    #         break
    #     currenttime = mergers["infall.time"][i]
    #     mostmassivemergersofar = mergers[mergers["sub.mass.infall.norm"] == max(mergers["sub.mass.infall.norm"][mergers["infall.time"] < currenttime])]
    #     tsincelast = currenttime - mostmassivemergersofar["infall.time"]
    #     dt_list.append(tsincelast.values[0])


    # # sort chronologically
    # mergers = mergers.sort_values("infall.time").reset_index(drop=True)

    # times = mergers["infall.time"].values
    # masses = mergers["sub.mass.infall.norm"].values

    # dt_list = []

    # max_mass_so_far = -np.inf
    # t_max_mass = None

    # for t, m in zip(times, masses):

    #     if t_max_mass is None:
    #         dt_list.append(np.inf)   # first event has no previous reference
    #     else:
    #         dt_list.append(t - t_max_mass)

    #     if m > max_mass_so_far:
    #         max_mass_so_far = m
    #         t_max_mass = t
        
    # print(f"dt_list: {dt_list}")
    
    # print("t0:", t0)
    insidesum = mergers["infall.time.first"] * mergers["sub.mass.infall.first.norm"] / (np.array(dt_list))
    # insidesum = mergers["sub.mass.infall.norm"] * ( mergers["infall.time"] / (np.array(dt_list)) + 1/mergers["vtan.vtot.infall"])
    # print("inside sum\n", insidesum)
    t = (np.sum(insidesum))

    # insidesum = mergers["sub.mass.infall.norm"] * mergers["infall.time"] * ( (1 / (50*t0)) + (1 / np.array(dt_list)))
    # print("inside sum\n", insidesum)
    # t = (np.sum(insidesum))

    # print(f"Mass-weighted infall time: {t:.3f}")

    print("--------------------------------------------------") 

    axs.scatter(n, t)

plt.xlabel("Simulation")
plt.ylabel("Mass-weighted infall time")

fig.savefig(my_directory + "plots/mass_weighted_infall_time_first.png")

print(f"Median of vtan/vtot: {np.median(all_vtanvtot)}")
