import gizmo_analysis as gizmo
import halo_analysis as halo
import utilities as ut
# from gizmo_analysis import gizmo_track

import numpy as np

import matplotlib.pyplot as plt
from matplotlib import colors

import h5py

import os
import sys

# simulation_directory='/scratch1/08772/tg880714/dmonly_fullsuite_10Feb15/m10b_cdm'

def find_center(simulation_directory):
    # read halo merger trees across all snapshots
    # this is a concatenated array of all halos across all snaphots, with pointers to progenitor and descendant halos
    halt = halo.io.IO.read_tree(simulation_directory=simulation_directory)
    print('sim dir:', simulation_directory)

    largest_snapshot = np.max(halt['snapshot'])
    print('using Snapshot ', largest_snapshot, ' as latest snapshot.')
    earliest_snapshot = np.min(halt['snapshot'])
    print('using Snapshot ', earliest_snapshot, ' as earliest snapshot.')
    hindices_today = np.where(halt['snapshot'] == largest_snapshot)[0]
    mostmassive_index = np.where(halt['mass'][hindices_today] == np.max(halt['mass'][hindices_today]))[0]
    host_index = halt['host.index'][hindices_today][0]

    # halt.prop() computes derived quantities and can make walking the halo merger tree much easier

    # for halo with tree index = host_index, get its main progenitors going back as far as can (including self)
    prog_indices = halt.prop('progenitor.main.indices', host_index)

    hostposition = halt['position'][prog_indices] # [comoving kpc]
    hostvelocity = halt['velocity'][prog_indices] # [km/s physical]
    snapshotindex = halt['snapshot'][prog_indices]
    hostmass = halt['mass'][prog_indices]

    # print(hostposition)
    # print(hostmass)
    # print(snapshotindex)

    # hindices_14 = np.where(halt['snapshot'] == 14)[0]
    # host_mass_14 = hostmass[snapshotindex == 14][0]
    # print('host mass at 14', host_mass_14)
    # print('top 10 most massive at 14: ', halt['mass'][hindices_14][:10])

    trackdir = '/home1/08772/tg880714/plots/data/dwarfs_paper1/' + os.path.basename(simulation_directory)+ "/track/"
    # Check if the output directory exists, create it if not
    if not os.path.exists(trackdir):
        os.makedirs(trackdir)

    # Create an HDF5 file
    # with h5py.File(simulation_directory + "/track/my_host_coordinates.hdf5", "w") as f:
    with h5py.File(trackdir + "my_host_coordinates.hdf5", "w") as f:
        # Create multiple datasets
        f.create_dataset("host.position", data=hostposition)
        f.create_dataset("host.velocity", data=hostvelocity)
        f.create_dataset("snapshot.index", data=snapshotindex)

        # Add metadata
        f["host.position"].attrs["description"] = "3D position of the host in comoving kpc"
        f["host.velocity"].attrs["description"] = "3D velocity of the host in physical km/s"

    # Create figure and axis
    fig, ax = plt.subplots(figsize=(8, 8))

    # Scatter plot with improved aesthetics
    sc = ax.scatter(hostposition[:, 0], hostposition[:, 1], s=5, c=snapshotindex, cmap='cool')

    # Labels and title
    ax.set_xlabel('x [ckpc]') #, fontsize=12)
    ax.set_ylabel('y [ckpc]') #, fontsize=12)
    ax.set_title(os.path.basename(simulation_directory), fontsize=20)

    # Grid and formatting\Nax.grid(True, linestyle='--', linewidth=0.5, alpha=0.5)
    # ax.set_aspect('equal')

    # Add color bar for context
    cbar = plt.colorbar(sc, ax=ax)
    cbar.set_label('Snapshot Index')

    # Save figure
    print('save fig as:', trackdir + 'xyscatter_plot.png')
    plt.savefig(trackdir + 'xyscatter_plot.png')


# simdirs = [
#     '/scratch1/08772/tg880714/dmonly_fullsuite_13May25/m10q_dmo_S70_kappa0p01_eta0p02',
#     # '/scratch1/08772/tg880714/m10q_r250_dmonly_knscan/S70_fixedsoft20_knscan2',
#     # '/scratch1/08772/tg880714/m10q_r250_dmonly_knscan/S70_fixedsoft20_knscan3',
#     # '/scratch1/08772/tg880714/m10q_r250_dmonly_knscan/S70_fixedsoft20_knscan4',
#     # '/scratch1/08772/tg880714/m10q_r250_dmonly_knscan/S70_fixedsoft20_knscan5',
#     # '/scratch1/08772/tg880714/m10q_r250_dmonly_knscan/S70_fixedsoft20_knscan6',
# ]

# for simdir in simdirs:
simdir = sys.argv[1]
find_center(simdir)