import sys
import os
import numpy as np
import matplotlib
from matplotlib import pyplot as plt
import gizmo_analysis as gizmo
import utilities as ut
import calculatons_speedy as ca
import multiprocessing
from multiprocessing import Pool
import h5py
import halo_analysis as halo

"""
to run this code:
python analysis_scripts/analysis_speedy.py simulation_dir nbegin nend
python analysis_scripts/analysis_speedy.py /scratch1/08772/tg880714/m10q_r250_dmonly_testthread/S70_adaptive10_G2017_exact m10q_r250_DMO_S70_adaptive10_G2017_exact/ 58 61
python analysis_scripts/analysis_speedy.py /scratch1/08772/tg880714/dmonly_suite_28May24/S70_adaptive10_G2020_exact_m10b m10b_r250_DMO_S70_adaptive10_G2020_exact_m10b/ 1 61

"""

my_directory = "/home1/08772/tg880714/"
# # simulation_directory = "/scratch1/08772/tg880714/m10q_r250_dmonly_knscan/S70_fixedsoft20_knscan6" # "/scratch/projects/xsede/GalaxiesOnFIRE/dm_only/high_cros_sidm_suite/m10q_r250/CDM" #"/scratch/08772/tg880714/SIDMhydro/code_gizmo/" '/scratch/08772/tg880714/SIDMhydro/code_master_sidm/code_gizmo/' 
# # simname='m10q_r250_DMO_S70_fixed20_knscan6/'

simulation_directory = sys.argv[1]
# simname = sys.argv[2]
# output_directory = os.path.join(my_directory, "plots/data/", simname)
last_two = "/".join(simulation_directory.rstrip("/").split("/")[-2:])
simname = os.path.basename(simulation_directory)
output_directory = os.path.join(my_directory, 'plots/data/dwarfs_paper1', simname)
print('output dir: ', output_directory)

nbegin = int(sys.argv[2]) #1
nend = int(sys.argv[3]) # 60

# Check if the output directory exists, create it if not
if not os.path.exists(output_directory):
    os.makedirs(output_directory)

try:
    snapshots_a = np.genfromtxt(
        simulation_directory + "/snapshot_scale-factors.txt",
        names="scalefactor",
        # delimiter=",",
    ).view(np.recarray)
except:
    snapshots_a = np.genfromtxt(
        simulation_directory + "/snapshot_scalefactors.txt",
        names="scalefactor",
        # delimiter=",",
    ).view(np.recarray)

print(output_directory + "/track/my_host_coordinates.hdf5")
print(simulation_directory + "track/my_host_coordinates.hdf5")

# read host center data
if os.path.exists(output_directory + "/track/my_host_coordinates.hdf5"):
    with h5py.File(output_directory + "/track/my_host_coordinates.hdf5", "r") as f:
        # Read datasets
        hostposition = f["host.position"][:]
        hostvelocity = f["host.velocity"][:]
        snapshotindex = f["snapshot.index"][:]
    use_my_center=True

elif os.path.exists(simulation_directory + "track/my_host_coordinates.hdf5"):
    with h5py.File(simulation_directory + "track/my_host_coordinates.hdf5", "r") as f:
        # Read datasets
        hostposition = f["host.position"][:]
        hostvelocity = f["host.velocity"][:]
        snapshotindex = f["snapshot.index"][:]
    use_my_center=True

else:
    use_my_center=False # center using Gizmo analysis methods
    print("CAUTION: centering using Gizmo Analysis methods!")

# load the halo merger trees from consistent trees
halt = halo.io.IO.read_tree(simulation_directory=simulation_directory) 

print("######################### use my center = ", use_my_center)
# exit(0)

def get_data(a, halt=halt, usemycenter=use_my_center):
    
    print(f"Processing scale factor {a}")


    if usemycenter is True:
        print(a, simulation_directory)
        pdata=gizmo.io.Read.read_snapshots(['dark'], 'scalefactor', a, 
            simulation_directory=simulation_directory, assign_hosts=False) # don't assign host so that I can assign host

        snap_num=pdata.snapshot['index']
        # print(snap_num, "!!!")
        hostcoordind = np.where(snapshotindex==float(snap_num))
        hostposition_a = hostposition[hostcoordind]
        print(hostposition_a, "!!!!")
        hostvelocity_a = hostvelocity[hostcoordind]

        pdata.host = {'position': hostposition_a, 'velocity': hostvelocity_a, 
              'rotation': [], 'axis.ratios': []}
        pdata['dark']['position.centered'] = (pdata['dark']['position'] - hostposition_a) * a # in kpc physical
        pdata['dark']['position.centered.total'] = np.linalg.norm(pdata['dark']['position.centered'], axis=1) # kpc physical
        pdata['dark']['velocity.centered'] = ut.coordinate.get_velocity_differences(
            velocity_vectors_1=pdata['dark']['velocity'],
            velocity_vectors_2=hostvelocity_a,
            position_vectors_1=pdata['dark']['position'],
            position_vectors_2=hostposition_a,
            periodic_length=pdata.info['box.length'],
            scalefactor=pdata.snapshot['scalefactor'],
            hubble_time=pdata.snapshot['time.hubble'],
            total_velocity=False,
        )
        # pdata['dark']['velocity.centered'] = pdata['dark']['velocity'] - hostvelocity_a
        pdata['dark']['velocity.centered.total'] = np.linalg.norm(pdata['dark']['velocity.centered'], axis=1)
        # print(pdata['dark']['position.centered'])
        # print(pdata.host['position'])
        # pdata.host['velocity'] = hostvelocity_a # assign host velocity

    else:
        pdata=gizmo.io.Read.read_snapshots(['dark'], 'scalefactor', a, 
            simulation_directory=simulation_directory, assign_hosts='mass') # assign host using Rockstar halo coordinates or shrinking spheres on mass if Rockstar is not run
    # print(pdata.host['position'])
    # print("particle data loaded")
    # print(pdata['dark'].keys())
    tage = pdata.snapshot['time']
    snapind = pdata.snapshot['index']

    #get the host halo from merger trees
    hindices_a = np.where(halt['snapshot'] == snapind)[0] # all halos at time of snapshot
    print('snapshot:', snapind, 'hindices:', hindices_a)
    tree_host_index = halt['host.index'][hindices_a][0] # host halo index at time of snapshot
    rvir = halt['radius'][tree_host_index] # kpc physical
    mvir = halt['mass'][tree_host_index]
    print('host raidus today= ', rvir, 'kpc')
    ## mvir, rvir = ca.mass(pdata)
    ## energy = ca.calc_energy(pdata)


    rhoc, vc, numptl, rcore, rhoc_shell, nptl_shell, v_mean, sigmavr = ca.central_density(pdata, 200, mask='radius')
    r = 10 ** np.arange(-1.3, 2.4, 0.06) # radial bins to calculate the density
    den, veldisp, vcirc, vm, nptl = ca.density_profile(pdata, r)
    rhalf, denhalf = ca.core_radius(den, r, num_points=100)
    rho_core_fit, r0_fit, r_core_fit, vdispc, chi2_red, core_cm_x, core_cm_y, core_cm_z = ca.find_core_den(pdata, a, rvir, output_directory, simname)
    rhoc1, vc1, nptl1, rcore1, rhoc_shell1, nptl_shell1, v_mean1, sigmavr1 = ca.central_density(pdata, r_core_fit, mask='radius')
    kin_e1, numptl_kine1, mdm = ca.get_kin_e(pdata, 1)
    ## kin_e1bin, numptl_kine1bin, mdm = ca.get_kin_e(pdata, 1, bin=True, dr=0.1)
    kin_e2, numptl_kine2, mdm = ca.get_kin_e(pdata, 2)
    ## kin_e3, numptl_kine3, mdm = ca.get_kin_e(pdata, 3)
    kin_e4, numptl_kine4, mdm = ca.get_kin_e(pdata, 4)
    kin_e5, numptl_kine5, mdm = ca.get_kin_e(pdata, 5)
    kin_e10, numptl_kine10, mdm = ca.get_kin_e(pdata, 10)
    kin_e0p2, numptl_kine0p2, mdm = ca.get_kin_e(pdata, 0.2)
    kin_e_rcore, nptl_rcore, mdm = ca.get_kin_e(pdata, r_core_fit)
    kin_e_2rcore, nptl_2rcore, mdm = ca.get_kin_e(pdata, 2*r_core_fit)
    kin_e_4rcore, nptl_4rcore, mdm = ca.get_kin_e(pdata, 4*r_core_fit)

    _ = ca.surf_den(pdata, simulation_directory, a, output_directory)

    # print("making KE movie..........", output_directory)
    # _ = ca.energy_hist(pdata, simulation_directory, a, r_core_fit, output_directory)

    del pdata

    # Collect the outputs in a dictionary
    result = {
        'a': a,
        'tage': tage,
        'mvir': mvir,
        'rvir': rvir,
        'rhoc': rhoc,
        'vc': vc,
        'numptl': numptl,
        'rcore': rcore,
        'rhoc_shell': rhoc_shell,
        'nptl_shell': nptl_shell,
        'v_mean': v_mean,
        'sigmavr': sigmavr,
        'r': r,
        'den': den,
        'veldisp': veldisp,
        'vcirc': vcirc,
        'vm': vm,
        'nptl': nptl,
        'r_0': r0_fit,
        'den_0': rho_core_fit,
        'r_core': r_core_fit, 
        'vdisp_core': vdispc,
        'chi2': chi2_red,
        'core_cm_x': core_cm_x,
        'core_cm_y': core_cm_y,
        'core_cm_z': core_cm_z,
        'rhalf': rhalf,
        'denhalf': denhalf,
        'rhoc1': rhoc1,
        'vc1': vc1,
        'nptl1': nptl1,
        'rcore1': rcore1,
        'rhoc_shell1': rhoc_shell1,
        'nptl_shell1': nptl_shell1,
        'v_mean1': v_mean1,
        'sigmavr1': sigmavr1,
        'kinE1': kin_e1,
        'nptl_kine1': numptl_kine1,
        'kinE2': kin_e2,
        'nptl_kine2': numptl_kine2,
        # 'kinE3': kin_e3,
        # 'nptl_kine3': numptl_kine3,
        'kinE4': kin_e4,
        'nptl_kine4': numptl_kine4,
        'kinE5': kin_e5,
        'nptl_kine5': numptl_kine5,
        'kinE10': kin_e10,
        'nptl_kine10': numptl_kine10,
        'kinE0p2': kin_e0p2,
        'nptl_kine0p2': numptl_kine0p2,
        'kinErcore': kin_e_rcore,
        'nptl_kinercore': nptl_rcore,
        'kinE2rcore':kin_e_2rcore,
        'nptl_kine2rcore': nptl_2rcore,
        'kinE4rcore':kin_e_4rcore,
        'nptl_kine4rcore': nptl_4rcore,
        'mdm': mdm,
    }
    return result

def main():
    # my_directory = "/home1/08772/tg880714/"
    # simulation_directory = sys.argv[1]
    # output_directory = os.path.join(simulation_directory, 'analysis')
    # nbegin = int(sys.argv[2])
    # nend = int(sys.argv[3])

    # # Check if the output directory exists, create it if not
    # if not os.path.exists(output_directory):
    #     os.makedirs(output_directory)

    # snapshots_a = np.genfromtxt(
    #     simulation_directory + "/snapshot_scale-factors.txt",
    #     names="scalefactor",
    #     # delimiter=",",
    # ).view(np.recarray)

    a_array = snapshots_a.scalefactor[nbegin:nend+1]
    print('scalefactors = ', a_array)

    with Pool(processes=2) as pool:
        results = pool.map(get_data, a_array)

    # Sort the results by 'a' to ensure correct order
    results.sort(key=lambda x: x['a'])

    # Write outputs to files
    with open(output_directory + "/massevo.txt", "w") as o1, \
         open(output_directory + "/kinetic_energy.txt", "w") as o2, \
         open(output_directory + "/core_fit.txt", "w") as o5, \
         open(output_directory + "/densityevo_rc200plt.txt", "w") as o3, \
         open(output_directory + "/densityevo_rchalf.txt", "w") as o6, \
         open(output_directory + "/analyticdenfit.txt", "w") as o7:
        o1.write("# simulation_directory = {} \n# scale factor, virial mass [Msolar], virial radius [kpc]".format(simulation_directory))
        o2.write("# scale factor, tage, kinetic energy (sum v^2) within 1 kpc [(km/s)^2], number of particles within 1 kpc, ke2, nplt2, ke4, nptl4, ke5, nptl5, ke10, nptl10, ke0.2, nptl0.2, kercore, nptl rcore, ke2rcore, nptl 2rcore, ke4rcore, nptl 4rcore, dark matter particle mass [Msolar]")
        o3.write("# scale factor, tage, average density within rc = 200 pc [Msolar/kpc^3], core velocity dispersion/sqrt(3) [km/s], number of particles within rc, core radius (rc) [kpc], density in shell at rc, number of particles to calculate density in shell, mean velociy [km/s], radial velocity dispersion [km/s]")
        o5.write("# parameters from analytic model: r_0 characteristic radius for cored density profile [kpc], density of the core at inner most radius [Msolar]")
        # o5.write("# core radius defined as radius at half of central [kpc], density at core radius [Msolar]")
        o6.write("# scale factor, tage, average density within rc = radius where density falls to half central density [Msolar/kpc^3], core velocity dispersion/sqrt(3) [km/s], number of particles within rc, core radius (rc) [kpc], density in shell at rc, number of particles to calculate density in shell, mean velociy [km/s], radial velocity dispersion [km/s]")
        o7.write('# scale factor, tage, rho_0 [Msolar/kpc^3], r_0 [kpc], rcore [kpc], 1D velocity dispersion within rcore [km/s], reduced chi^2 of fit, core center of mass wrt host center x, y, z [kpc]')
        
    with open(output_directory + "/massevo.txt", "a") as o1, \
         open(output_directory + "/kinetic_energy.txt", "a") as o2, \
         open(output_directory + "/core_fit.txt", "a") as o5, \
         open(output_directory + "/densityevo_rc200plt.txt", "a") as o3, \
         open(output_directory + "/densityevo_rchalf.txt", "a") as o6, \
         open(output_directory + "/analyticdenfit.txt", "a") as o7:
        for res in results:
            a = res['a']
            tage = res['tage']
            mvir = res['mvir']
            rvir = res['rvir']
            # Write to massevo.txt
            o1.write("\n {} {} {} {}".format(a, tage, mvir, rvir))

            # Write to core_radius.txt
            rhalf = res['r_0']
            denhalf = res['den_0']
            # rhalf = res['rhalf']
            # denhalf = res['denhalf']
            o5.write("\n {} {} {} {}".format(a, tage, rhalf, denhalf))

            # Write to densityevo_rc0.2.txt
            rhoc = res['rhoc']
            vc = res['vc']
            numptl = res['numptl']
            rcore = res['rcore']
            rhoc_shell = res['rhoc_shell']
            nptl_shell = res['nptl_shell']
            v_mean = res['v_mean']
            sigmavr = res["sigmavr"]
            o3.write("\n {} {} {} {} {} {} {} {} {}".format(
                a, tage, rhoc, vc, numptl, rcore, rhoc_shell, nptl_shell, v_mean, sigmavr))

            # Write to densityevo_rchalf.txt
            rhoc1 = res['rhoc1']
            vc1 = res['vc1']
            nptl1 = res['nptl1']
            rcore1 = res['rcore1']
            rhoc_shell1 = res['rhoc_shell1']
            nptl_shell1 = res['nptl_shell1']
            v_mean1 = res['v_mean1']
            sigmavr1 = res["sigmavr1"]
            o6.write("\n {} {} {} {} {} {} {} {} {} {}".format(
                a, tage, rhoc1, vc1, nptl1, rcore1, rhoc_shell1, nptl_shell1, v_mean1, sigmavr1))
            
            # write to analytic den profile
            o7.write("\n {} {} {} {} {} {} {} {} {} {}".format(
                a, tage, res['den_0'], res['r_0'], res['r_core'], res['vdisp_core'],
                res['chi2'], res['core_cm_x'], res['core_cm_y'], 
                res['core_cm_z']
                ))
            
            o2.write("\n {} {} {} {} {} {} {} {} {} {} {} {} {} {} {}".format( # {} {} {} {} {} {}
                a, tage, 
                res['kinE1'], res['nptl_kine1'],
                res['kinE2'], res['nptl_kine2'],
                # res['kinE3'], res['nptl_kine3'],
                res['kinE4'], res['nptl_kine4'],
                res['kinE5'], res['nptl_kine5'],
                res['kinE10'], res['nptl_kine10'],
                res['kinE0p2'], res['nptl_kine0p2'],
                res['kinErcore'], res['nptl_kinercore'],
                res['kinE2rcore'], res['nptl_kine2rcore'],
                res['kinE4rcore'], res['nptl_kine4rcore'],
                res['mdm']
            ))

            # Write per-a file for hostdensityprofile_scale
            with open(output_directory + "/hostdensityprofile_scale" + str(a) + ".txt", "w") as o4:
                o4.write("# tage = {} \n# r [kpc], local density [kpc^3/Msolar], velocity dispersion [km/s], Vcirc [km/s], mean velocity [km/s], number of particles in bin".format(tage))
                r = res['r']
                den = res['den']
                veldisp = res['veldisp']
                vcirc = res['vcirc']
                vm = res['vm']
                nptl = res['nptl']
                for line in range(len(r)):
                    o4.write("\n {} {} {} {} {} {}".format(
                        r[line], den[line], veldisp[line], vcirc[line], vm[line], nptl[line]))
                o4.close()



if __name__ == "__main__":
    main()
