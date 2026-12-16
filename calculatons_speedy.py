## Import packages
import os, errno, sys # argparse, pickle
from typing import Union, Any, Literal
import numpy as np
from astropy import units as u
import utilities as ut
from scipy.interpolate import interp1d
from scipy.stats import binned_statistic
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import surface_density_animation_update as sfd_anim
import time
import gc
from scipy.optimize import curve_fit
sys.path.insert(1, '/home1/08772/tg880714/') # not sure about this

G = 4.301e-6  # (km/s)^2 kpc / M_solar

def calc_energy(pdata, r_lim=0.2):
    # returns the potential and kinetic energy of 
    ret = {}

    mdm = pdata['dark']['mass'][0]
    ret['pote_nonorm'] = np.sum(pdata['dark']['potential'] * mdm, dtype='float64')
    vel2 = pdata['dark']['velocity'][:,0]**2 + pdata['dark']['velocity'][:,1]**2 + pdata['dark']['velocity'][:,2]**2
    kin = np.sum(0.5 * mdm * vel2, dtype='float64')
    ret['kin_nocent'] = kin
    del vel2, kin  # Delete vel2 to save space

    # find host virial radius at this time
    # change this to use merger trees
    halo_prop = ut.particle.get_halo_properties(
        pdata,
        species=['dark'],
        virial_kind='vir',
        distance_limits=[0.1, 100],
        distance_bin_width=0.02,
        distance_log_scale=True,
        # host_index=0,
        center_position=None,
        return_single_array=True,
        verbose=True,
        )
    r200m = halo_prop['radius']
    r200m_mask = ((pdata['dark']['position.centered.total'] <= r200m + 0.01) & (pdata['dark']['position.centered.total'] > r200m - 0.01))
    pot_r200m = np.mean(pdata['dark']['potential'][r200m_mask] * mdm, dtype='float64')

    pote_normr200m = (pdata['dark']['potential'] * mdm) - pot_r200m

    del pot_r200m # delete unused space


    # if r_lim==None:
    tot_pote_normr200m = np.sum(pote_normr200m, dtype='float64') # 'potential' : potential (computed via all particles in the box) [km^2 / s^2]
    vel2_cent = pdata['dark']['velocity.centered.total'] # [:,0]**2 + pdata['dark'].prop('host.velocity')[:,1]**2 + pdata['dark'].prop('host.velocity')[:,2]**2
    kin_cent = np.sum(0.5 * mdm * vel2_cent, dtype='float64')
    # return(pot, kin)
    ret['pot_e_normr200m'] = tot_pote_normr200m
    ret['kin_cent'] = kin_cent

    del tot_pote_normr200m, kin_cent, vel2_cent
    

    # only look at particles within some distance to host
    rvir_mask = (pdata['dark']['position.centered.total'] <= r200m)
    potrvirmask = np.sum(pote_normr200m[rvir_mask], dtype='float64')
    vel2rvirmask = pdata['dark']['velocity.centered.total'][rvir_mask] # pdata['dark'].prop('host.velocity')[:,0][rvir_mask]**2 + pdata['dark'].prop('host.velocity')[:,1][rvir_mask]**2 + pdata['dark'].prop('host.velocity')[:,2][rvir_mask]**2
    kinrvirmask = np.sum(0.5 * mdm * vel2rvirmask, dtype='float64')
    # ret.append(potrmask, kinrmask)
    ret['pot_e_rvir'] = potrvirmask
    ret['kin_rvir'] = kinrvirmask

    del potrvirmask, kinrvirmask, vel2rvirmask

    r_mask = (pdata['dark']['position.centered.total'] <= r_lim)
    potrmask = np.sum(pote_normr200m[r_mask], dtype='float64')
    vel2rmask = pdata['dark']['velocity.centered.total'][r_mask] # pdata['dark'].prop('host.velocity')[:,0][r_mask]**2 + pdata['dark'].prop('host.velocity')[:,1][r_mask]**2 + pdata['dark'].prop('host.velocity')[:,2][r_mask]**2
    kinrmask = np.sum(0.5 * mdm * vel2rmask, dtype='float64')

    ret['pot_e_rlim'] = potrmask
    ret['kin_rlim'] = kinrmask

    del mdm, pote_normr200m, rvir_mask, r_mask, potrmask, vel2rmask, kinrmask
    gc.collect() # free up space

    return(ret)
    
def central_density(pdata, rc, mask='radius'): # input scalefactor and core radius in kpc

    """
        Computes the central density and velocity dispersion of dark matter particles within a defined core region.

        Parameters:
        - pdata: Particle data from gizmo analysis, centered
        - rc: Core radius [kpc] or number of particles for defining the core
        - mask: Defines how the core is selected ('radius' for using rc as a radius, 'ptlnumber' for using rc as a particle count)

        Returns:
        - rhoc: Density of dark matter particles within the core [Msun/kpc^3]
        - vc: Velocity dispersion of particles in the core [km/s]
        - nptl: Number of particles in the core
        - rcore: Effective core radius used in the calculation [kpc]
        - rhoc_shell: Density of dark matter particles in the radial shell [Msun/kpc^3]
        - nptl_shell: Number of particles in the radial shell
        - v_mean: Mean velocity magnitude of particles in the core [km/s]
    """

    if mask=='radius': # If using radius as the mask criterion
        if rc > 200: # Ensure the radius is within a reasonable range (less than 200 kpc)
            print(rc)
            raise ValueError('radius should be input in kpc and should be less than 200 kpc')
        else:
            rcore = rc # Set the core radius

    elif mask=='ptlnumber': # If using particle number as the mask criterion
        if rc < 10: # Ensure there are enough particles in the core
            raise ValueError('core should consist of more than 10 particles')
        else:
            # # Find the radius corresponding to the rc-th closest particle
            rcore = sorted(pdata['dark']['position.centered.total'])[rc]
    else:
        raise NameError('define mask to be radius or ptlnumber.') # Raise an error for an invalid mask type
        
    print('host position: ', pdata.host['position']) # Print host position for reference
    
    # Create a mask to select particles within the core radius
    r_mask = (pdata['dark']['position.centered.total'] <= rcore)
    
    # Create a shell mask to select particles in a thin shell around the core radius
    r_mask_shell = ((pdata['dark']['position.centered.total'] <= rcore + (rcore/20)) & (pdata['dark']['position.centered.total'] > rcore - (rcore/20)))
    
    # Count the number of particles in the core
    nptl = len(pdata['dark']['mass'][r_mask])
    
    # Compute the core density using mass within the core volume
    rhoc = np.sum(pdata['dark']['mass'][r_mask], dtype='float64') / (
                4 / 3 * np.pi * (rcore ** 3)
            )
    
    # Compute the density within the shell surrounding the core
    rhoc_shell = np.sum(pdata['dark']['mass'][r_mask_shell], dtype='float64') / (
                4 / 3 * np.pi * (((rcore + (rcore/20)) ** 3) - ((rcore - (rcore/20)) ** 3))
            )
    
    # Count the number of particles in the shell
    nptl_shell = len(pdata['dark']['mass'][r_mask_shell])

     # Compute the velocity dispersion of particles in the core (divided by sqrt(3) for isotropic motion)
    vc = np.sqrt(
                np.mean(
                    (pdata['dark']['velocity.centered'][:,0][r_mask] - np.mean(pdata['dark']['velocity.centered'][:,0][r_mask])) ** 2
                )
                + np.mean(
                    (pdata['dark']['velocity.centered'][:,1][r_mask] - np.mean(pdata['dark']['velocity.centered'][:,1][r_mask])) ** 2
                )
                + np.mean(
                    (pdata['dark']['velocity.centered'][:,2][r_mask] - np.mean(pdata['dark']['velocity.centered'][:,2][r_mask])) ** 2
                )
            ) / np.sqrt(3)
    
    # Compute the radial velocity for radial velocity dispersion
    vr = np.sqrt(pdata['dark']['velocity.centered'][:,0][r_mask]**2 + pdata['dark']['velocity.centered'][:,1][r_mask]**2 + pdata['dark']['velocity.centered'][:,2][r_mask]**2)
    sigmavr = np.mean( (vr - np.mean(vr))**2 )

    # Compute the mean velocity magnitude of particles in the core
    v_mean = np.sqrt( 
            (np.mean(pdata['dark']['velocity.centered'][:,0][r_mask])) **2 +
            (np.mean(pdata['dark']['velocity.centered'][:,1][r_mask])) **2 +
            (np.mean(pdata['dark']['velocity.centered'][:,2][r_mask])) **2
        )

    # Return core density, velocity dispersion, number of particles, core radius, shell density, shell particle count, and mean velocity
    return(rhoc, vc, nptl, rcore, rhoc_shell, nptl_shell, v_mean, sigmavr)

def density_profile(pdata, r):
    # start = time.time()
    # print(start)
    """
    Calculate density profile, velocity dispersion, circular velocity, mean velocity, and particle count.
    Assume all particles have the same mass.

    Parameters:
    - pdata: dict
        Dictionary containing particle data, including mass, distance, and velocity.
    - r: array_like
        Array of radial bins.
    
    Returns:
    - density_local: array_like
        Array of local density values within each radial bin.
    - velocity_dispersion: array_like
        Array of velocity dispersion values within each radial bin.
    - v_circ: array_like
        Array of circular velocities at each radial bin.
    - v_mean_array: array_like
        Array of mean velocities within each radial bin.
    - n_array: array_like
        Array of particle counts within each radial bin.
    """

    # Define radial binning scheme that includes 0 to catch all particles
    bins = np.insert(r, 0, 0)

    # Define a mask and cut all particles outside the radius of max(r)
    rmask = pdata['dark']['position.centered.total'] <= r[-1]
    distances = pdata['dark']['position.centered.total'][rmask].astype(np.float32)
    vel_x = pdata['dark']['velocity.centered'][:,0][rmask].astype(np.float32)
    vel_y = pdata['dark']['velocity.centered'][:,1][rmask].astype(np.float32)
    vel_z = pdata['dark']['velocity.centered'][:,2][rmask].astype(np.float32)
    ptlmass = pdata['dark']['mass'][rmask].astype(np.float32)
    # print(time.time())


    # Calculate the volumes of the spherical shells within each bin
    V_shells = 4/3 * np.pi * (bins[1:]**3 - bins[:-1]**3)

    # Histogram the particle positions into the radial bins and compute the sum of masses within each bin
    mass, _ = np.histogram(distances, bins=bins, weights=ptlmass)
    nptl, _ = np.histogram(distances, bins=bins)

    # Normalize the density by the volumes of the shells to obtain the number density
    den = mass / V_shells

    # Calculate the circular velocity
    mass_cumulative = np.cumsum(mass)
    vcirc = np.sqrt(G * mass_cumulative / bins[1:])
    # print(time.time())

    # Histogram the particle positions into the radial bins and compute the velocity dispersion within each bin
    v_mean_x, _, v_bin_ind = binned_statistic(distances, vel_x, statistic='mean', bins=bins, range=(0, r[-1]))
    # print(len(vel_x),  len(v_mean_x), len(v_bin_ind), max(v_bin_ind))
    vx = (vel_x - v_mean_x[v_bin_ind-1])**2
    v_disp_x, _, _ = binned_statistic(distances, vx, statistic='mean', bins=bins, range=(0, r[-1]))
    del vx # delete big data arrays
    gc.collect() # free up space

    v_mean_y, _, v_bin_ind1 = binned_statistic(distances, vel_y, statistic='mean', bins=bins)
    vy = (vel_y - v_mean_y[v_bin_ind-1])**2
    v_disp_y, _, _ = binned_statistic(distances, vy, statistic='mean', bins=bins)
    del vy # delete big data arrays
    gc.collect() # free up space

    v_mean_z, _, v_bin_ind2 = binned_statistic(distances, vel_z, statistic='mean', bins=bins)
    vz = (vel_z - v_mean_z[v_bin_ind-1])**2
    v_disp_z, _, _ = binned_statistic(distances, vz, statistic='mean', bins=bins)
    del vz # delete big data arrays
    gc.collect() # free up space

    if not np.array_equal(v_bin_ind, v_bin_ind1) or not np.array_equal(v_bin_ind, v_bin_ind2):
        raise ValueError("binned statistics is not givng correct binning.")
    
    veldisp = np.sqrt(v_disp_x + v_disp_y + v_disp_z)
    vmean = np.sqrt(v_mean_x**2 + v_mean_y**2 + v_mean_z**2)
    
    # end = time.time()
    # print(end - start)
    del distances, vel_x, vel_y, vel_z, ptlmass, v_disp_x, v_disp_y, v_disp_z # delete big data arrays
    gc.collect() # free up space

    return (
        den,
        veldisp,
        vcirc,
        vmean,
        nptl
    )

def dynamical_time(rho0):
    # rho0: central density [Msolar/kpc^3]
    td = 1 / np.sqrt(4 * np.pi * G * (rho0 * u.Msun / u.kpc**3))
    td = td.to(u.s)
    # print(td)
    return td

def scattering_time(rho0, v0, sigma_m):
    # rho0: central density [Msolar/kpc^3]
    # v0: 1D velocity dispersion of core [km/s]
    ts = 1 / ((rho0 * u.Msun / u.kpc**3) * (sigma_m * u.cm**2 / u.g) * (v0 * u.km / u.s))
    ts = ts.to(u.s)
    # print(ts)
    return ts

def ratio(rho0, v0, sigma_m): 
    # if this is close to or greater than 1, we are not in long mean free path
    # ratio = kappa_lmfp / kappa_smfp
    #
    # rho0: central density [Msolar/kpc^3]
    # v0: 1D velocity dispersion of core [km/s]
    
    k = (dynamical_time(rho0) / scattering_time(rho0, v0, sigma_m))**2
    # print(k)
    # k*= (1.989e33)**2 / (3.086e21)**4 # to get units right: cm to kpc and then g to Msolar
    return k

def mass(pdata: dict, radius_kind: Union[str, Literal['virial']] = 'virial', r: float = 50) -> tuple[float, float]:

    if radius_kind=='virial':
        halo_prop = ut.particle.get_halo_properties( # ok but what does this do? Do I need to change it to not center wrong?
            pdata,
            species=['dark'],
            virial_kind='vir',
            distance_limits=[0.1, 100],
            distance_bin_width=0.02,
            distance_log_scale=True,
            host_index=0,
            center_position=None,
            return_single_array=True,
            verbose=True,
            )

        m200m = halo_prop.get('mass', 0)
        r200m = halo_prop.get('radius', 0)
        
        # try: 
        #     m200m = halo_prop['mass']
        #     r200m = halo_prop['radius']
        # except:
        #     m200m = 0
        #     r200m = 0

        return m200m, r200m
    
    else:
        mmask = (pdata['dark']['position.centered.total'] <= r)
        mcum = sum(pdata['dark']['mass'][mmask])
        
        return mcum, r

def core_radius(densitylocal, r, num_points: int =1000):
    """
    Calculate the core radius based on particle data and local density.

    Parameters:
    - pdata: dictionary
        Dictionary of particles from: pdata = gizmo.io.Read.read_snapshots(["star", "dark"], "scalefactor", a, simulation_directory)
    - densitylocal: array_like
        Array of density values within a spherical shell at different radii from the center.
    - num_points: int, optional
        Number of points for log-spaced distances used in smoothing. Default is 1000.

    Returns:
    - core_radius: float
        The radius at which the local density is half the density at the innermost radius.
    """
    
    # r = 10 ** np.arange(-1.3, 1, 0.06)
    # densitylocal = densityprofile(pdata, r)
    
    # distances of particles from the origin (center)
    # distances = pdata['dark'].prop('host.distance.total')
   
    # Create log-spaced distances for smoothing
    log_distances = np.logspace(np.log10(min(r)), np.log10(max(r)), num=num_points)
    
    # Smooth the density using interpolation in logspace
    smoothed_density = interp1d(r, densitylocal, kind='cubic')(log_distances)

    # Find the density at the innermost radius (smallest distance)
    ind = 0
    inner_density = smoothed_density[ind]  # Density at the smallest log-distance
    while inner_density == 0:
        ind += 1
        inner_density = smoothed_density[ind]

    # Find the radius at which density is half the inner density
    half_density = inner_density / 2
    core_radius = interp1d(smoothed_density, log_distances)(half_density)

    return(core_radius, half_density)

def surf_den(pdata, sim_dir, a, out_dir):
    z = 1/a - 1
    snapind = pdata.snapshot['index']
    fig = plt.figure(figsize=(5,5))#, constrained_layout=True)
    ax = fig.add_axes([0,0,1,1])
    ax.set_facecolor('k')
    # ax.plot(host_props['position'][:,0],host_props['position'][:,1], 'r*')

    cax = ax.inset_axes((0.3, 0.075, 0.67, 0.025)) 

    npixel = 2048
        
    mobj = sfd_anim.generate_image(sim_dir, a, fig, ax, cax, parttype='dark', rotation=True, rsmooth=None, npixel = npixel, 
                   field_of_view = 1000., xlims=None, ylims=None, faceon=True, scaleref=[4.8,None,9.2],
                   anchorsize=100., title=f'z = {np.round(z,2)}', pdata=pdata, usemycenter=True, log=True)
    
    # Plot the "x" at the center
    # x_center = np.mean(ax.get_xlim())
    # y_center = np.mean(ax.get_ylim())
    # ax.plot(x_center, y_center, '.', color='black', markersize=2, zorder=1000)
    # if not os.path.exists(out_dir + f'/animation/'):
    #     os.makedirs(out_dir + f'/animation/')
    os.makedirs(out_dir + f'/animation_big/', exist_ok=True)
    # plt.savefig(out_dir + f'/animation/z_{np.round(z,2)}.png',dpi=150)
    fig.savefig(out_dir + f'/animation_big/snapshot_{int(snapind):02d}.png',dpi=150) # snapshot

    del mobj

    fig1 = plt.figure(figsize=(5,5))#, constrained_layout=True)
    ax1 = fig1.add_axes([0,0,1,1])
    ax1.set_facecolor('k')
    # ax.plot(host_props['position'][:,0],host_props['position'][:,1], 'r*')

    cax1 = ax1.inset_axes((0.3, 0.075, 0.67, 0.025)) 

    npixel = 2048

    mobj1 = sfd_anim.generate_image(sim_dir, a, fig1, ax1, cax1, parttype='dark', rotation=True, rsmooth=None, npixel = npixel, 
                   field_of_view = 100., xlims=None, ylims=None, faceon=True, scaleref=[4.8,None,9.2],
                   anchorsize=10., title=f'z = {np.round(z,2)}', pdata=pdata, usemycenter=True, log=True)
    
    # Plot the "x" at the center
    # x_center = np.mean(ax.get_xlim())
    # y_center = np.mean(ax.get_ylim())
    # ax.plot(x_center, y_center, '.', color='black', markersize=2, zorder=1000)
    # if not os.path.exists(out_dir + f'/animation/'):
    #     os.makedirs(out_dir + f'/animation/')
    os.makedirs(out_dir + f'/animation/', exist_ok=True)
    # plt.savefig(out_dir + f'/animation/z_{np.round(z,2)}.png',dpi=150)
    fig1.savefig(out_dir + f'/animation/snapshot_{int(snapind):02d}.png',dpi=150) # snapshot

    del mobj1

def find_core_den(pdata, a, rvir, outdir, simbase): # input scalefactor and core radius in kpc

    """
        Finds the core center of mass using 0.6% of particles within Rvir that have highest local DM density. 
        Fits analytic profile to inner density profile.

        Parameters:
        - pdata: Particle data from gizmo analysis, centered
        - a: scale factor of pdata
        - rvir: Virial radius [kpc physical]
        - out_dir: director path to output plots

        Returns:
        - rho_core_fit [Msolar/kpc^3]: density of the isothermal core of teh analytic model fit to the sim 
        - r0_fit [kpc]: characteristic radius where slope of density profile transitions from constant to -3.
        - r_core_fit [kpc]: core radius defined as radius where density falls to half of core density.
        - reduced chi squared parameter of the fit
        - cm [kpc]: 3D vector of the center of mass of the core with respect to the host halo center
    """
    snapind = pdata.snapshot['index'] # snapshot index
    tage = pdata.snapshot['time'] # age of universe [Gyr]
    z = 1/a -1 # redshift

    # find number of ptls within Rvir
    rvir_mask = (pdata['dark']['position.centered.total'] <= rvir)
    numptl_rvir = len(pdata['dark']['mass'][rvir_mask])
    print('number of particles in rvir: ', numptl_rvir)
    assert numptl_rvir > 1000 # make sure I am centering correct ## change back to 1000


    # Create a mask to select particles within rvir/10. This just makes sure we are looking at the host halo, and not any of its dense subhalos
    r_mask = (pdata['dark']['position.centered.total'] <= rvir/5)

    # look at 0.6% of particles with smallest AGS-KernelRadius, which corresponds to largest local DM density
    npart_cent = int(np.floor(numptl_rvir * 0.006667)) #0.006667
    print('number of particles in the center: ', npart_cent)
    if npart_cent < 100:
        if len(pdata['dark']['AGS-KernelRadius'][r_mask]) < 100:
            npart_cent = len(pdata['dark']['AGS-KernelRadius'][r_mask]) - 1
        else:
            npart_cent = 100
    # assert npart_cent >= 100
    cent_indices = np.argpartition(pdata['dark']['AGS-KernelRadius'][r_mask], npart_cent)[:npart_cent]
    # cent_indices = np.argpartition(pdata['dark']['LocalDMDensity'][r_mask], npart_cent)[npart_cent:]

    # Calculate the center of mass
    cmx=np.sum(pdata['dark']['position.centered'][:,0][r_mask][cent_indices])/(npart_cent)
    cmy=np.sum(pdata['dark']['position.centered'][:,1][r_mask][cent_indices])/(npart_cent)
    cmz=np.sum(pdata['dark']['position.centered'][:,2][r_mask][cent_indices])/(npart_cent)
    cm=[cmx,cmy,cmz]
    print('center of mass: ', cm, cm[0], 'kpc')


    # center particles around center of mass
    pos_corecentered = pdata['dark']['position.centered'] - cm
    pos_centered_total = np.linalg.norm(pos_corecentered, axis=1)

    def calc_central_den(pos_centered_total, centermask=False):
        # get 200 particles closest to the center of mass
        core0_indices = np.argpartition(pos_centered_total, 200)[:200]
        rcore0 = np.max(pos_centered_total[core0_indices])

        # estimate core density from 200 central particles as rho_core
        rho_core = np.sum(pdata['dark']['mass'][core0_indices], dtype='float64') / (
                    4 / 3 * np.pi * (rcore0 ** 3)
                )

        # make 100 log spaced bins
        r_bins = np.logspace(np.log10(rcore0), np.log10(rvir), num=100) ## change num back to 100
        r_val = (r_bins[1:] + r_bins[:-1]) / 2

        # Calculate the volumes of the spherical shells within each bin
        V_shells = 4/3 * np.pi * (r_bins[1:]**3 - r_bins[:-1]**3)

        # Histogram the particle positions into the radial bins and compute the sum of masses within each bin. divide by the volume of shells to get the density within each bin
        if centermask is not False:
            print(len(pos_centered_total), len(pdata['dark']['mass'][centermask]))
            mass, _ = np.histogram(pos_centered_total, bins=r_bins, weights=pdata['dark']['mass'][centermask])
        else:
            mass, _ = np.histogram(pos_centered_total, bins=r_bins, weights=pdata['dark']['mass'])
        nptl, _ = np.histogram(pos_centered_total, bins=r_bins)
        # print('number if particles in each bin: ', nptl)
        # print("r bins:", r_bins)
        # print("nptl:", nptl)
        assert np.all(nptl != 0), "Radial bin contains zero particles"
        den = mass / V_shells
        sigma_den0 = 2 / np.sqrt(nptl) * den

        # find where density drops to 1/5 rho core
        rho_outter = rho_core / 5
        ind_outter = np.where(den >= rho_outter)[0][-1]  # get the last data point where the density is larger than the threshhold
        print('outter indice: ', ind_outter)
        assert ind_outter > 10 ##uncomment this
        # r_outter = r_bins[ind_outter]

        # fit analytic profile to halo density out to the radius where density drops to rho_core/5 to acquire official rho_core and r0
        fitpar, pcov = curve_fit(fit_func, r_val[:ind_outter], den[:ind_outter],bounds=([1*10**6,0.01],[10**12,50.0]),method='trf',sigma=sigma_den0[:ind_outter],absolute_sigma= True)
        rho_core_fit = fitpar[0]
        print('rho core: ', rho_core_fit)
        r0_fit = fitpar[1]
        print('r0 :', r0_fit)

        # Compute chi-square
        residuals = den[:ind_outter] - fit_func(r_val[:ind_outter], *fitpar)
        chi2 = np.sum((residuals / sigma_den0[:ind_outter]) ** 2)
        dof = len(den[:ind_outter]) - len(fitpar)  # Degrees of freedom
        chi2_red = chi2 / dof
        # print(f"Reduced chi-square: {chi2_red}")

        # calculate core radius r_core as radius where density drops to rho_core/2
        r_core_ind = np.where(den >= rho_core_fit/2)[0][-1]
        r_core = r_val[r_core_ind]
        r_core_fit = r0_fit * np.sqrt(2**(2/3) - 1)
        print('core radii: ', r_core, r_core_fit)

        return r_core_fit, rho_core_fit, r_val, den, ind_outter, r0_fit, chi2_red

    r_core_fit_DMden, rho_core_fit_DMden, r_val_DMden, den_DMden, ind_outter_DMden, r0_fit_DMden, chi2_red_DMden = calc_central_den(pos_centered_total)
    r_core_fit_MT, rho_core_fit_MT, r_val_MT, den_MT, ind_outter_MT, r0_fit_MT, chi2_red_MT = calc_central_den(pdata['dark']['position.centered.total'])

    # if snapind == 14 and outdir == '/home1/08772/tg880714/plots/data/dwarfs_paper1/m10q_r250_S70_DMO_k0p0005_eta0p0005':
    #     print(snapind, outdir)
    #     centermask = pdata['dark']['position.centered.total'] > (r_core_fit_MT*5)
    #     print('centermask:', centermask)
    #     print(len(pdata['dark']['position.centered.total'][centermask]))

    #     # Create a mask to select particles within rvir/10. This just makes sure we are looking at the host halo, and not any of its dense subhalos
    #     r_mask = (pdata['dark']['position.centered.total'][centermask] <= rvir/5)

    #     # look at 0.6% of particles with smallest AGS-KernelRadius, which corresponds to largest local DM density
    #     npart_cent = int(np.floor(numptl_rvir * 0.006667)) #0.006667
    #     print('number of particles in the center: ', npart_cent)
    #     if npart_cent < 100:
    #         if len(pdata['dark']['AGS-KernelRadius'][centermask][r_mask]) < 100:
    #             npart_cent = len(pdata['dark']['AGS-KernelRadius'][centermask][r_mask]) - 1
    #         else:
    #             npart_cent = 100
    #     # assert npart_cent >= 100
    #     print(len(pdata['dark']['AGS-KernelRadius'][centermask][r_mask]), npart_cent)
    #     cent_indices = np.argpartition(pdata['dark']['AGS-KernelRadius'][centermask][r_mask], npart_cent)[:npart_cent]
    #     # cent_indices = np.argpartition(pdata['dark']['LocalDMDensity'][r_mask], npart_cent)[npart_cent:]

    #     # Calculate the center of mass
    #     cmx=np.sum(pdata['dark']['position.centered'][:,0][centermask][r_mask][cent_indices])/(npart_cent)
    #     cmy=np.sum(pdata['dark']['position.centered'][:,1][centermask][r_mask][cent_indices])/(npart_cent)
    #     cmz=np.sum(pdata['dark']['position.centered'][:,2][centermask][r_mask][cent_indices])/(npart_cent)
    #     cm=[cmx,cmy,cmz]
    #     # print('center of mass: ', cm, cm[0], 'kpc')


    #     # center particles around center of mass
    #     pos_corecentered = pdata['dark']['position.centered'] - cm
    #     pos_centered_total = np.linalg.norm(pos_corecentered, axis=1)
    
    #     r_core_fit, rho_core_fit, r_val, den, ind_outter, r0_fit, chi2_red = calc_central_den(pdata['dark']['position.centered.total'][centermask], centermask=centermask)

    # else:
    centermask = np.ones(len(pdata['dark']['position.centered'][:,0]), dtype=bool)
    if rho_core_fit_MT > rho_core_fit_DMden:
        print('Using Merger Tree Center!!')
        r_core_fit, rho_core_fit, r_val, den, ind_outter, r0_fit, chi2_red = r_core_fit_MT, rho_core_fit_MT, r_val_MT, den_MT, ind_outter_MT, r0_fit_MT, chi2_red_MT
        cmx = 0
        cmy = 0
        cmz = 0
        cm=[cmx,cmy,cmz]
    else:
        r_core_fit, rho_core_fit, r_val, den, ind_outter, r0_fit, chi2_red = r_core_fit_DMden, rho_core_fit_DMden, r_val_DMden, den_DMden, ind_outter_DMden, r0_fit_DMden, chi2_red_DMden
    # make a mask for particles in the core
    core_mask = pos_centered_total <= r_core_fit

    # assert np.isclose(r_core, r_core_fit, rtol=1e-1)

    #calculate the core 1D velocity dispersion
    # Compute the velocity dispersion of particles in the core (divided by sqrt(3) for isotropic motion)
    vdispc = np.sqrt(
                np.mean(
                    (pdata['dark']['velocity.centered'][:,0][core_mask] - np.mean(pdata['dark']['velocity.centered'][:,0][core_mask])) ** 2
                )
                + np.mean(
                    (pdata['dark']['velocity.centered'][:,1][core_mask] - np.mean(pdata['dark']['velocity.centered'][:,1][core_mask])) ** 2
                )
                + np.mean(
                    (pdata['dark']['velocity.centered'][:,2][core_mask] - np.mean(pdata['dark']['velocity.centered'][:,2][core_mask])) ** 2
                )
            ) / np.sqrt(3)

    # plot density profile
    fig, axs = plt.subplots(1, 1, figsize=(5, 5)) 

    axs.plot(r_val, den, label='local density', color='r')
    axs.plot(r_val[:ind_outter], fit_func(r_val[:ind_outter], rho_core_fit, r0_fit), label='fit', color='b')

    # axs.axvline(r_core, ls='--', color='r', label='core radius')
    axs.axvline(r_core_fit, ls='--', color='b', label='fit core radius')

    axs.text(0.95, 0.7, f'Reduced $\chi^2$ = {chi2_red:.2f}\nz={z:.2f}\nT={tage:.2f} Gyr', transform=axs.transAxes, 
        verticalalignment='top', horizontalalignment='right', fontsize=14)
    # axs.text(0.95, 0.95, f'T={tage:.2f} Gyr', transform=axs.transAxes, 
    #     verticalalignment='top', horizontalalignment='right', fontsize=20)

    axs.set_xlabel('r (kpc)')
    axs.set_ylabel(r'Density (M$_{\odot}$/kpc$^3$)')
    axs.set_xscale('log')
    axs.set_yscale('log')
    axs.set_ylim(1e6, 1e10)
    axs.set_xlim()
    axs.set_title(simbase)
    axs.legend(fontsize=14 )

    # figdir = os.path.join(outdir, "densityfit")
    os.makedirs(outdir + "/densityfit", exist_ok=True)
    fig.savefig(outdir + f'/densityfit/snapshot_{int(snapind):02d}.png',dpi=150) # snapshot
    plt.close() 

    # make and save fig to check centering 
    fig, ax = plt.subplots(1, 2, figsize=(22, 10)) 
    ax[0].scatter(pdata['dark']['position.centered'][:,0][centermask][r_mask][cent_indices], pdata['dark']['position.centered'][:,1][centermask][r_mask][cent_indices], marker='.', color='k')
    ax[0].plot(cmx,cmy, 'x', color='r', ms=20, label='Core COM')
    ax[0].plot(0,0, '*', color='g', ms=20, label='MTree center')
    ax[0].add_patch(plt.Circle((cmx,cmy), r_core_fit, fill=False, color='b', linestyle='--',linewidth=2, label='rcore'))
    ax[0].set_xlabel('X (kpc)')
    ax[0].set_ylabel('Y (kpc)')
    ax[0].legend(loc='lower left')

    ax[1].scatter(pdata['dark']['position.centered'][:,0][centermask][r_mask][cent_indices], pdata['dark']['position.centered'][:,2][centermask][r_mask][cent_indices], marker='.', color='k')
    ax[1].plot(cmx,cmz, 'x', color='r', ms=20, label='Core COM')
    ax[1].plot(0,0, '*', color='g', ms=20, label='MTree center')
    ax[1].add_patch(plt.Circle((cmx,cmz), r_core_fit, fill=False, color='b', linestyle='--',linewidth=2, label='rcore'))
    ax[1].set_xlabel('X (kpc)')
    ax[1].set_ylabel('Z (kpc)')
    os.makedirs(outdir + "/corecenterring_centr5", exist_ok=True)
    fig.savefig(outdir + f'/corecenterring_centr5/snapshot_{int(snapind):02d}.png',dpi=150) # snapshot
    plt.close() 

    return rho_core_fit, r0_fit, r_core_fit, vdispc, chi2_red, cm[0], cm[1], cm[2]


def fit_func(r,rho0,r0):
    """ Core profile used for fitting the halo's central regions to determine the central density. """
    return rho0/(1+(r/r0)**2)**(3/2)


def get_kin_e(pdata, r, bin=False, dr=0):
    # redshift = pdata.snapshot['redshift']
    # a = 1/(1+redshift)
    # tage = pdata.snapshot['time']
    print("calculating kinetic energy...")
    if bin==False:
        core_mask = pdata['dark']['position.centered.total'] <= r # get particles within some radius
    else:
        print(r+dr)
        core_mask = (pdata['dark']['position.centered.total'] <= r+dr) & (pdata['dark']['position.centered.total'] >= r-dr) # get particles within some radius

    kinetic_energy = np.sum( (pdata['dark']['velocity.centered.total'][core_mask])**2 ) # 0.5 * pdata['dark']['mass'][core_mask] *
    N = len(pdata['dark']['mass'][core_mask])
    mdm = np.unique(pdata['dark']['mass'])[0]

    return kinetic_energy, N, mdm

def energy_hist(pdata, sim_dir, a, r_core, out_dir):

    # Define a mask and cut all particles outside the radius of max(r)
    rmask = (pdata['dark']['position.centered.total'] <= 10) & (np.abs(pdata['dark']['velocity.centered'][:,2]) <= 5)
    distances = pdata['dark']['position.centered'][rmask]
    # vel_x = pdata['dark']['velocity.centered'][:,0][rmask].astype(np.float32)
    # vel_y = pdata['dark']['velocity.centered'][:,1][rmask].astype(np.float32)
    # vel_z = pdata['dark']['velocity.centered'][:,2][rmask].astype(np.float32)
    print('sqaring', len(pdata['dark']['velocity.centered.total'][rmask]))
    kinE = (pdata['dark']['velocity.centered.total'][rmask])**2
    print('done squaring:)')
    # ptlmass = pdata['dark']['mass'][rmask].astype(np.float32)

    # histmap,_,_ = np.histogram2d(distances[:,0],distances[:,1],
    #         # bins=bins, 
    #         weights=kinE)

    z = 1/a - 1
    snapind = pdata.snapshot['index']

    figE = plt.figure(figsize=(5,5))#, constrained_layout=True)
    axE = figE.add_axes([0,0,1,1])
    axE.set_facecolor('k')
    # ax.plot(host_props['position'][:,0],host_props['position'][:,1], 'r*')

    caxE = axE.inset_axes((0.3, 0.075, 0.67, 0.025)) 

    npixel = 2048
    fov = 20.

    print('starting mobj')
    mobjE = sfd_anim.generate_image(sim_dir, a, figE, axE, caxE, parttype='dark', rotation=True, rsmooth=None, npixel = npixel, 
                   field_of_view = fov, xlims=None, ylims=None, faceon=True, scaleref=[0, None, 4500], #  [4.8,None,9.2] [0, None, 4500]
                   anchorsize=1., title=f'z = {np.round(z,2)}', pdata=pdata, usemycenter=True, part_weights=kinE, x=distances, log=False)
    print('finished mobj:)')
    # Plot the "x" at the center
    x_center = np.mean(axE.get_xlim())
    y_center = np.mean(axE.get_ylim())
    # ax.plot(x_center, y_center, '.', color='black', markersize=2, zorder=1000)

    # Create and add the white dashed circle
    r = r_core/(fov/npixel)
    circle = Circle((x_center, y_center), r, edgecolor='white', facecolor='none', linestyle=':', linewidth=1)
    axE.add_patch(circle)

    # circle6 = Circle((x_center, y_center), 6/(fov/npixel)*0.5, edgecolor='white', facecolor='none', linestyle='-', linewidth=1)
    # ax.add_patch(circle6)
    # ax.text(0,ax.get_ylim()[1], f"rcore = {r_core:.2f}")

    # if not os.path.exists(out_dir + f'/animation/'):
    #     os.makedirs(out_dir + f'/animation/')
    os.makedirs(out_dir + f'/KinE_animation_notlog/', exist_ok=True)
    # print(out_dir + f'/KinE_animation/')
    # plt.savefig(out_dir + f'/animation/z_{np.round(z,2)}.png',dpi=150)
    figE.savefig(out_dir + f'/KinE_animation_notlog/snapshot_{int(snapind):02d}.png',dpi=150) # snapshot

    del mobjE




# def getcore(pdata, memberid, rc):
#     """
#     Gets the positions and velocity dispersion of particles currently in the core, and previously in the core.

#     Parameters:
#     - pdata: particle data from gizmo analysis, centered manually
#     - memberid: empty list for particle ids to be added to
#     - rc: core radius [kpc]

#     Returns:
#     - corepos: nx3 numpy array of the position of each particle currently and previously in the core [kpc]
#     - corepos_a: positions of particles currently in the core [kpc]
#     - vdisp: velocity dispersion of particles currently in the core [km/s]
#     - nptlcore: number of particles currently in the core
#     - redshift: redshift at this snapshot
#     - tage: Age of the universe at this snapshot [Gyr]
#     """

#     core_mask = pdata['dark']['position.centered.total'] <= rc # get particles in core
#     core_id = pdata['dark']['id'][core_mask] # get ids of particles in core
#     nptlcore = len(core_id)
#     # print('core id: ', type(core_id), core_id)
#     memberid.extend(core_id.tolist()) # Converts the array to a list and add to list of particles in core from previous times
#     membermask = np.isin(pdata['dark']['id'], memberid) # make a mask that selects all precious core members

#     corepos_a = pdata['dark']['position.centered'][core_mask]
#     corepos = pdata['dark']['position.centered'][membermask] # get positions of partlces that were ever in core
#     # print("corepos = ", corepos)
    
#     core_vel = pdata['dark']['velocity.centered'][core_mask] # get velocities of particles that are currently in core

#     # calculate velocity dispersion of particles currently in core
#     vx = core_vel[:,0]
#     vxmean = np.mean(vx)
#     vxdisp = np.mean((vx - vxmean)**2) 

#     vy = core_vel[:,1]
#     vymean = np.mean(vy)
#     vydisp = np.mean((vy - vymean)**2)

#     vz = core_vel[:,2]
#     vzmean = np.mean(vz)
#     vzdisp = np.mean((vz - vzmean)**2)

#     vdisp = np.sqrt(vxdisp + vydisp + vzdisp)
#     redshift = pdata.snapshot['redshift']
#     tage = pdata.snapshot['time']


#     return corepos, corepos_a, vdisp, nptlcore, redshift, tage

# def makecorefig(corepos, corepos_a, vdisp, nptlcore, snap_num, redshift, tage, outdir, simbase):

#     fig, axs = plt.subplots(1, 1, figsize=(6, 5))

#     # Setup the color normalization and colormap
#     norm = matplotlib.colors.Normalize(vmin=0, vmax=60) # np.min(massforcolor) np.max(massforcolor)
#     cmap = plt.colormaps['magma_r'] # viridis_r


#     color = cmap(norm(vdisp))

#     axs.scatter(corepos[:,0], corepos[:,1], s=1, color='gray', alpha=0.2, label='previously in core')
#     axs.scatter(corepos_a[:,0], corepos_a[:,1], s=1, color=color, alpha=0.2, label='currently in core')

#     axs.text(0.05, 0.95, f'z={redshift:.2f}', transform=axs.transAxes, 
#         verticalalignment='top', horizontalalignment='left', fontsize=18)
#     axs.text(0.95, 0.95, f'T={tage:.2f} Gyr', transform=axs.transAxes, 
#         verticalalignment='top', horizontalalignment='right', fontsize=18)
#     axs.text(0.95, 0.05, rf'$\sigma_v$={vdisp:.2f} km/s', transform=axs.transAxes, 
#         verticalalignment='bottom', horizontalalignment='right', fontsize=18)
#     axs.text(0.05, 0.05, f'n={nptlcore}', transform=axs.transAxes, 
#         verticalalignment='bottom', horizontalalignment='left', fontsize=18)

#     axs.set_xlabel("x [kpc]")
#     axs.set_ylabel("y [kpc]")
#     # axs.set_yscale("log")
#     sim_title = simbase.replace("_", " ")
#     axs.set_title(sim_title)
#     axs.set_xlim(-5, 5)
#     axs.set_ylim(-5, 5)


#     # Add a colorbar on the right
#     sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
#     sm.set_array([])  # Only needed for the colorbar
#     cbar = plt.colorbar(sm, ax=axs) #, pad=0.2)

#     cbar.set_label(r"$\sigma_{vel}$")


#     figdir = os.path.join(outdir, "plots/data/dwarfs_paper1", simbase, "coreptls")
#     os.makedirs(figdir, exist_ok=True)
#     fig.savefig(figdir + f"/snap{int(snap_num):02d}.png")
#     # print("figure saved as: ", figdir + f"/snap{int(snap_num):02d}.png")

