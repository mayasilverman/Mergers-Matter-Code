# code from Sandip Roy and updated by Maya Silverman

###################################
## Loading in the right modules & initialising redshift array
###################################

import h5py
import numpy as np
import os
import array
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib as mpl
import matplotlib.font_manager as fm
import gizmo_analysis as gizmo
import utilities as ut
# from swiftsimio.visualisation.projection_backends.subsampled import scatter_parallel
import sys

# for adding scalebar
import matplotlib.offsetbox
from matplotlib.lines import Line2D
import gc
from matplotlib.ticker import MaxNLocator

# image processing
from scipy import ndimage

########################################
# Main Function
########################################

# example command:
# python analysis_scripts/surface_density_animation_update.py 0 60 dark m10q_r250_DMO_S70_adapt10_G2017_k0p002_eta0p02 /corral/projects/AST23013/m10q_r250_dmonly_testthread/S70_adaptive10_G2017_k0p002_eta0p02

def main():
    """
    Main function to parse command-line arguments and process simulation data.
    """
    if len(sys.argv) < 6:
        raise ValueError("Usage: python script.py <snap_num1> <snap_num2> <ptype> <simname> <simulation_directory>")

    # Parse command-line arguments
    snap_num1 = int(sys.argv[1])
    snap_num2 = int(sys.argv[2])
    ptype = str(sys.argv[3])
    simname = str(sys.argv[4])
    simulation_directory = str(sys.argv[5])

    if not os.path.exists(f"/home1/08772/tg880714/plots/{simname}_animation/"):
        os.makedirs(f"/home1/08772/tg880714/plots/{simname}_animation/")

    # Load scale factor array
    scale_factors = np.loadtxt(os.path.join(simulation_directory, "snapshot_scalefactors.txt"))
    print(f"Scale factors loaded from {simulation_directory}")

    ########################################
    # Iterating over snapshots and generating images
    ########################################

    ## generate list of snapshots of interest
    snap_num_list = [str(i).zfill(3) for i in range(snap_num1,snap_num2+1)]

    # read host center data
    if os.path.exists(simulation_directory + "/track/my_host_coordinates.hdf5"):
        with h5py.File(simulation_directory + "/track/my_host_coordinates.hdf5", "r") as f:
            # Read datasets
            hostposition = f["host.position"][:]
            hostvelocity = f["host.velocity"][:]
            snapshotindex = f["snapshot.index"][:]
    else:
        hostposition = 0
        hostvelocity = 0
        snapshotindex = 0

    for snap_num in snap_num_list:
        
        a = scale_factors[int(snap_num)]
        z = 1/a - 1

        if snapshotindex != 0:
            hostcoordind = np.where(snapshotindex==float(snap_num))
            # print(hostcoordind, snapshotindex[hostcoordind], snap_num)
            hostposition_a = hostposition[hostcoordind]
            # print(hostposition_a)
            hostvelocity_a = hostvelocity[hostcoordind]
        else:
            hostcoordind = 0 
            hostposition_a = 0
            hostvelocity_a = 0

        # for each snapshot, generate the image of interest
        fig = plt.figure(figsize=(5,5))#, constrained_layout=True)
        ax = fig.add_axes([0,0,1,1])
        ax.set_facecolor('k')

        cax = ax.inset_axes((0.3, 0.075, 0.67, 0.025)) 

        npixel = 2048

        sim_dir = simulation_directory #+ halo_name + simname
        
        mobj = generate_image(sim_dir, a, fig, ax, cax, hostpos=hostposition_a, hostvel=hostvelocity_a, parttype=ptype, rotation=True, rsmooth=None, npixel = npixel, 
                    field_of_view = 400., xlims=None, ylims=None, faceon=True, scaleref=[4.8,None,9.2],
                    anchorsize=10., title=f'z = {np.round(z,2)}', usemycenter=True)
        
        # Plot the "x" at the center
        # x_center = np.mean(ax.get_xlim())
        # y_center = np.mean(ax.get_ylim())
        # ax.plot(x_center, y_center, 'x', color='black', markersize=2, zorder=1000)

        plt.savefig(f'/home1/08772/tg880714/plots/{simname}_animation/snapshot_{snap_num}.png',dpi=150)

        del mobj

def generate_image(simulation_dir, a, fig, ax, cax, hostpos=0, hostvel=0, parttype='dark', rotation=True, rsmooth=None, npixel=512, 
                   field_of_view=25., xlims=None, ylims=None, faceon=True, scaleref=None,
                   anchorsize=10., title=False, pdata=False, usemycenter=True, part_weights=None, x=None, log=True):
    
    mycmap = plt.cm.get_cmap('inferno')
    mycmap.set_under('k')
    mycmap.set_bad('k')

    if pdata==False:
        if 'only' in simulation_dir: 
            if usemycenter is True:
                part=gizmo.io.Read.read_snapshots(['dark'], 'scalefactor', a, 
                    simulation_directory=simulation_dir, assign_hosts=False) # don't assign host so that I can assign host
                part.host['position'] = hostpos # assign host position
                # print(hostpos)
                # print(part.host['position'])
                part.host['velocity'] = hostvel # assign host velocity
            else:
                part=gizmo.io.Read.read_snapshots(['dark'], 'scalefactor', a, 
                    simulation_directory=simulation_dir, assign_hosts=True) # assign host using Rockstar halo coordinates or shrinking spheres on mass if Rockstar is not run
        else:
            part=gizmo.io.Read.read_snapshots(['dark','star'], 'scalefactor', a, 
                    simulation_directory=simulation_dir, assign_hosts_rotation=True)
    else:
        part = pdata
        
    part_mass = part[parttype]['mass']
    if part_weights is None:
        part_weights = part_mass[:]
    else:
        part_weights = part_weights[:]
    if x is None:
        x = ut.particle.get_distances_wrt_center(part,'dark') #, rotation=rotation)
    del(part)

    if rsmooth==None: rsmooth = npixel/2000 # if the user hasn't entered rsmooth, set to default value
        
    image, scaleref_this_image, bins = processing_image(x, part_weights, 
                                                        field_of_view, npixel=npixel, rsmooth=rsmooth,faceon=faceon,xlims=xlims,
                                                        ylims=ylims, log=log)
    
    if scaleref is None:
        scaleref = scaleref_this_image
    
    mobj = ax.imshow(image.T, interpolation="bilinear", 
            cmap=mycmap, origin='lower', vmax=scaleref[2], vmin=scaleref[0], #deleted 2*scaleref[0]
                     aspect=(bins[1][-1] - bins[1][0])/(bins[0][-1] - bins[0][0]))
    
    ax.xaxis.set_major_locator(plt.NullLocator())
    ax.yaxis.set_major_locator(plt.NullLocator())
    ax.tick_params(bottom=False,left=False)

    # plot the ruler on the image
    # size is in unit of [pixel]
    fontprops = fm.FontProperties(size=14)
    ob = AnchoredHScaleBar(size=anchorsize/(field_of_view/npixel), label="", loc=3, frameon=False,
            pad=0.2, sep=0.3, borderpad=0.7, color="white",linewidth=2., ax=ax)
    ax.add_artist(ob)

    ax.text(0.1, 0.14, f'{int(anchorsize)} kpc', horizontalalignment='center',
        verticalalignment='center',transform=ax.transAxes,
        fontsize=18,color='w',bbox=dict(facecolor='none',edgecolor='none'))

    # make title
    if title:
        ax.text(0.5, 0.9, title, horizontalalignment='center',
            verticalalignment='center',transform=ax.transAxes,
            fontsize=24,color='w',bbox=dict(facecolor='none',edgecolor='none'))
        
    # show colorbar
    cbar = fig.colorbar(mobj, cax=cax, orientation="horizontal", aspect=25, extend='both')
    cbar.ax.tick_params(size=6, width=1, labelsize=16, color="white", labelcolor='white') 

    cbar.outline.set_edgecolor('white')
    cbar.outline.set_linewidth(1)
    
    cbar.locator = MaxNLocator(nbins=5)
    #cb.update_ticks()
    if parttype == 'dark':

        if log==True:
            ax.text(0.66, 0.14, r'$\bf \log{(\Sigma_{\rm dm}\,[{\rm M}_{\odot}/{\rm kpc}^2])}$', horizontalalignment='center',
                verticalalignment='center',transform=ax.transAxes,
                fontsize=20, color='w',bbox=dict(facecolor='none',edgecolor='none'))
        else:
            ax.text(0.66, 0.14, r'$\bf \log{(V^2_{\rm dm}\,[{\rm km/s}^2])}$', horizontalalignment='center',
                verticalalignment='center',transform=ax.transAxes,
                fontsize=20, color='w',bbox=dict(facecolor='none',edgecolor='none'))
    else:
        if mycmap=='gist_heat':
            ax.text(0.66, 0.14, r'$\bf \log{(\Sigma_{\rm clump}\,[{\rm M}_{\odot}/{\rm kpc}^2])}$', horizontalalignment='center',
                verticalalignment='center',transform=ax.transAxes,
                fontsize=20, color='w',bbox=dict(facecolor='none',edgecolor='none'))
        else:
            ax.text(0.66, 0.14, r'$\bf \log{(\Sigma_{\rm star}\,[{\rm M}_{\odot}/{\rm kpc}^2])}$', horizontalalignment='center',
                verticalalignment='center',transform=ax.transAxes,
                fontsize=20, color='w',bbox=dict(facecolor='none',edgecolor='none'))
    
    del image, scaleref_this_image
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    return mobj

# used to generate the ruler on the image
class AnchoredHScaleBar(mpl.offsetbox.AnchoredOffsetbox):
    """ size: length of bar in data units
        extent : height of bar ends in axes units """
    def __init__(self, size=1, extent = 0.03, label="", loc=2, ax=None,
                 pad=0.4, borderpad=0.5, ppad = 0, sep=2, prop=None,
                 frameon=True, **kwargs):
        if not ax:
            ax = plt.gca()
        trans = ax.get_xaxis_transform()
        size_bar = mpl.offsetbox.AuxTransformBox(trans)
        line = Line2D([0,size],[0,0], **kwargs)
        vline1 = Line2D([0,0],[-extent/2.,extent/2.], **kwargs)
        vline2 = Line2D([size,size],[-extent/2.,extent/2.], **kwargs)
        size_bar.add_artist(line)
        size_bar.add_artist(vline1)
        size_bar.add_artist(vline2)
        txt = mpl.offsetbox.TextArea(label, textprops=dict(color='white',fontsize=3))
        self.vpac = mpl.offsetbox.VPacker(children=[size_bar,txt],
                                 align="center", pad=ppad, sep=sep)
        matplotlib.offsetbox.AnchoredOffsetbox.__init__(self, loc, pad=pad,
                 borderpad=borderpad, child=self.vpac, prop=prop, frameon=frameon)
        
def processing_image(part_positions, part_weights, fov, npixel=1024, rsmooth=2, faceon=True, xlims=None, ylims=None, log=True, **kwarg):
    #npix    : number of pixels on one side
    #rsmooth : smoothing with a gaussian kernel of size ...
    #fov     : set a uniform fov based on the size of galaxies
    #written by Xuejian (Jacob) Shen
    lpixel = fov/float(npixel) # kpc
    spixel = lpixel**2 # kpc^2
    
    
    if ((xlims!=None) or (ylims!=None)):
        if ((xlims!=None) and (ylims!=None)):
            bins = [np.linspace(xlims[0],xlims[-1],npixel+1), np.linspace(xlims[0],xlims[-1],npixel+1)]
        elif ((xlims!=None) and (ylims==None)):
            bins = [np.linspace(xlims[0],xlims[-1],npixel+1), np.linspace(-fov/2,fov/2,npixel+1)]
        else:
            bins = [np.linspace(-fov/2,fov/2,npixel+1), np.linspace(ylims[0],ylims[-1],npixel+1)]
    else:
        bins = [np.linspace(-fov/2,fov/2,npixel+1), np.linspace(-fov/2,fov/2,npixel+1)]
    
    # a 2d histogram of dark matter particles weighted by mass
    if faceon:
        histmap,_,_ = np.histogram2d(part_positions[:,0],part_positions[:,1],
            bins=bins, weights=part_weights)
    else:
        histmap,_,_ = np.histogram2d(part_positions[:,0],part_positions[:,2],
            bins=bins, weights=part_weights)
    
    # smooth the image
    if rsmooth: image_raw = ndimage.gaussian_filter(histmap, sigma=rsmooth)
    else: image_raw = histmap

    # taking logarithm of the surface density
    if log==False:
        image_logged = image_raw
    else:
        image_logged = np.log10(image_raw/spixel) # log( /[Msun/kpc^2] )

    # getting some reference values
    mini=    np.min(image_logged[np.isfinite(image_logged )])
    maxi=    np.max(image_logged[np.isfinite(image_logged )])
    medi= np.median(image_logged[np.isfinite(image_logged )])
    
    # set pixels that do not contain dark matter, to a low value
    image_logged[np.invert(np.isfinite(image_logged))] = mini- (maxi-mini)

    return image_logged, (mini, medi, maxi), bins

if __name__ == "__main__":
    main()
