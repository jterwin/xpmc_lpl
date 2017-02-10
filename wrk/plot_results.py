from __future__ import division, absolute_import, print_function, unicode_literals

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import patches
from matplotlib.colors import LogNorm, Normalize
import h5py




def plot_nxy(filename, groupname, save_figures=False):
    """ Plots the number density in the xy plane.

    Contour plot of ``plrtp/n`` vs ``plrtp/r`` and ``plrtp/phi``
    for the middle ``plrtp/theta``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """

    with h5py.File(filename, 'r') as f:
        R_planet = f.attrs['R_planet']

        g = f[groupname]
        
        r = g['plrtp/r'][:]/R_planet
        phi = g['plrtp/phi'][:]-np.pi
        den = g['plrtp/n'][:,10,:]


    #print(den.min(), den.max())

    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)
    
    fig, ax = plt.subplots()
    val_masked = np.ma.masked_where(den < 1.0e10, den)
    pc = ax.pcolormesh(x, y, val_masked,
                           norm=LogNorm(vmin=1.0e4, vmax=den.max(), clip=True),
                           cmap='Blues')
    fig.colorbar(pc, ax=ax, extend='min')
    ax.set_title('density in x-y plane')

    if save_figures:
        fig.savefig('images/planet_n.png')


        
        
def plot_ionization(filename, groupname, save_figures=False):
    """ Plots the ionization rates in the xy plane.

    Contour plot of ``photo_ion/col_avg``, ``photo_ion/flux_avg``, 
    ``photo_ion/t_ion``, and ``photo_ion/dp_ion`` vs ``plrtp/r`` and ``plrtp/phi``
    for the middle ``plrtp/theta``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    print("ionization rates in xy planes")

    with h5py.File(filename, 'r') as f:
        R_planet = f.attrs['R_planet']

        g = f[groupname]
        
        r = g['plrtp/r'][:]/R_planet
        phi = g['plrtp/phi'][:]-np.pi

        col_avg  = g['photo_ion/col_avg'][:,10,:]
        flux_avg = g['photo_ion/flux_avg'][:,10,:]
        t_ion    = g['photo_ion/t_ion'][:,10,:]
        dp_ion   = g['photo_ion/dp_ion'][:,10,:]


    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)
    
    fig, axs = plt.subplots(2, 2, sharex=True, sharey=True)
    
    pc = axs[0,0].pcolormesh(x, y, col_avg*1.26e-22,
                                 norm=LogNorm(vmin=1e-2, vmax=4, clip=True), cmap='Blues')
    fig.colorbar(pc, ax=axs[0,0], extend='max')
    axs[0,0].set_title('col-avg in x-y plane')

    pc = axs[0,1].pcolormesh(x, y, flux_avg,
                                 norm=LogNorm(), cmap='Blues_r')
    fig.colorbar(pc, ax=axs[0,1], extend='min')
    axs[0,1].set_title('flux-avg in x-y plane')

    pc = axs[1,0].pcolormesh(x, y, t_ion,
                                 norm=Normalize(vmin=2e4, vmax=1e5, clip=True), cmap='Blues')
    fig.colorbar(pc, ax=axs[1,0], extend='max')
    axs[1,0].set_title('t-ion in x-y plane')

    pc = axs[1,1].pcolormesh(x, y, dp_ion,
                                 norm=Normalize(vmin=0, vmax=dp_ion.max(), clip=True), cmap='Blues')
    fig.colorbar(pc, ax=axs[1,1], extend='min')
    axs[1,1].set_title('dp-ion in x-y plane')

    if save_figures:
        fig.savefig('images/ionization.png')


        
def plot_plxyz_coln(filename, groupname, save_figures=False):
    """ Plots the column densities in the different plxyz views

    Contour plot of ``plxyz/colnxy``, ``plxyz/colnxz``, and 
    ``plxyz/colnyz`` versus the relevant ``plxyz/x``, ``plxyz/y``
    or ``plxyz/z``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    
    print("column densities in xy, yz, and xz planes")
    
    with h5py.File(filename, 'r') as f:
        R_planet = f.attrs['R_planet']
        R_star = f.attrs['R_star']
        R_orbit = f.attrs['R_orbit']

        g = f[groupname]
        
        x = g['plxyz/x']/R_planet
        y = g['plxyz/y']/R_planet
        z = g['plxyz/z']/R_planet
        
        colnxy = g['plxyz/colnxy'][:,:]
        colnyz = g['plxyz/colnyz'][:,:]
        colnxz = g['plxyz/colnxz'][:,:]


    #print(len(y))
    #print(y)

    # column density in xy plane (plotted with orbit)
    fig, ax = plt.subplots()
    pc = ax.pcolormesh(x, y, colnxy, norm=LogNorm(vmin = 1e18, clip=True) )
    #pc.cmap.set_over('k')
    ax.add_patch(patches.Circle((0,0), 1, facecolor='k'))
    fig.colorbar(pc, ax=ax, extend='min')

    t = np.linspace(-1, 1)
    L = R_orbit/R_planet
    ax.plot(L*(np.cos(t)-1), L*np.sin(t), 'k:')

    ax.set_xlim(-20,20)
    ax.set_ylim(-20,20)
    ax.set_title('Col Den in the xy plane')

    if save_figures:
        plt.savefig('images/plxyz_colnxy.png')


    # column density in yz plane (plotted with sun)
    fig, ax = plt.subplots()
    pc = ax.pcolormesh(y, z, colnyz, norm=LogNorm(vmin = 1e18) )
    ax.add_patch(patches.Circle((0,0), 1, facecolor='k'))
    fig.colorbar(pc, ax=ax, extend='min')

    t = np.linspace(0, 2*np.pi)
    L = R_star/R_planet
    ax.plot(L*np.cos(t), L*np.sin(t), 'k:')

    ax.set_xlim(-20,20)
    ax.set_ylim(-20,20)
    ax.set_title('Col Den in the yz plane')

    if save_figures:
        plt.savefig('images/plxyz_colnyz.png')

    # column density in xz plane (plotted with sun)
    fig, ax = plt.subplots()
    pc = ax.pcolormesh(x, z, colnxz, norm=LogNorm(vmin = 1e18) )
    ax.add_patch(patches.Circle((0,0), 1, facecolor='k'))
    fig.colorbar(pc, ax=ax, extend='min')
    ax.set_xlim(-20,20)
    ax.set_ylim(-20,20)
    ax.set_title('Col Den in the xz plane')

    if save_figures:
        fig.savefig('images/plxyz_colnxz.png')


    
def plot_staryz_coln(filename, groupname, save_figures=False):
    """ Plots the column densities in the different plxyz views

    Contour plot of ``staryz/colnyz`` versus ``staryz/y`` ``staryz/z``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    
    print("staryz: column densities in yz plane")
    
    with h5py.File(filename, 'r') as f:
        R_planet = f.attrs['R_planet']
        R_star = f.attrs['R_star']
        R_orbit = f.attrs['R_orbit']

        g = f[groupname]
        
        y = g['staryz/y']/R_planet
        z = g['staryz/z']/R_planet
        
        colnyz = g['staryz/colnyz'][:,:]



    # column density in yz plane (plotted with sun)
    fig, ax = plt.subplots()
    pc = ax.pcolormesh(y, z, colnyz, norm=LogNorm(vmin = 1e18) )
    ax.add_patch(patches.Circle((0,0), 1, facecolor='k'))
    fig.colorbar(pc, ax=ax, extend='min')

    t = np.linspace(0, 2*np.pi)
    L = R_star/R_planet
    ax.plot(L*np.cos(t), L*np.sin(t), 'k:')

    ax.set_title('Col Den in the yz plane')

    if save_figures:
        fig.savefig('images/staryz_colnyz.png')


    
def plot_startran_coln(filename, groupname, save_figures=False):
    """ Plots the column densities in the different plxyz views

    Contour plots of individual views of ``startran/colnyz`` versus 
    ``startran/y`` ``startran/z``.  Each view corresponds to a different
    time/position in during the transit.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    
    print("startran: column densities in yz plane")
    
    with h5py.File(filename, 'r') as f:
        R_planet = f.attrs['R_planet']
        R_star = f.attrs['R_star']
        R_orbit = f.attrs['R_orbit']

        g = f[groupname]
        
        y = g['startran/y']/R_planet
        z = g['startran/z']/R_planet

        ntrans = g['startran/ntrans'].value
        ypos   = g['startran/ypos'][:]/R_planet
        zpos   = g['startran/zpos'][:]/R_planet
        colnyz = g['startran/colnyz'][:,:,:]



    N = int(round(np.sqrt(ntrans)+0.49))
    M = int(ntrans/N)
    M = M + 1 if (M*N < ntrans) else M
    print(M,N)

    # column density in yz plane (plotted with sun)
    fig, axs = plt.subplots(M,N) 
    t = np.linspace(0, 2*np.pi)
    L = R_star/R_planet
    
    for it in range(ntrans):
        pc = axs.flat[it].pcolormesh(y, z, colnyz[it,:,:], norm=LogNorm(vmin = 1e18) )
        
        axs.flat[it].add_patch(patches.Circle((ypos[it],zpos[it]), 1, facecolor='k'))
        axs.flat[it].plot(L*np.cos(t), L*np.sin(t), 'k:')

        axs.flat[it].set_xlim(-L,L)
        axs.flat[it].set_aspect('equal')
        axs.flat[it].tick_params(left=False, labelleft=False, bottom=False, labelbottom=False)

    # turn off other axes... 
    for it in range(ntrans,axs.size):
        axs.flat[it].axis('off')

    # remove as much space between subplots as possible
    fig.subplots_adjust(hspace=0.0, wspace=0.0)

    # plot a single colorbar to the right
    fig.subplots_adjust(right=0.8)
    cbar_ax = fig.add_axes([0.85, 0.15, 0.05, 0.7])
    fig.colorbar(pc, cax=cbar_ax, extend='min')


    fig.suptitle('Col Den in transits')

    if save_figures:
        fig.savefig('images/startran_colnyz.png')




if __name__ == "__main__":

    filename = 'restart.h5'
    groupname = 'final'

    print()
    print(filename)
    print(groupname)

    
    plot_nxy(filename, groupname)
    
    plot_ionization(filename, groupname)

    plot_plxyz_coln(filename, groupname)

    plot_staryz_coln(filename, groupname)

    plot_startran_coln(filename, groupname)

    plt.show()
