from __future__ import division, absolute_import, print_function, unicode_literals

import numpy as np
import matplotlib.pyplot as plt
import h5py

import matplotlib.patches as patches

#from splotlib import plot_annulus
from matplotlib.colors import LogNorm, Normalize


save_figures = True




if False:

    with h5py.File('init.h5', 'r') as f:
        R_planet = f.attrs['R_planet']
        r = f['plrtp/r'][:]/R_planet
        phi = f['plrtp/phi'][:]-np.pi
        den = f['plrtp/n'][:,10,:]

    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)
    
    fig, ax = plt.subplots()
    val_masked = np.ma.masked_where(den < 1.0e10, den)
    pc = ax.pcolormesh(x, y, val_masked, ax=ax,
                           norm=LogNorm(vmin=1.0e10, vmax=den.max(), clip=True),
                           cmap='Blues')
    plt.colorbar(pc, ax=ax, extend='min')
    ax.set_title('n-density in x-y plane')






if False:
    print("density in xy plane")

    with h5py.File('restart.h5', 'r') as f:
        R_planet = f.attrs['R_planet']
        
        r = f['plrtp/r'][:]/R_planet
        phi = f['plrtp/phi'][:]-np.pi
        den = f['plrtp/n'][:,10,:]


    print(den.min(), den.max())

    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)
    
    fig, ax = plt.subplots()
    val_masked = np.ma.masked_where(den < 1.0e10, den)
    pc = ax.pcolormesh(x, y, val_masked,
                           norm=LogNorm(vmin=1.0e4, vmax=den.max(), clip=True),
                           cmap='Blues')
    plt.colorbar(pc, ax=ax, extend='min')
    ax.set_title('density in x-y plane')

    if save_figures:
        plt.savefig('images/planet_n.png')



        
        
if False:
    print("ionization rates in xy planes")

    with h5py.File('restart.h5', 'r') as f:
        R_planet = f.attrs['R_planet']
        
        r = f['plrtp/r'][:]/R_planet
        phi = f['plrtp/phi'][:]-np.pi

        col_avg  = f['photo_ion/col_avg'][:,10,:]
        flux_avg = f['photo_ion/flux_avg'][:,10,:]
        t_ion    = f['photo_ion/t_ion'][:,10,:]
        dp_ion   = f['photo_ion/dp_ion'][:,10,:]


    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)
    
    fig, axs = plt.subplots(2,2, sharex=True, sharey=True)
    
    pc = axs[0,0].pcolormesh(x, y, col_avg*1.26e-22,
                                 norm=LogNorm(vmin=1e-2, vmax=4, clip=True), cmap='Blues')
    plt.colorbar(pc, ax=axs[0,0], extend='max')
    axs[0,0].set_title('col-avg in x-y plane')

    pc = axs[0,1].pcolormesh(x, y, flux_avg,
                                 norm=LogNorm(), cmap='Blues_r')
    plt.colorbar(pc, ax=axs[0,1], extend='min')
    axs[0,1].set_title('flux-avg in x-y plane')

    pc = axs[1,0].pcolormesh(x, y, t_ion,
                                 norm=Normalize(vmin=2e4, vmax=1e5, clip=True), cmap='Blues')
    plt.colorbar(pc, ax=axs[1,0], extend='max')
    axs[1,0].set_title('t-ion in x-y plane')

    pc = axs[1,1].pcolormesh(x, y, dp_ion,
                                 norm=Normalize(vmin=0, vmax=dp_ion.max(), clip=True), cmap='Blues')
    plt.colorbar(pc, ax=axs[1,1], extend='min')
    axs[1,1].set_title('dp-ion in x-y plane')

    if save_figures:
        plt.savefig('images/ionization.png')



        
if True:
    print("column densities in xy, yz, and xz planes")
    
    with h5py.File('restart.h5', 'r') as f:
        R_planet = f.attrs['R_planet']
        R_star = f.attrs['R_star']
        R_orbit = f.attrs['R_orbit']
        
        x = f['plxyz/x']/R_planet
        y = f['plxyz/y']/R_planet
        z = f['plxyz/z']/R_planet
        
        colnxy = f['plxyz/colnxy'][:,:]
        colnyz = f['plxyz/colnyz'][:,:]
        colnxz = f['plxyz/colnxz'][:,:]


    #print(len(y))
    #print(y)

    # column density in xy plane (plotted with orbit)
    fig, ax = plt.subplots()
    pc = ax.pcolormesh(x, y, colnxy, norm=LogNorm(vmin = 1e18, clip=True) )
    #pc.cmap.set_over('k')
    ax.add_patch(patches.Circle((0,0), 1, facecolor='k'))
    plt.colorbar(pc, ax=ax, extend='min')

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
    plt.colorbar(pc, ax=ax, extend='min')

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
    plt.colorbar(pc, ax=ax, extend='min')
    ax.set_xlim(-20,20)
    ax.set_ylim(-20,20)
    ax.set_title('Col Den in the xz plane')

    if save_figures:
        plt.savefig('images/plxyz_colnxz.png')

    
plt.tight_layout()
plt.show()
