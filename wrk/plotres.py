from __future__ import division, absolute_import, print_function, unicode_literals

import numpy as np
import matplotlib.pyplot as plt
import h5py

from splotlib import plot_annulus
from matplotlib.colors import LogNorm, Normalize


save_figures = True



if False:
    f = h5py.File('init.h5')
    
    R_planet = f.attrs['R_planet']

    r = f['r'][:]/R_planet
    phi = f['phi'][:]-np.pi
    res_n = f['res_n'][:,10,:]
    f.close()
    
    fig, ax = plt.subplots()
    val_masked = np.ma.masked_where(res_n < 1.0e10, res_n)
    pc = plot_annulus(r, phi, val_masked, ax=ax, norm=LogNorm(vmin=1.0e10, vmax=res_n.max(), clip=True), cmap='Blues')
    plt.colorbar(pc, ax=ax, extend='min')
    ax.set_title('n-density in x-y plane')






if True:
    print("density in xy plane")

    with h5py.File('restart.h5', 'r') as f:
        R_planet = f.attrs['R_planet']
        
        r = f['planet_r'][:]/R_planet
        phi = f['planet_phi'][:]-np.pi
        den = f['planet_n'][:,10,:]


    print(den.min(), den.max())

    fig, ax = plt.subplots()
    val_masked = np.ma.masked_where(den < 1.0e10, den)
    pc = plot_annulus(r, phi, val_masked, ax=ax, norm=LogNorm(vmin=1.0e4, vmax=den.max(), clip=True), cmap='Blues')
    plt.colorbar(pc, ax=ax, extend='min')
    ax.set_title('density in x-y plane')

    if save_figures:
        plt.savefig('images/planet_n.png')


        
if True:
    print("ionization rates in xy planes")

    with h5py.File('restart.h5', 'r') as f:
        R_planet = f.attrs['R_planet']
        r = f['planet_r'][:]/R_planet
        phi = f['planet_phi'][:]-np.pi

        col_avg  = f['col_avg'][:,10,:]
        flux_avg = f['flux_avg'][:,10,:]
        t_ion    = f['t_ion'][:,10,:]
        dp_ion   = f['dp_ion'][:,10,:]

    
    fig, axs = plt.subplots(2,2, sharex=True, sharey=True)
    pc = plot_annulus(r, phi, col_avg*1.26e-22, ax=axs[0,0], norm=LogNorm(vmin=1e-2, vmax=4, clip=True), cmap='Blues')
    plt.colorbar(pc, ax=axs[0,0], extend='max')
    axs[0,0].set_title('col-avg in x-y plane')

    pc = plot_annulus(r, phi, flux_avg, ax=axs[0,1], norm=LogNorm(), cmap='Blues_r')
    plt.colorbar(pc, ax=axs[0,1], extend='min')
    axs[0,1].set_title('flux-avg in x-y plane')

    #pc = plot_annulus(r, phi, t_ion, ax=axs[1,0], vmin=1e4,vmax=1e5, cmap='Blues')
    pc = plot_annulus(r, phi, t_ion, ax=axs[1,0], norm=Normalize(vmin=2e4, vmax=1e5, clip=True), cmap='Blues')
    plt.colorbar(pc, ax=axs[1,0], extend='max')
    axs[1,0].set_title('t-ion in x-y plane')

    pc = plot_annulus(r, phi, dp_ion, ax=axs[1,1], norm=Normalize(vmin=0, vmax=dp_ion.max(), clip=True), cmap='Blues')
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
        
        x = f['plxyz_x']/R_planet
        y = f['plxyz_y']/R_planet
        z = f['plxyz_z']/R_planet
        
        colnxy = f['plxyz_colnxy'][:,:]
        colnyz = f['plxyz_colnyz'][:,:]
        colnxz = f['plxyz_colnxz'][:,:]


    # column density in xy plane (plotted with orbit)
    fig, ax = plt.subplots()
    pc = ax.pcolormesh(x, y, colnxy, norm=LogNorm(vmin = 1e16, vmax=1e22) )
    pc.cmap.set_over('k')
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
    colnyz[99:101,98:103] = 1.0e50
    colnyz[98:103,99:101] = 1.0e50
    fig, ax = plt.subplots()
    pc = ax.pcolormesh(y, z, colnyz, norm=LogNorm(vmin = 1e16, vmax=1e22) )
    pc.cmap.set_over('k')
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
    pc = ax.pcolormesh(x, z, colnxz, norm=LogNorm(vmin = 1e16, vmax=1e22) )
    pc.cmap.set_over('k')
    plt.colorbar(pc, ax=ax, extend='min')
    ax.set_xlim(-20,20)
    ax.set_ylim(-20,20)
    ax.set_title('Col Den in the xz plane')

    if save_figures:
        plt.savefig('images/plxyz_colnxz.png')

    
plt.tight_layout()
plt.show()
