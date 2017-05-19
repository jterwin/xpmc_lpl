from __future__ import division, absolute_import, print_function, unicode_literals

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rc, patches
from matplotlib.colors import LogNorm, Normalize
from matplotlib.widgets import Slider
import h5py

from scipy import constants
from scipy.interpolate import interp1d


rc('savefig', format='png')
       
#rc('savefig', format='pgf', bbox='tight')
#rc('font', family="serif", serif=[])

lam0 = 1215.67e-10
c = constants.speed_of_light
sigma_0 = 5.901e-18     # m^2
sigma_v0 = 1.343e-13    # m^3 s^-1

#sigma_v0 = sigma_0

dv_D = 14360.5
#sigma_v0 = sigma_v0/(np.sqrt(np.pi)*dv_D)

A0 = 6.265e8
gamma_v = A0/(4*np.pi)*lam0

data = {"lam": np.array([121.49,121.501,121.512,121.522,121.533,121.544,
                             121.587,121.597,121.608,121.619,121.629,121.640]),
        "Trans": np.array([0.991,0.920,0.934,0.905,0.947,0.922,
                               0.962,0.888,0.928,0.899,0.947,0.991]),
        "T_low": np.array([0.888,0.840,0.873,0.854,0.886,0.842,
                               0.831,0.834,0.873,0.832,0.859,0.886]),
        "T_high": np.array([1.092,1.003,0.995,0.957,1.008,1.003,
                               1.092,0.941,0.982,0.966,1.033,1.094])}

def read_flux(lam_new):
    """reads in uv flux, and interpolates it to the velocities

    Args:
       lam_new: wavelengths (units = m)
    """
    
    # read in file
    lamin1, lamin2, fluxin_int = np.loadtxt('../data/solar_uv.dat', unpack=True)

    # scale from flux integrated bins to flux
    laminc = 0.5*(lamin1+lamin2)
    fluxin = fluxin_int/(lamin2-lamin1)

    # interpolate to lam_new
    f = interp1d(laminc, fluxin, kind='cubic')
    flux_new = f(lam_new/1e-9)
    return flux_new

def compute_IstardA(y, z, ypos, zpos, R_star, method='center'):
    """ Computes Istar(y,z) dA

    Args:
       y, z: grid boundary edges (scaled to R_planet).
       ypos, zpos: planet positions (scaled to R_planet)
       R_star: the radius of the star (scaled to R_planet)
       method: 
          'center': check just the center of each grid (only 0 or 1, 0.1 sec)
          'subgrid': check on a subgrid (6.8 sec)
    
    """
    dA = np.zeros((len(z)-1,len(y)-1))

    if (method == 'center'):
        for iy in range(len(y)-1):
            for iz in range(len(z)-1):
                if ( ((y[iy]+y[iy+1])**2 + (z[iz]+z[iz+1])**2 < 4*R_star**2) &
                        ((y[iy]+y[iy+1]-2*ypos)**2 + (z[iz]+z[iz+1]-2*zpos)**2 > 4.0) ):
                    dA[iz,iy] = 1.0

    if (method == 'subgrid'):
        nsuby = 10
        nsubz = 10
        dy = (y[1]-y[0])/nsuby
        dz = (z[1]-z[0])/nsubz
        for iy in range(len(y)-1):
            for iz in range(len(z)-1):
                ylin = [y[iy] + (iiy+0.5)*dy for iiy in range(nsuby)]
                zlin = [z[iz] + (iiz+0.5)*dz for iiz in range(nsubz)]
                dA[iz,iy] = np.array([
                    1.0
                    for yc in ylin
                    for zc in zlin
                    if ((yc**2 + zc**2 < R_star**2) & ((yc-ypos)**2+(zc-zpos)**2 > 1.0))
                    ]).sum()
        dA = dA/(nsuby*nsubz)
        
    dA = dA*(y[1]-y[0])*(z[1]-z[0])
    return dA
    
def plot_plrtp_nxy(filename, groupname, save_figures=False):
    """ Plots the number density in the xy plane.

    Contour plot of ``plrtp/n`` vs ``plrtp/r`` and ``plrtp/phi``
    for the middle ``plrtp/theta``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    print("plrtp: number density in xy planes")

    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        
        r = g['plrtp/r'][:]/R_planet
        phi = g['plrtp/phi'][:]
        den = g['plrtp/n'][:,10,:]


    #print(den.min(), den.max())

    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)
    
    fig, ax = plt.subplots()
    val_masked = np.ma.masked_where(den < 1.0e9, den)
    pc = ax.pcolormesh(x, y, val_masked,
                           norm=LogNorm(vmin=1.0e8, vmax=1e15, clip=True))
    
    cb = fig.colorbar(pc, ax=ax, extend='min')
    #cb.set_label('$m^{-3}$')
    cb.ax.set_title('m$^{-3}$')
    
    ax.set_title('Density in xy plane')
    ax.set_xlabel('$x$/$R_p$')
    ax.set_ylabel('$y$/$R_p$')

    if save_figures:
        print('saving images/plrtg_nxy')
        fig.savefig('images/plrtg_nxy')


def plot_stsec_nxy(filename, groupname, save_figures=False):
    """ Plots the number density in the xy plane.

    Contour plot of ``stsec/n`` vs ``stsec/r`` and ``stsec/phi``
    for the middle ``stsec/theta``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    print("plrtp: number density in xy planes")

    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_orbit = g.attrs['R_orbit']/R_planet
        
        r = g['stsec/r'][:]/R_planet
        phi = g['stsec/phi'][:]

        nt = np.floor( (len(g['stsec/theta'])-1)/2.0 )

        den = g['stsec/n'][:,nt,:]


    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)
    
    fig, ax = plt.subplots()
    #fig, ax = plt.subplots(figsize=(5,5))
    val_masked = np.ma.masked_where(den < 1.0e11, den)
    pc = ax.pcolormesh(x, y, val_masked,
                           norm=LogNorm(vmax=1e15))

    
    ax.add_patch(patches.Circle((R_orbit,0), 1.0, facecolor='gray'))
    
    cb = fig.colorbar(pc, ax=ax, extend='min')
    #cb.set_label('$m^{-3}$')
    cb.ax.set_title('m$^{-3}$')
    
    ax.set_title('Density in xy plane')
    ax.set_xlabel('$x$/$R_p$')
    ax.set_ylabel('$y$/$R_p$')
    
    ax.axis('equal')

    if save_figures:
        print('saving images/stsec_nxy')
        fig.savefig('images/stsec_nxy')

        
        
def plot_photo_ion(filename, groupname, save_figures=False):
    """ Plots the ionization rates in the xy plane.

    Contour plot of ``photo_ion/col_avg``, ``photo_ion/flux_avg``, 
    ``photo_ion/t_ion``, and ``photo_ion/dp_ion`` vs ``stsec/r`` and ``stsec/phi``
    for the middle ``stsec/theta``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    print("photo_ion: ionization rates in xy planes")

    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_orbit = g.attrs['R_orbit']/R_planet
        
        r = g['stsec/r'][:]/R_planet
        phi = g['stsec/phi'][:]

        nt = int((len(g['stsec/theta'])-1)/2.0 )
        print(nt)
        
        col_avg  = g['photo_ion/col_avg'][:,nt,:]
        flux_avg = g['photo_ion/flux_avg'][:,nt,:]
        t_ion    = g['photo_ion/t_ion'][:,nt,:]
        dp_ion   = g['photo_ion/dp_ion'][:,nt,:]


    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)

    Rm = r[-1]

    if True:
        fig, axs = plt.subplots(2, 2, sharex=True, sharey=True)

        # coln
        pc = axs[0,0].pcolormesh(x, y, col_avg*1.26e-22,
                                     norm=LogNorm(vmin=1e-2, vmax=4, clip=False), cmap='Blues')
        #axs[0,0].add_patch(patches.Circle((R_orbit,0), 1.0, facecolor='#08306b'))
        #axs[0,0].add_patch(patches.Polygon(((R_orbit,-1.0),(Rm,-1.0*Rm/R_orbit),(Rm,1.0*Rm/R_orbit),(R_orbit,1.0)), facecolor='#08306b'))
        fig.colorbar(pc, ax=axs[0,0], extend='max')
        axs[0,0].set_title('tau-avg in x-y plane')

        # flux
        pc = axs[0,1].pcolormesh(x, y, flux_avg,
                                     norm=LogNorm(vmin=1e-6), cmap='Blues')
        #axs[0,1].add_patch(patches.Circle((R_orbit,0.0), 1.0, facecolor='white'))
        #axs[0,1].add_patch(patches.Polygon(((R_orbit,-1.0),(Rm,-1.0*Rm/R_orbit),(Rm,1.0*Rm/R_orbit),(R_orbit,1.0)), facecolor='white'))
        cb = fig.colorbar(pc, ax=axs[0,1], extend='min')
        cb.ax.set_title('$\gamma$ s$^{-1}$')
        axs[0,1].set_title('flux-avg in x-y plane')

        # t_ion
        pc = axs[1,0].pcolormesh(x, y, t_ion,
                                     norm=LogNorm(vmin=1e3, vmax=1e5, clip=True), cmap='Blues')
        cb = fig.colorbar(pc, ax=axs[1,0], extend='max')
        cb.ax.set_title('s')
        axs[1,0].set_title('t-ion in x-y plane')

        # dp_ion
        pc = axs[1,1].pcolormesh(x, y, dp_ion,
                                     norm=Normalize(vmin=0, vmax=dp_ion.max(), clip=True), cmap='Blues')
        #axs[1,1].add_patch(patches.Circle((R_orbit,0.0), 1.0, facecolor='white'))
        #axs[1,1].add_patch(patches.Polygon(((R_orbit,-1.0),(Rm,-1.0*Rm/R_orbit),(Rm,1.0*Rm/R_orbit),(R_orbit,1.0)), facecolor='white'))
        fig.colorbar(pc, ax=axs[1,1], extend='min')
        axs[1,1].set_title('dp-ion in x-y plane')

    if False:

        fig, ax = plt.subplots()
        #fig, ax = plt.subplots(figsize=(5,5))

        pc = ax.pcolormesh(x, y, flux_avg, norm=LogNorm(vmin=1e-6), cmap='Blues')
        cb = fig.colorbar(pc, extend='min')
        cb.ax.set_title('$\gamma$ s$^{-1}$')
        ax.set_title('Photo-ionization')
        ax.axis('equal')
    
    if save_figures:
        print('saving images/photo_ionization')
        fig.savefig('images/photo_ionization')

  
def plot_photo_pres(filename, groupname, save_figures=False):
    """ Plots the ionization rates in the xy plane.

    Contour plot of ``photo_pres/col_tau``, ``photo_pres/flux``, and 
    ``photo_pres/ga`` vs ``stsec/r`` and ``stsec/phi``
    for the middle ``stsec/theta``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    print("photo_pres: force due to photo absorption in xy planes")

    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_orbit = g.attrs['R_orbit']/R_planet
        GM = g.attrs['w_orbit']**2 * (R_orbit*R_planet)**3
        
        r = g['stsec/r'][:]/R_planet
        phi = g['stsec/phi'][:]

        nt = int((len(g['stsec/theta'])-1)/2.0 )
        print(nt)

        v     = g['stsec/v'][:]
        sigma = g['photo_pres/sigma'][:,nt,:,:]
        tau   = g['photo_pres/tau'][:,nt,:,:]
        flux  = g['photo_pres/flux'][:,nt,:,:]
        ga    = g['photo_pres/ga'][:,nt,:,:]
        beta  = g['photo_pres/beta'][:,nt,:,:]
        beta_thin = g['photo_pres/beta_thin'][:]


    rmesh, pmesh = np.meshgrid(r, phi)
    x = rmesh*np.cos(pmesh)
    y = rmesh*np.sin(pmesh)

    Rm = r[-1]

    nv = len(v)
    vc = 0.5*(v[1:]+v[:-1])

    if False:
        fig, axs = plt.subplots(2, 2, sharex=True, sharey=True)
        
        #pc = axs[0,0].pcolormesh(x, y, tau[:,:,12], norm=Normalize(vmin=0.0,vmax=10.0))
        pc = axs[0,0].pcolormesh(x, y, tau.mean(axis=2), norm=Normalize(vmin=0.0,vmax=10.0))
        #pc = axs[0,0].pcolormesh(x, y, -np.log(np.exp(-tau).mean(axis=2)),
        #                             norm=LogNorm(vmin=1e-4,vmax=1e0))
        fig.colorbar(pc, ax=axs[0,0], extend='max')
        axs[0,0].set_title('tau-avg in x-y plane')

        
        pc = axs[0,1].pcolormesh(x, y, flux.sum(axis=2), norm=LogNorm(vmin=1e17))
        fig.colorbar(pc, ax=axs[0,1], extend='max')
        axs[0,1].set_title('flux in x-y plane')

        nv = 15
        pc = axs[1,0].pcolormesh(x, y, ga[:,:,nv], norm=Normalize())
        fig.colorbar(pc, ax=axs[1,0], extend='max')
        axs[1,0].set_title('ga in x-y plane')

        
        pc = axs[1,1].pcolormesh(x, y, ga[:,:,nv]/(GM/R_planet**2/rmesh[:-1,:-1]**2),
                                     norm=Normalize())
        fig.colorbar(pc, ax=axs[1,1], extend='min')
        axs[1,1].set_title('ga/F in x-y plane')


        
    if True:

        nv = len(v)-1
        iv = 10


        fig, ax = plt.subplots()
        #fig, ax = plt.subplots(figsize=(5,5))
        pc = ax.pcolormesh(x, y, beta[:,:,iv],
                               norm=LogNorm(vmin=1e-3))
        fig.colorbar(pc, extend='min')
        ax.set_title(r'$g/F_\ast$ in x-y plane')

        fig, ax = plt.subplots()
        ax.plot(vc/1e3, beta_thin)
        


    if False:

        nv = len(v)-1
        iv = int(nv/2)
            
        fig, axs = plt.subplots(2, 1, gridspec_kw = {'height_ratios':[6, 1]})
        

        pc = axs[0].pcolormesh(x, y, beta[:,:,iv], norm=LogNorm(vmin=1e-3))
        fig.colorbar(pc, ax=axs[0], extend='min')
        axs[0].set_title(r'$g/F_\ast$ in x-y plane')

        sl_iv = Slider(axs[1], 'Nv', v[0]/1e3, v[-1]/1e3-1, valinit=0.0, valfmt='%2i')

        def update(val):
            iv = int((sl_iv.val*1e3-v[0])/(v[1]-v[0]))
            pc.set_array(ga[:,:,iv].ravel())
            #sl_iv.label.text = "%2i"%(iv-15)
            fig.canvas.draw_idle()
        sl_iv.on_changed(update)
        
    if save_figures:
        print('saving images/photo_pressure')
        fig.savefig('images/photo_pressure')

        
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
    print("plxyz: column densities in xy, yz, and xz planes")
    
    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_star = g.attrs['R_star']
        R_orbit = g.attrs['R_orbit']
        
        x = g['plxyz/x']/R_planet
        y = g['plxyz/y']/R_planet
        z = g['plxyz/z']/R_planet
        
        colnxy = g['plxyz/colnxy'][:,:]
        colnyz = g['plxyz/colnyz'][:,:]
        colnxz = g['plxyz/colnxz'][:,:]


    #print(len(y))
    #print(y)

    if True:
        # column density in xy plane (plotted with orbit)
        fig, ax = plt.subplots()
        
        val_masked = np.ma.masked_where(colnxy < 1.0e18, colnxy)
        pc = ax.pcolormesh(x, y, val_masked, norm=LogNorm(vmin = 1e19) )
        #pc = ax.pcolormesh(x, y, colnxy, norm=LogNorm() )

        #pc.cmap.set_over('k')
        ax.add_patch(patches.Circle((0,0), 1, facecolor='gray'))
        cb = fig.colorbar(pc, ax=ax, extend='min')
        cb.ax.set_title('m$^{-2}$')

        t = np.linspace(0, 2*np.pi)
        L = R_orbit/R_planet
        ax.plot(L*(np.cos(t)-1), L*np.sin(t), 'k:')

        #ax.set_xlim(-20,20)
        #ax.set_ylim(-20,20)
        ax.set_aspect('equal')
        ax.set_title('Col Den in the xy plane')
        ax.set_xlabel('$x$/$R_p$')
        ax.set_ylabel('$y$/$R_p$')

        if save_figures:
            print('saving images/plxyz_colnxy')
            plt.savefig('images/plxyz_colnxy')

    if True:
        # column density in yz plane (plotted with sun)
        fig, ax = plt.subplots()
        pc = ax.pcolormesh(y, z, colnyz, norm=LogNorm(vmin = 1e18) )
        
        ax.add_patch(patches.Circle((0,0), 1, facecolor='gray'))
        cb = fig.colorbar(pc, ax=ax, extend='min')
        cb.ax.set_title('m$^{-2}$')

        t = np.linspace(0, 2*np.pi)
        L = R_star/R_planet
        ax.plot(L*np.cos(t), L*np.sin(t), 'k:')

        ax.set_xlim(-20,20)
        ax.set_ylim(-20,20)
        ax.set_title('Col Den in the yz plane')
        ax.set_xlabel('$y$/$R_p$')
        ax.set_ylabel('$z$/$R_p$')
    
        if save_figures:
            print('saving images/plxyz_colnyz')
            plt.savefig('images/plxyz_colnyz')

    if True:
        # column density in xz plane (plotted with sun)
        fig, ax = plt.subplots()
        pc = ax.pcolormesh(x, z, colnxz, norm=LogNorm(vmin = 1e18) )
        
        ax.add_patch(patches.Circle((0,0), 1, facecolor='gray'))
        cb = fig.colorbar(pc, ax=ax, extend='min')
        cb.ax.set_title('m$^{-2}$')
        
        ax.set_xlim(-20,20)
        ax.set_ylim(-20,20)
        ax.set_title('Col Den in the xz plane')
        ax.set_xlabel('$x$/$R_p$')
        ax.set_ylabel('$z$/$R_p$')

        if save_figures:
            print('saving images/plxyz_colnxz')
            fig.savefig('images/plxyz_colnxz')


    
def plot_staryz_coln(filename, groupname, save_figures=False):
    """ Plots the column densities in the  plxyz view

    Contour plot of ``staryz/colnyz`` versus ``staryz/y`` ``staryz/z``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    
    print("staryz: column densities in yz plane")
    
    with h5py.File(filename, 'r') as f:

        g = f[groupname]

        R_planet = g.attrs['R_planet']
        R_star = g.attrs['R_star']
        R_orbit = g.attrs['R_orbit']
        
        y = g['staryz/y']/R_planet
        z = g['staryz/z']/R_planet
        
        coln = g['staryz/coln'][:,:]


    # column density in yz plane (plotted with sun)
    fig, ax = plt.subplots()
    pc = ax.pcolormesh(y, z, coln, norm=LogNorm(vmin = 1e18, vmax=1e26) )
    
    ax.add_patch(patches.Circle((0,0), 1, facecolor='gray'))
    cb = fig.colorbar(pc, ax=ax, extend='min')
    cb.ax.set_title('m$^{-2}$')

    t = np.linspace(0, 2*np.pi)
    L = R_star/R_planet
    ax.plot(L*np.cos(t), L*np.sin(t), 'k:')

    ax.set_title('Col Den in the yz plane')
    ax.set_xlabel('$y$/$R_p$')
    ax.set_ylabel('$z$/$R_p$')

    if save_figures:
        print('saving images/staryz_coln')
        fig.savefig('images/staryz_coln')





def plot_staryz_colnv(filename, groupname, save_figures=False):
    """ Plots the column densities in the  plxyz view using vdf

    Contour plot of ``staryz/colnv`` versus ``staryz/y`` ``staryz/z``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    
    print("staryz: velocity column densities in yz plane")
    
    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_star = g.attrs['R_star']
        R_orbit = g.attrs['R_orbit']
        
        y = g['staryz/y']/R_planet
        z = g['staryz/z']/R_planet
        v = g['staryz/v'][:]

        coln = g['staryz/coln'][:,:]   #z,y
        colnv = g['staryz/colnv'][:,:,:]  #z,y,v
        colnvb = g['staryz/colnvb'][:,:,:]  #z,y,v

        trans_v = g['staryz/trans_v'][:]
        trans_vb = g['staryz/trans_vb'][:]

        tau_v = g['staryz/tau_v'][:]
        tau_vb = g['staryz/tau_vb'][:]


    ny = len(y) - 1
    nz = len(z) - 1
    nv = len(v) - 1
    dv = (v[1]-v[0])
    vc = 0.5*(v[1:]+v[:-1])
    print(gamma_v)
    
    lam = lam0/(1.0+v/c)
    dlam = lam[:-1]-lam[1:]
    lamc = 0.5*(lam[:-1]+lam[1:])
    print(lam[0]/1e-10,lam[-1]/1e-10)
    
    flux = read_flux(lam)
    dlam = lam[:-1]-lam[1:]
    fluxc = 0.5*(flux[:-1]+flux[1:])*dlam

    #print(dv, dlam[int(nv/2)]*c/lam0)

    #print(lam/1e-10)
    #print(dlam/1e-10)
    #print(flux)
    #print(lamc/1e-10)
    #print(fluxc)

    
    if False:
        # column density in yz plane (plotted with sun)
        fig, ax = plt.subplots()
        pc = ax.pcolormesh(y, z, np.sum(colnv,axis=2)*dv, norm=LogNorm(vmin = 1e18) )
        
        ax.add_patch(patches.Circle((0,0), 1, facecolor='gray'))
        cb = fig.colorbar(pc, ax=ax, extend='min')
        cb.ax.set_title('m$^{-2}$')

        t = np.linspace(0, 2*np.pi)
        L = R_star/R_planet
        ax.plot(L*np.cos(t), L*np.sin(t), 'k:')

        ax.set_title('Column in the yz plane (from colnv)')
        ax.set_xlabel('$y$/$R_p$')
        ax.set_ylabel('$z$/$R_p$')

        fig, ax = plt.subplots()
        pc = ax.pcolormesh(y, z, np.sum(colnvb,axis=2)*dv, norm=LogNorm(vmin = 1e18) )
        
        ax.add_patch(patches.Circle((0,0), 1, facecolor='gray'))
        cb = fig.colorbar(pc, ax=ax, extend='min')
        cb.ax.set_title('m$^{-2}$')

        t = np.linspace(0, 2*np.pi)
        L = R_star/R_planet
        ax.plot(L*np.cos(t), L*np.sin(t), 'k:')

        ax.set_title('Column in the yz plane (from colnvb)')
        ax.set_xlabel('$y$/$R_p$')
        ax.set_ylabel('$z$/$R_p$')

    
    if False:
        # plot colnv(nz,:,:)
        nzt = int( len(z)/2)
        #print("nzt = ", nzt)
        
        fig, ax = plt.subplots()
        pc = ax.pcolormesh(y, v/1e3, colnv[nzt,:,:].T, norm=LogNorm(vmin=1.0))
        cb = fig.colorbar(pc, ax=ax)
        cb.ax.set_title('m$^{-3}$ s')
        
        ax.add_patch(patches.Rectangle((-1,v[0]/1e3), 2, (v[-1]-v[0])/1e3, color='gray'))
        
        ax.set_title('colnv, $z=0$')
        ax.set_xlabel('$y$/$R_p$')
        ax.set_ylabel('$v$ (km s$^{-1}$)')

        if save_figures:
            print('saving images/staryz_colnv_example')
            fig.savefig('images/staryz_colnv_example')

    if False:
        # plot colnv(nz,:,:)/coln(nz,:)
        nzt = int( len(z)/2)
        #print("nzt = ", nzt)
        temp = np.zeros((len(y)-1, len(v)-1))
        for iy in range(len(y)-1):
            #if (colnv[nzt,iy,:].sum()>0):
            #    temp[iy,:] = colnv[nzt,iy,:]/colnv[nzt,iy,:].sum()/dv
            if (coln[nzt,iy]>0):
                temp[iy,:] = colnv[nzt,iy,:]/coln[nzt,iy]
        
        fig, ax = plt.subplots()
        
        pc = ax.pcolormesh(y, v/1e3, temp.T, norm=LogNorm(vmin=1e-20,vmax=1e-4))
        cb = fig.colorbar(pc, ax=ax)
        cb.ax.set_title('m$^{-3}$ s')
        
        ax.add_patch(patches.Rectangle((-1,v[0]/1e3), 2, (v[-1]-v[0])/1e3, color='gray'))
        
        ax.set_title('colnv/coln, $z=0$')
        ax.set_xlabel('$y$/$R_p$')
        ax.set_ylabel('$v$ (km s$^{-1}$)')

        if save_figures:
            print('saving images/staryz_colnv_normalized_example.png')
            fig.savefig('images/staryz_colnv_normalized_example.png')
        

    # 
    if True:

        print(trans_v.sum()/len(trans_v))
        print(trans_vb.sum()/len(trans_vb))

        fig, ax = plt.subplots()
        #ax.plot(lamc[::-1]/1e-10, Trans[::-1])
        #ax.plot(lamc[::-1]/1e-10, Transb[::-1])
        
        ax.plot(lamc[::-1]/1e-10, trans_v[::-1])
        ax.plot(lamc[::-1]/1e-10, trans_vb[::-1])

        ax.errorbar(data["lam"]*10.0, data["Trans"],
                        yerr=[data["Trans"]-data["T_low"], data["T_high"]-data["Trans"]],
                        fmt='o')

        ax.set_xlabel('Wavelength ($\AA$)')
        ax.set_ylim(0.7,1.2)

        ax2 = ax.twiny()
        ax2.set_xlim(v[0]/1e3, v[-1]/1e3)
        ax2.set_xlabel('velocity (km s$^{-1}$)')

        #fig, ax = plt.subplots()
        #ax.plot(lamc[::-1]/1e-10, fluxc[::-1])
        #ax.plot(lamc[::-1]/1e-10, fluxc[::-1]*Trans[::-1], '--')
        
        if save_figures:
            print('saving images/staryz_colnv_trans')
            fig.savefig('images/staryz_colnv_trans')
    
    if True:
        # average tau in yz plane (plotted with sun)
        fig, ax = plt.subplots()

        pc = ax.pcolormesh(y, z, tau_vb, norm=Normalize(vmin=0.0,vmax=1.0) )

        fig.colorbar(pc, ax=ax, extend='max')

        t = np.linspace(0, 2*np.pi)
        L = R_star/R_planet
        ax.plot(L*np.cos(t), L*np.sin(t), 'k:')
        ax.add_patch(patches.Circle((0,0), 1, facecolor='k'))

        ax.set_title('$\\bar{\\tau}_v$')
        ax.set_xlabel('$y$/$R_p$')
        ax.set_ylabel('$z$/$R_p$')

        if save_figures:
            print('saving images/staryz_colnv_tau')
            fig.savefig('images/staryz_colnv_tau')

    if True:
        
        indz = np.searchsorted(z, 0.0)
        print(indz, z[indz-1], z[indz])
        indy2 = np.searchsorted(y, 2.0)
        print(indy2, y[indy2-1], y[indy2])
        indy4 = np.searchsorted(y, 4.0)
        print(indy4, y[indy4-1], y[indy4])
        indy6 = np.searchsorted(y, 6.0)
        print(indy6, y[indy6-1], y[indy6])

        fig, ax = plt.subplots()
        #fig, ax = plt.subplots(figsize=(5,5))
        ax.plot(vc/1e3, sigma_v0*colnv[indz,indy2,:], 'C0--')
        ax.plot(vc/1e3, sigma_v0*colnv[indz,indy4,:], 'C1--')
        ax.plot(vc/1e3, sigma_v0*colnv[indz,indy6,:], 'C2--')
        ax.plot(vc/1e3, sigma_v0*colnvb[indz,indy2,:], 'C0', label='$y=2R_p$')
        ax.plot(vc/1e3, sigma_v0*colnvb[indz,indy4,:], 'C1', label='$y=4R_p$')
        ax.plot(vc/1e3, sigma_v0*colnvb[indz,indy6,:], 'C2', label='$y=6R_p$')

        ax.set_yscale('log')
        ax.legend()

        ax.set_xlabel('$v ($km s$^{-1})$')
        ax.set_title('$\\tau_v(y,z)$')

        if save_figures:
            fig.savefig('images/staryz_tauvyz_a')

    if True:
        
        indz = np.searchsorted(z, 0.0)
        print(indz, z[indz-1], z[indz])
        indy2 = np.searchsorted(y, -2.0)
        print(indy2, y[indy2-1], y[indy2])
        indy4 = np.searchsorted(y, -4.0)
        print(indy4, y[indy4-1], y[indy4])
        indy6 = np.searchsorted(y, -6.0)
        print(indy6, y[indy6-1], y[indy6])

        fig, ax = plt.subplots()
        #fig, ax = plt.subplots(figsize=(5,5))
        ax.plot(vc/1e3, sigma_v0*colnv[indz,indy2,:], 'C0--')
        ax.plot(vc/1e3, sigma_v0*colnv[indz,indy4,:], 'C1--')
        ax.plot(vc/1e3, sigma_v0*colnv[indz,indy6,:], 'C2--')
        ax.plot(vc/1e3, sigma_v0*colnvb[indz,indy2,:], 'C0', label='$y=2R_p$')
        ax.plot(vc/1e3, sigma_v0*colnvb[indz,indy4,:], 'C1', label='$y=4R_p$')
        ax.plot(vc/1e3, sigma_v0*colnvb[indz,indy6,:], 'C2', label='$y=6R_p$')

        ax.set_yscale('log')
        ax.legend()

        ax.set_xlabel('$v ($km s$^{-1})$')
        ax.set_title('$\\tau_v(y,z)$')

        if save_figures:
            fig.savefig('images/staryz_tauvyz_b')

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

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_star = g.attrs['R_star']
        R_orbit = g.attrs['R_orbit']
        
        y = g['startran/y']/R_planet
        z = g['startran/z']/R_planet

        ntrans = g['startran/ntrans'].value
        ypos   = g['startran/ypos'][:]/R_planet
        zpos   = g['startran/zpos'][:]/R_planet
        coln = g['startran/coln'][:,:,:]

        dA = g['startran/dA'][:,:,:]


    N = int(round(np.sqrt(ntrans)+0.49))
    M = int(ntrans/N)
    M = M + 1 if (M*N < ntrans) else M
    #print(M,N)

    # column density in yz plane (plotted with sun)
    fig, axs = plt.subplots(M,N) 
    t = np.linspace(0, 2*np.pi)
    L = R_star/R_planet
    
    for it in range(ntrans):
        pc = axs.flat[it].pcolormesh(y, z, coln[it,:,:], norm=LogNorm(vmin = 1e18) )
        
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
        
        print('saving images/startran_coln')
        fig.savefig('images/startran_coln')

    # plot dA
    if False:
        fig, axs = plt.subplots(M,N) 
        t = np.linspace(0, 2*np.pi)
        L = R_star/R_planet
        
        for it in range(ntrans):
            pc = axs.flat[it].pcolormesh(y, z, dA[it,:,:], norm=Normalize(), cmap='gray' )
            
            #axs.flat[it].add_patch(patches.Circle((ypos[it],zpos[it]), 1, facecolor='k'))
            #axs.flat[it].plot(L*np.cos(t), L*np.sin(t), 'k:')
            
            axs.flat[it].set_xlim(-L,L)
            axs.flat[it].set_aspect('equal')
            axs.flat[it].tick_params(left=False, labelleft=False, bottom=False, labelbottom=False)
            
        # turn off other axes... 
        for it in range(ntrans,axs.size):
            axs.flat[it].axis('off')
            
        # remove as much space between subplots as possible
        fig.subplots_adjust(hspace=0.0, wspace=0.0)



def plot_startran_colnv(filename, groupname, save_figures=False):
    """ Plots the column densities in the  plxyz view using vdf

    Contour plot of ``staryz/colnv`` versus ``staryz/y`` ``staryz/z``.

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        save_figures (bool): If True save the figure. Defaults to False.

    """
    
    print("staryz: velocity column densities in yz plane")
    
    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_star = g.attrs['R_star']
        R_orbit = g.attrs['R_orbit']
        
        y = g['startran/y']/R_planet
        z = g['startran/z']/R_planet
        v = g['startran/v'][:]

        ntrans = g['startran/ntrans'].value
        ypos   = g['startran/ypos'][:]/R_planet
        zpos   = g['startran/zpos'][:]/R_planet

        coln = g['startran/coln'][:,:,:]   #z,y
        #colnv = g['startran/colnv'][:,:,:]  #z,y,v
        #colnvb = g['startran/colnvb'][:,:,:]  #z,y,v

        trans_v = g['startran/trans_v'][:,:]
        trans_vb = g['startran/trans_vb'][:,:]

        tau_v = g['startran/tau_v'][:,:]
        tau_vb = g['startran/tau_vb'][:,:]


    ny = len(y) - 1
    nz = len(z) - 1
    nv = len(v) - 1
    dv = (v[1]-v[0])
    vc = 0.5*(v[1:]+v[:-1])
    print(gamma_v)
    
    lam = lam0/(1.0+v/c)
    dlam = lam[:-1]-lam[1:]
    lamc = 0.5*(lam[:-1]+lam[1:])
    print(lam[0]/1e-10,lam[-1]/1e-10)
    
    flux = read_flux(lam)
    dlam = lam[:-1]-lam[1:]
    fluxc = 0.5*(flux[:-1]+flux[1:])*dlam

    if True:

        fig, ax = plt.subplots()

        for it in range(ntrans):
            ax.plot(vc/1e3, trans_v[it,:], label=str(it))

        ax.set_xlabel('velocity (km/s)')
        ax.legend()

        
        fig, ax = plt.subplots()

        for it in range(ntrans):
            ax.plot(vc/1e3, trans_vb[it,:], label=str(it))

        ax.set_xlabel('velocity (km/s)')
        ax.legend()

    if True:
        
        N = int(round(np.sqrt(ntrans)+0.49))
        M = int(ntrans/N)
        M = M + 1 if (M*N < ntrans) else M
        
        fig, axs = plt.subplots(M,N)

        for it in range(ntrans):
            pc = axs.flat[it].pcolormesh(y, z, tau_vb[it,:,:], norm=Normalize())

            axs.flat[it].set_xlim(-R_star/R_planet, R_star/R_planet)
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







        
if __name__ == "__main__":

    import argparse
    from matplotlib import rc

    all_plots = ['all','plrtp_nxy', 'stsec_nxy', 'photo_ion', 'photo_pres', 'plxyz_coln',
                     'staryz_coln', 'staryz_colnv', 'startran_coln', 'startran_colnv']

    parser = argparse.ArgumentParser(description='Plot xpmc results from HDF5 file.')
    parser.add_argument('-f', '--file', dest='filename', default='restart.h5')
    parser.add_argument('-g', '--group', dest='groupname', default='final')
    parser.add_argument('--savefigs', action='store_true', help='save the figures')
    parser.add_argument('--cmap', help='colormap (http://matplotlib.org/users/colormaps.html)')
    parser.add_argument('--style', help='style sheet (http://matplotlib.org/users/style_sheets.html)')
    parser.add_argument('plot_list', choices=all_plots, default='all', nargs='*',
                             metavar='plot_list', help='one or more of the following: '+', '.join(all_plots))
    args = parser.parse_args()

    # set filename and groupname
    filename = args.filename
    groupname = args.groupname

    # set plot_list
    if ('all' in args.plot_list):
        plot_list = all_plots
    else:
        plot_list = args.plot_list

    # set cmap
    if (args.cmap):
        rc('image', cmap=args.cmap)

    # set style sheet
    if (args.style):
        plt.style.use(args.style)
    

    # call plotting routines
    if ('plrtp_nxy' in plot_list):
        plot_plrtp_nxy(filename, groupname, save_figures=args.savefigs)
    
    if ('stsec_nxy' in plot_list):
        plot_stsec_nxy(filename, groupname, save_figures=args.savefigs)
        
    if ('photo_ion' in plot_list):
        plot_photo_ion(filename, groupname, save_figures=args.savefigs)
        
    if ('photo_pres' in plot_list):
        plot_photo_pres(filename, groupname, save_figures=args.savefigs)

    if ('plxyz_coln' in plot_list):
        plot_plxyz_coln(filename, groupname, save_figures=args.savefigs)

    if ('staryz_coln' in plot_list):
        plot_staryz_coln(filename, groupname, save_figures=args.savefigs)

    if ('staryz_colnv' in plot_list):
        plot_staryz_colnv(filename, groupname, save_figures=args.savefigs)

    if ('startran_coln' in plot_list):
        plot_startran_coln(filename, groupname, save_figures=args.savefigs)

    if ('startran_colnv' in plot_list):
        plot_startran_colnv(filename, groupname, save_figures=args.savefigs)

    print("")
    plt.show()
