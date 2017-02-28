"""
some transit plots
"""

from __future__ import division, absolute_import, print_function, unicode_literals

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
import h5py




def plot_trans_coln(filename, groupname, sigma=2.0e-23, save_figures=False):
    """ Plots the transit depths using ``startran/coln``

    The intensity along different points in the star is computed as:
        I(y,z,t) = I_star(y,z,t) * exp(-coln(y,z,t)*sigma)
    The transit depth is then computed as
        T(t) = \iint_{disc} I(y,z,t) \,dy \,dz / \iint_{disc} I_star(y,z) \,dy \,dz

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        sigma (float): cross section. Default is 2.0e-23.
        save_figures (bool): If True save the figure. Defaults is False.

    """
    
    print("compute and plot transit depths")

    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_star = g.attrs['R_star']
        R_orbit = g.attrs['R_orbit']
        w_orbit = g.attrs['w_orbit']
        
        y = g['startran/y']/R_planet
        z = g['startran/z']/R_planet

        ntrans = g['startran/ntrans'].value
        theta  = g['startran/theta'][:]
        ypos   = g['startran/ypos'][:]/R_planet
        zpos   = g['startran/zpos'][:]/R_planet
        coln = g['startran/coln'][:,:,:]

    # setup star intensity
    Ny = len(y)
    Nz = len(z)
    Istar = np.zeros((Nz-1,Ny-1))

    for iy in range(Ny-1):
        for iz in range(Nz-1):
            if (( (y[iy]+y[iy+1])**2+(z[iz]+z[iz+1])**2)**0.5 < 2.0*R_star/R_planet):
                Istar[iz,iy] = 1.0

    # possibly plot star intensity
    if False:
        fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
        pc = ax.pcolormesh(y, z, Istar, cmap='gray')
        fig.colorbar(pc, ax=ax)

    # loop though transit and compute transit depths
    Isp_sum = np.zeros(ntrans)
    Ispt_sum = np.zeros(ntrans)
    for it in range(ntrans):
        print(it)

        # block out planet
        Isp = np.array(Istar, copy=True)
        for iy in range(Ny-1):
            for iz in range(Nz-1):
                if (( (y[iy]+y[iy+1]-2*ypos[it])**2+(z[iz]+z[iz+1]-2*zpos[it])**2)**0.5 < 2.0):
                    Isp[iz,iy] = 0.0

        Isp_sum[it] = np.sum(Isp)

        # attenuation due to atmosphere
        Ispt = Isp*np.exp(-coln[it,:,:]*sigma)
        Ispt_sum[it] = np.sum(Ispt)

        # possibly plot individual views
        if False:
            fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
            pc = ax.pcolormesh(y, z, Isp, cmap='gray')
            fig.colorbar(pc, ax=ax)
        if False:
            fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
            pc = ax.pcolormesh(y, z, Ispt, cmap='gray')
            fig.colorbar(pc, ax=ax)

    # plot the transit depth vs time
    times = theta/w_orbit
    
    fig, ax = plt.subplots()
    ax.plot(times, Isp_sum/np.sum(Istar), label='planet core')
    ax.plot(times, Ispt_sum/np.sum(Istar), label='atmosphere')

    ax.set_xlabel('time of transit (s)')
    ax.set_title('Approx transmission during transit')

    if save_figures:
        plt.savefig('images/trans_vs_time.png')


def plot_trans_colnv(filename, groupname, sigma=2.0e-23, save_figures=False):
    """ Plots the transit depths using ``startran/colnyz``

    The intensity along different points in the star is computed as:
        I(y,z,t) = I_star(y,z,t) * exp(-coln(y,z,t)*sigma)
    The transit depth is then computed as
        T(t) = \iint_{disc} I(y,z,t) \,dy \,dz / \iint_{disc} I_star(y,z) \,dy \,dz

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        sigma (float): cross section. Default is 2.0e-23.
        save_figures (bool): If True save the figure. Defaults is False.

    """
    
    print("compute and plot transit depths")

    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_star = g.attrs['R_star']
        R_orbit = g.attrs['R_orbit']
        w_orbit = g.attrs['w_orbit']
        
        y = g['startran/y']/R_planet
        z = g['startran/z']/R_planet

        ntrans = g['startran/ntrans'].value
        theta  = g['startran/theta'][:]
        ypos   = g['startran/ypos'][:]/R_planet
        zpos   = g['startran/zpos'][:]/R_planet
        coln = g['startran/coln'][:,:,:]

    # setup star intensity
    Ny = len(y)
    Nz = len(z)
    Istar = np.zeros((Nz-1,Ny-1))

    for iy in range(Ny-1):
        for iz in range(Nz-1):
            if (( (y[iy]+y[iy+1])**2+(z[iz]+z[iz+1])**2)**0.5 < 2.0*R_star/R_planet):
                Istar[iz,iy] = 1.0

    # possibly plot star intensity
    if False:
        fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
        pc = ax.pcolormesh(y, z, Istar, cmap='gray')
        fig.colorbar(pc, ax=ax)

    # loop though transit and compute transit depths
    Isp_sum = np.zeros(ntrans)
    Ispt_sum = np.zeros(ntrans)
    for it in range(ntrans):
        print(it)

        # block out planet
        Isp = np.array(Istar, copy=True)
        for iy in range(Ny-1):
            for iz in range(Nz-1):
                if (( (y[iy]+y[iy+1]-2*ypos[it])**2+(z[iz]+z[iz+1]-2*zpos[it])**2)**0.5 < 2.0):
                    Isp[iz,iy] = 0.0

        Isp_sum[it] = np.sum(Isp)

        # attenuation due to atmosphere
        Ispt = Isp*np.exp(-coln[it,:,:]*sigma)
        Ispt_sum[it] = np.sum(Ispt)

        # possibly plot individual views
        if False:
            fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
            pc = ax.pcolormesh(y, z, Isp, cmap='gray')
            fig.colorbar(pc, ax=ax)
        if False:
            fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
            pc = ax.pcolormesh(y, z, Ispt, cmap='gray')
            fig.colorbar(pc, ax=ax)

    # plot the transit depth vs time
    times = theta/w_orbit
    
    fig, ax = plt.subplots()
    ax.plot(times, Isp_sum/np.sum(Istar), label='planet core')
    ax.plot(times, Ispt_sum/np.sum(Istar), label='atmosphere')

    ax.set_xlabel('time of transit (s)')
    ax.set_title('Approx transmission during transit')

    if save_figures:
        plt.savefig('images/trans_vs_time.png')

        
def plot_trans_anim_coln(filename, groupname, sigma=2.0e-23, save_figures=False):
    """ Creates an animation of the transit

    The intensity along different points in the star is computed as:
        I(y,z,t) = I_star(y,z,t) * exp(-coln(y,z,t)*sigma)

    Args:
        filename: name of the hdf5 file
        groupname: name of the group to plot from
        sigma (float): cross section. Default is 2.0e23.
        save_figures (bool): If True save the figure. Defaults is False.

    """
    from matplotlib.animation import FuncAnimation

    print("startran: column densities in yz plane")

    with h5py.File(filename, 'r') as f:

        g = f[groupname]
        
        R_planet = g.attrs['R_planet']
        R_star = g.attrs['R_star']
        R_orbit = g.attrs['R_orbit']
        
        y = g['startran/y']/R_planet
        z = g['startran/z']/R_planet

        ntrans = g['startran/ntrans'].value
        theta  = g['startran/theta'][:]
        ypos   = g['startran/ypos'][:]/R_planet
        zpos   = g['startran/zpos'][:]/R_planet
        colnyz = g['startran/coln'][:,:,:]


    # setup star intensity
    Ny = len(y)
    Nz = len(z)
    Istar = np.zeros((Nz-1,Ny-1))
    for iy in range(Ny-1):
        for iz in range(Nz-1):
            if (( (y[iy]+y[iy+1])**2+(z[iz]+z[iz+1])**2)**0.5 < 2.0*R_star/R_planet):
                Istar[iz,iy] = 1.0


    # set up figure
    fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
    pcm = ax.pcolormesh(y, z, Istar, cmap='gray')
    fig.colorbar(pcm, ax=ax)

    # init to unattenuated star
    def init():
        pcm.set_array(Istar.ravel())
        pcm.changed()
        return pcm,

    # animate: update Ispt and pcm and return
    def animate( it ):

        #print(it)
        #ax.set_title('frame: %i'%it)

        # block out planet
        Isp = np.array(Istar, copy=True)
        for iy in range(Ny-1):
            for iz in range(Nz-1):
                if (( (y[iy]+y[iy+1]-2*ypos[it])**2+(z[iz]+z[iz+1]-2*zpos[it])**2)**0.5 < 2.0):
                    Isp[iz,iy] = 0.0

        # attenuation due to atmosphere
        Ispt = Isp*np.exp(-colnyz[it,:,:]*sigma)

        # update the frame
        pcm.set_array(Ispt.ravel())
        pcm.changed()
        
        print(it, np.sum(Ispt)/np.sum(Istar))
        return pcm,

    # create animation
    print("start animation")
    anim = FuncAnimation(fig, animate, frames=ntrans, init_func=init,
                                       interval=200, blit=False, repeat=True)
    
    
    if save_figures:
        anim.save('images/trans_anim.mp4')
        anim.save('images/trans_anim.gif', writer='imagemagick', fps=15)
    else:
        fig.show()

    
if __name__ == "__main__":

    import argparse
    from matplotlib import rc

    all_plots = ['all', 'trans_coln', 'trans_anim_coln']

    parser = argparse.ArgumentParser(description='Plot xpmc results from HDF5 file.')
    parser.add_argument('-f', '--file', dest='filename', default='restart.h5')
    parser.add_argument('-g', '--group', dest='groupname', default='final')
    parser.add_argument('-cmap', help='colormap (http://matplotlib.org/users/colormaps.html)')
    parser.add_argument('--savefigs', action='store_true', help='save the figures')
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
    if ('trans_coln' in plot_list):
        plot_trans_coln(filename, groupname, save_figures=args.savefigs)

    if ('trans_anim_coln' in plot_list):
        plot_trans_anim_coln(filename, groupname, save_figures=args.savefigs)


    plt.show()
    
