from __future__ import division, absolute_import, print_function, unicode_literals

import numpy as np
import matplotlib.pyplot as plt
#from matplotlib.animation import FuncAnimation
import matplotlib.animation as animation
from matplotlib.colors import LogNorm, Normalize
import h5py

sigma = 2.0e-23

print("startran: column densities in yz plane")
    
with h5py.File('restart.h5', 'r') as f:
    R_planet = f.attrs['R_planet']
    R_star = f.attrs['R_star']
    R_orbit = f.attrs['R_orbit']
    
    y = f['startran/y']/R_planet
    z = f['startran/z']/R_planet
    
    ntrans = f['startran/ntrans'].value
    theta   = f['startran/theta'][:]/R_planet
    ypos   = f['startran/ypos'][:]/R_planet
    zpos   = f['startran/zpos'][:]/R_planet
    colnyz = f['startran/colnyz'][:,:,:]



#
#
#
Ny = len(y)
Nz = len(z)


# setup star intensity
Istar = np.zeros((Nz-1,Ny-1))

for iy in range(Ny-1):
    for iz in range(Nz-1):
        if (( (y[iy]+y[iy+1])**2+(z[iz]+z[iz+1])**2)**0.5 < 2.0*R_star/R_planet):
            Istar[iz,iy] = 1.0


# set up figure
fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
pcm = ax.pcolormesh(y, z, Istar, cmap='gray')
fig.colorbar(pcm, ax=ax)

# init to unatenuated star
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

    print(it, np.sum(Ispt)/np.sum(Istar))

    pcm.set_array(Ispt.ravel())
    pcm.changed()
    return pcm,


    
    
#anim = FuncAnimation(fig, animate, frames=ntrans, init_func=init,
#                                   interval=200, blit=False, repeat=True)
anim = animation.FuncAnimation(fig, animate, frames=ntrans, init_func=init,
                                   interval=200, blit=False, repeat=True)

anim.save('trans_anim.mp4')
anim.save('trans_anim.gif', writer='imagemagick', fps=15)

plt.show()
