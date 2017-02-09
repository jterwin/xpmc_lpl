from __future__ import division, absolute_import, print_function, unicode_literals

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
import h5py


save_figures = True



print("startran: column densities in yz plane")
    
with h5py.File('restart.h5', 'r') as f:
    R_planet = f.attrs['R_planet']
    R_star = f.attrs['R_star']
    R_orbit = f.attrs['R_orbit']
    
    y = f['startran/y']/R_planet
    z = f['startran/z']/R_planet
    
    ntrans = f['startran/ntrans'].value
    theta   = f['startran/theta'][:]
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

fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
pc = ax.pcolormesh(y, z, Istar, cmap='gray')
fig.colorbar(pc, ax=ax)


Isp_sum = np.zeros(ntrans)
Ispt_sum = np.zeros(ntrans)

IM_Isp = []
IM_Ispt = []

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
    Ispt = Isp*np.exp(-colnyz[it,:,:]*1e-23)
    Ispt_sum[it] = np.sum(Ispt)

    if False:
        fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
        pc = ax.pcolormesh(y, z, Isp, cmap='gray')
        fig.colorbar(pc, ax=ax)
        
    if False:
        fig, ax = plt.subplots(subplot_kw=dict(aspect='equal'))
        pc = ax.pcolormesh(y, z, Ispt, cmap='gray')
        fig.colorbar(pc, ax=ax)



w = 2*np.pi/(3.52*24*3600)
time = theta/w


fig, ax = plt.subplots()
ax.plot(time, Isp_sum/np.sum(Istar), label='planet core')
ax.plot(time, Ispt_sum/np.sum(Istar), label='atmosphere')

ax.set_xlabel('time of transit (s)')
ax.set_title('Approx transmission during transit')


plt.savefig('trans_vs_time.png')

plt.show()
