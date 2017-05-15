from __future__ import division, absolute_import, print_function, unicode_literals

import numpy as np
import matplotlib.pyplot as plt

from scipy import constants
from scipy.special import wofz
from scipy.interpolate import interp1d

import h5py

def voigt(x, gamma, sigma):
    z = (x + 1j*gamma)/(np.sqrt(2.0)*sigma)
    return wofz(z).real/(np.sqrt(2.0*np.pi)*sigma)


pi = np.pi
e = constants.value('elementary charge')
eps_0 = constants.value('electric constant')
m_e = constants.value('electron mass')
c = constants.value('speed of light in vacuum')
k_b = constants.value('Boltzmann constant')
m_H = 1.00794*constants.value('atomic mass constant')
h = constants.value('Planck constant')

print('\n')
print('e = {:.3e} C'.format(e))
print('eps_0 = {:.3e} kg^-1 m^-3 s^2 C^2'.format(eps_0))
print('m_e = {:.3e} kg'.format(m_e))
print('c = {:.3e} m s^-1'.format(c))

lam0 = 1215.67e-10
nu0 = c/lam0
print(lam0, nu0)

f0 = 4.164e-1
A0 = 6.265e8
Tr = 10000.


dv_D = np.sqrt(2*k_b*Tr/m_H)
dnu_D = dv_D*nu0/c
dlam_D = dv_D*lam0/c
print(dv_D, dnu_D, dlam_D)

print("dlam_D = {:.3e} m ".format(dlam_D))

sigma_0 = (e**2*lam0**2)/(4*eps_0*m_e*c**2)*f0/(np.sqrt(pi)*dlam_D)
sigma_v0 = e**2*f0/(4*eps_0*m_e*c)*lam0


print(e**2*f0/(4*eps_0*m_e*c), e**2*f0/(4*eps_0*m_e*c)*lam0, e**2*f0*lam0**2/(4*eps_0*m_e*c**2) ) #/(np.sqrt(pi)*dlam_D))
print("sigma_0 = {:.3e} m^2".format(sigma_0))

print("stimulate emmission correction: ", 1-np.exp(-h*nu0/k_b/Tr))

# lorentz broadening parameter
gamma = A0/(4*pi)
#dv_A = gamma*lam0**2/c
dv_A = gamma*lam0
gamma_L = gamma*lam0
print("gamma_L = {:.3e} m s^-1".format(dv_A))


if False:
    # the grid coming in from the sim
    vt = np.sqrt(k_b*Tr/m_H)
    vmin, vmax = np.array((-vt,vt))*22.0    # to 200 km s^-1
    #vmin, vmax = np.array((-vt,vt))*45.4    # to 1214 Angstrom
    lam_min = lam0/(1+vmin/c)
    lam_max = lam0/(1+vmax/c)
    print("vmax/vt = {:.3e}".format(vmax/vt))

    # the data coming in from the sim
    v = np.linspace(vmin, vmax, 100)
    vc = 0.5*(v[:-1]+v[1:])
    coln = 1e0
    colnv = coln*1/(np.sqrt(2.0*pi)*vt)*np.exp(-vc**2/(2.0*vt**2))



    # different analytic line profiles
    f_D = 1/(np.sqrt(2.0*pi)*vt)*np.exp(-vc**2/(2.0*vt**2))
    f_L = (dv_A/pi)/(vc**2+dv_A**2)
    f_V = voigt(vc, dv_A, vt)

    # note the sum of f_L is not unity as the peak is too thin to resolve
    # to compute integral should use CDF in bins instead
    #print(1.0-np.sum(f_D)*(v[1]-v[0]), np.sum(f_L)*(v[1]-v[0]), 1.0-np.sum(f_V)*(v[1]-v[0]))


    # numerical convolution to compute voigt function
    # integration in each bin uses the CDF of the Lorentzian: arctan((x-x0)/gamma_L)
    f_num = np.zeros(len(vc))
    for iv in range(len(vc)):
        f_num[iv] = sigma_v0*np.sum(colnv[:]*(np.arctan((v[1:]-vc[iv])/dv_A) - np.arctan((v[:-1]-vc[iv])/dv_A)))/pi


    # plot the results
    fig, ax = plt.subplots()
    ax.plot(vc/1e3, coln*sigma_v0*f_D, label = 'doppler')
    ax.plot(vc/1e3, coln*sigma_v0*f_L, label='lorentz')
    ax.plot(vc/1e3, coln*sigma_v0*f_V, label='voigt')
    ax.plot(vc/1e3, f_num, '--', label='numerical')

    ax.set_yscale('log')
    ax.set_ylim(1e-24,1e-14)
    ax.set_xlabel('velocity (km s$^{-1}$)')
    ax.set_ylabel('$\sigma(v)$ (m$^{3} s$^{-1}$)')
    ax.legend()

    # set up second x-scale using lambda (in Angstrom)
    ax2 = ax.twiny()
    ax2.set_xlim(lam_min/1e-10, lam_max/1e-10)
    ax2.set_xlabel('Wavelength ($\AA$)')

    fig.subplots_adjust(top=0.85)
    fig.suptitle('Comparing different line profiles')



if False:
    lamin1, lamin2, fluxin_int = np.loadtxt('../data/solar_uv.dat', unpack=True)
    laminc = 0.5*(lamin1+lamin2)
    fluxin = fluxin_int/(lamin2-lamin1)
    
    lamc = lam0/(1+vc/c)
    f = interp1d(laminc, fluxin, kind='cubic')
    fluxc = f(lamc/1e-9)
    
    fig, ax = plt.subplots()
    ax.plot(lamc/1e-9, fluxc)
    ax.plot(laminc, fluxin, 'o')
    ax.set_yscale('log')
    ax.set_xlim(lam_min/1e-9, lam_max/1e-9)



if True:
    #filename = 'restart.h5'
    #groupname = 'final'

    filename = 'tommi.h5'
    groupname = '/'
    
    #filename = 'tests.h5'
    #groupname = 'xvdf_3b'

    print(filename+"/"+groupname)
    
    f = h5py.File(filename, 'r')
    g = f[groupname]
    
    R_planet = g.attrs['R_planet']
    R_star = g.attrs['R_star']
    R_orbit = g.attrs['R_orbit']
    
    y = g['staryz/y']/R_planet
    z = g['staryz/z']/R_planet
    v = g['staryz/v'][:]
    
    coln = g['staryz/coln'][:,:]   #z,y
    colnv = g['staryz/colnv'][:,:,:]  #z,y,v


    yc = (y[1:]+y[:-1])/2
    zc = (z[1:]+z[:-1])/2
    vc = (v[1:]+v[:-1])/2
    print(v[0],v[-1])
        
    ny = len(yc)
    nz = len(zc)
    nv = len(vc)
    print(ny, nz, nv)

    dv = (v[1]-v[0])

    iy1 = np.searchsorted(y, 1.0)
    iy2 = np.searchsorted(y, 2.0)
    iy4 = np.searchsorted(y, 4.0)
    
    iz = int(nz/2)
    print(iz, iy1, iy2, iy4)
    print(yc[iy1], zc[iz])

    sigma_v0 = e**2*f0/(4*eps_0*m_e*c)*lam0
    vt = np.sqrt(k_b*10000/m_H)
    f_v = np.exp(-0.5*(vc/vt)**2)/(vt*np.sqrt(2.0*pi))
    print(sigma_v0, vt, f_v.max())

    fig, ax = plt.subplots()
    ax.plot(vc/1e3, colnv[iz,iy1,:]/coln[iz,iy1], 'C0', label='$N_v/N$')
    ax.plot(vc/1e3, colnv[iz,iy2,:]/coln[iz,iy2], 'C0--')
    ax.plot(vc/1e3, colnv[iz,iy4,:]/coln[iz,iy4], 'C0:')
    ax.plot(vc/1e3, f_v, 'C1', label='$f_D$')
    
    ax.set_yscale('log')
    ax.legend()
    ax.set_xlabel('$v$ (km s$^{-1}$)')
    ax.set_ylabel('(m s$^{-1}$)$^{-1}$')
    ax.set_ylim(1e-24,1e-4)

    
    fig, ax = plt.subplots()
    ax.plot(vc/1e3, sigma_v0*colnv[iz,iy1,:], 'C0', label='$\sigma_{v0} N_v$')
    ax.plot(vc/1e3, sigma_v0*coln[iz,iy1]*f_v, 'C1', label='$\sigma_{v0} N f_v$')
    ax.plot(vc/1e3, sigma_v0*colnv[iz,iy2,:], 'C0--')
    ax.plot(vc/1e3, sigma_v0*coln[iz,iy2]*f_v, 'C1--')
    ax.plot(vc/1e3, sigma_v0*colnv[iz,iy4,:], 'C0:')
    ax.plot(vc/1e3, sigma_v0*coln[iz,iy4]*f_v, 'C1:')
    
    ax.set_yscale('log')
    ax.set_ylim(1e-8,1e8)
    ax.legend()
    ax.set_xlabel('$v$ (km s$^{-1}$)')
    ax.set_ylabel('$\\tau_v$')


    fig, ax = plt.subplots()
    ax.plot(yc, coln[iz,:])

    ax.axvline(-1.0, color='k')
    ax.axvline(1.0, color='k')
    ax.set_yscale('log')


    




plt.show()






