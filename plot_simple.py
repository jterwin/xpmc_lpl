

import numpy as np
import matplotlib.pyplot as plt

# read run parameters
f = open('./data/results_params.txt')
nr, ntheta, nphi = map(int,f.readline().split())
r0, rt = map(float,f.readline().split())
nv = int(f.readline())
vmax = float(f.readline())
f.close()

vt0 = 9832.56e0
T0 = 11627.85e0
n0 = 9.2917e13
rp = 96477180.0
lam0 = 5.542

print nr, ntheta, nphi


data = np.loadtxt('./data/results_cell_nut.txt')
res_n = data[:,0].reshape((nr,ntheta,nphi),order='C')
res_u = data[:,1:4].T.reshape((3,nr,ntheta,nphi),order='C')
res_t = data[:,7:].T.reshape((4,nr,ntheta,nphi),order='C')
print res_n.shape

r = np.linspace(r0,rt,nr)


fig, ax = plt.subplots()
#print ax.get_color_cycle()
#for it in range(ntheta):
#    for ip in range(nphi):
#        ax.semilogy(r/r0, res_n[:,it,ip]/n0)

ax.semilogy(r/r0, np.average(np.average(res_n,axis=2),axis=1)/n0)
ax.semilogy(r/r0, np.exp(-lam0*(1.0-r[0]/r[:])), 'k--' )

ax.set_title('density')


'''
fig, ax = plt.subplots()
#print ax.get_color_cycle()
for ix in range(nx):
    for iy in range(ny):
        ax.plot(z/zmin, res_u[0,ix,iy,:]/vt0,'r',label=r'$v_x$')
        ax.plot(z/zmin, res_u[1,ix,iy,:]/vt0,'g',label=r'$v_y$')
        ax.plot(z/zmin, res_u[2,ix,iy,:]/vt0,'b',label=r'$v_z$')
ax.set_title('bulk velocity')
ax.legend()
'''

'''
fig, ax = plt.subplots()
#print ax.get_color_cycle()
for ix in range(nx):
    for iy in range(ny):
        ax.plot(z/zmin, res_t[0,ix,iy,:]/T0,'r',label=r'$T_x$')
        ax.plot(z/zmin, res_t[1,ix,iy,:]/T0,'g',label=r'$T_y$')
        ax.plot(z/zmin, res_t[2,ix,iy,:]/T0,'b',label=r'$T_z$')
        ax.plot(z/zmin, res_t[3,ix,iy,:]/T0,'k',label=r'$T_{tr}$')
ax.set_title('temperature')
ax.legend()
'''




'''
hist_vi = np.loadtxt('./data/results_cell_hist_vi.txt')
print hist_vi.shape
hist_vi = hist_vi.T.reshape((nv,3,nx,ny,nz),order='F')

print vmax, nv
dv = 2.0*vmax/nv
vi = np.linspace(-vmax,vmax,nv) + dv/2.0

fig, axs = plt.subplots(ncols=3,sharey=True,sharex=True)

for ix in range(nx):
    for iy in range(ny):
        for iz in range(0,nz,20):
            for ii in range(3):
                axs[ii].semilogy(vi/vt0,hist_vi[:,ii,ix,iy,iz])

for ii in range(3):
    axs[ii].semilogy(vi/vt0,1/(np.sqrt(2.0*np.pi)*vt0)*np.exp(-0.5*(vi/vt0)**2),'k--')

axs[0].set_ylim([1e-10,1e-4])
axs[0].set_xlim([-10,10])
axs[0].set_xlabel(r'$v_x/v_{T0}$')
axs[1].set_xlabel(r'$v_y/v_{T0}$')
axs[2].set_xlabel(r'$v_z/v_{T0}$')
fig.suptitle('velocity histogram')
#fig.tight_layout()
'''






plt.show()
