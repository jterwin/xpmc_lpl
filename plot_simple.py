

import numpy as np
import matplotlib.pyplot as plt

# read run parameters
f = open('./data/results_params.txt')
nr, ntheta, nphi = map(int,f.readline().split())
r0, rt = map(float,f.readline().split())
nx, ny, nz = map(int,f.readline().split())
xmin, xmax, ymin, ymax, zmin, zmax = map(float,f.readline().split())
nv = int(f.readline())
vmax = float(f.readline())
f.close()

vt0 = 9832.56e0
T0 = 11627.85e0
n0 = 9.2917e13
rp = 96477180.0
lam0 = 5.542


r = np.linspace(r0,rt,nr)
phi = np.linspace(0,2*np.pi,nphi)


# read in data (assumes C-ordered writing)
data = np.loadtxt('./data/results_cell_nut.txt')
res_n = data[:,0].reshape((nr,ntheta,nphi))
res_u = data[:,1:4].flatten().reshape((nr,ntheta,nphi,3))
res_t = data[:,7:].flatten().reshape((nr,ntheta,nphi,4))

res_n[np.isnan(res_n)] = 0.0
res_u[np.isnan(res_u)] = 0.0
res_t[np.isnan(res_t)] = 0.0



indt = np.ceil(ntheta/2.0)

print np.zeros((10,nphi)).shape
print res_n[:,indt,:].shape
res = np.vstack([np.zeros((10,nphi)),res_n[:,indt,:]])

rt = np.hstack([np.linspace(0,r0/rp,10),r/rp])

R,Phi = np.meshgrid(rt,phi)
fig, ax = plt.subplots(subplot_kw=dict(projection='polar'))
ax.contourf(R,Phi,res.T)





"""
# velocity histograms
hist_vi = np.loadtxt('./data/results_cell_hist_vi.txt')
print hist_vi.shape
hist_vi = hist_vi.flatten().reshape((nr,ntheta,nphi,3,nv))

hist_vi[np.isnan(hist_vi)] = 0.0
hist_vi_avgd = np.average(np.average(hist_vi,axis=2),axis=1)

print vmax, nv
dv = 2.0*vmax/nv
vi = np.linspace(-vmax,vmax,nv) + dv/2.0

mbv = 1/(np.sqrt(2.0*np.pi)*vt0)*np.exp(-0.5*(vi/vt0)**2)

fig, ax = plt.subplots()
R,Vi = np.meshgrid(r,vi)
print R.shape, Vi.shape, hist_vi_avgd.shape
ax.contourf(R.T, Vi.T, hist_vi_avgd[:,0,:])
"""



'''
fig, axs = plt.subplots(ncols=3,sharey=True,sharex=True)
for ir in range(nr):
    for ii in range(3):
         axs[ii].semilogy(vi/vt0,hist_vi_avgd[ir,ii,:])

for ii in range(3):
    axs[ii].semilogy(vi/vt0,1/(np.sqrt(2.0*np.pi)*vt0)*np.exp(-0.5*(vi/vt0)**2),'k--')

axs[0].set_ylim([1e-10,1e-4])
axs[0].set_xlim([-10,10])
axs[0].set_xlabel(r'$v_r/v_{T0}$')
axs[1].set_xlabel(r'$v_\theta/v_{T0}$')
axs[2].set_xlabel(r'$v_\phi/v_{T0}$')
fig.suptitle('velocity histogram')
'''

"""
fig, ax = plt.subplots()


res_n_avgd = np.average(np.average(res_n,axis=2),axis=1)
res_u_avgd = np.average(np.average(res_u,axis=2),axis=1)
res_t_avgd = np.average(np.average(res_t,axis=2),axis=1)

'''
ax.semilogy(r/rp, res_n_avgd[:]/n0)
ax.semilogy(r/rp, np.exp(-lam0*(1.0-r0/r[:])), 'k--' )
ax.semilogy(r/rp, (r0/r[:])**2, 'b--' )
'''
ax.loglog(r/rp, res_n_avgd[:]/n0)
ax.loglog(r/rp, (r0/r[:])**2, 'b--' )
ax.set_title('density')



fig, ax = plt.subplots()

ax.plot(r/rp, res_u_avgd[:,0]/vt0, label=r'$v_r$')
ax.plot(r/rp, res_u_avgd[:,1]/vt0, label=r'$v_\theta$')
ax.plot(r/rp, res_u_avgd[:,2]/vt0, label=r'$v_\phi$')

ax.set_title('bulk velocity')
ax.legend()




fig, ax = plt.subplots()

ax.plot(r/rp, res_t_avgd[:,0]/T0, label=r'$T_r$')
ax.plot(r/rp, res_t_avgd[:,1]/T0, label=r'$T_\theta$')
ax.plot(r/rp, res_t_avgd[:,2]/T0, label=r'$T_\phi$')
ax.plot(r/rp, res_t_avgd[:,3]/T0, label=r'$T_{tr}$')

ax.set_title('temperature')
ax.legend()
"""



plt.show()
