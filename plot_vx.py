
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


vs = np.linspace(-vmax,vmax,nv)

res_vx = np.loadtxt('./data/results_hist_vx.txt')


fig, ax = plt.subplots()
ax.semilogy(vs/vt0,res_vx)
ax.semilogy(vs/vt0,1/np.sqrt(2.0*np.pi)*np.exp(-0.5*(vs/vt0)**2),'k--')


plt.savefig('hist_vx.eps')
#plt.show()

