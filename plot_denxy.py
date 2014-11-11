
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import ticker, use

# for log-scale contour plots
from matplotlib import ticker
sublevs = 10**np.linspace(0,1,3,endpoint=False)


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

#
print "making arrays"
r = np.linspace(r0/rp,rt/rp,nr)
phi = np.linspace(0,2*np.pi,nphi)
rt = np.arange(0,r[0],0.1)
rnew = np.hstack([rt,r])
phinew = phi+(phi[1]-phi[0])/2
Phinew,Rnew = np.meshgrid(phinew,rnew)

# read in data (assumes C-ordered writing)
print "reading data"
data = np.loadtxt('./data/results_cell_nut.txt')
print "reshaping data"
res_n = data[:,0].reshape((nr,ntheta,nphi))
res_u = data[:,1:4].flatten().reshape((nr,ntheta,nphi,3))
res_t = data[:,7:].flatten().reshape((nr,ntheta,nphi,4))

#
sublevs = 10**np.linspace(0,1,6,endpoint=False)
ntheta_plot = 10

print "starting to plot"

#


nz = np.zeros([rt.size,nphi])
nt = np.vstack([nz,res_n[:,10,:]])

nt[nt<1.0e-6*np.amax(nt)] = 0.0

fig, ax = plt.subplots(subplot_kw=dict(projection='polar'))
c = ax.contourf(Phinew,Rnew,nt,locator=ticker.LogLocator(subs=sublevs))
plt.colorbar(c)

plt.savefig('denxy.eps')

#plt.show()
