
import numpy as np
import matplotlib.pyplot as plt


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



r = np.linspace(r0,rt,nr)

x = np.linspace(xmin,xmax,nx)/rp
y = np.linspace(ymin,ymax,ny)/rp
XX,YY = np.meshgrid(x,y)


res_nxy = np.loadtxt('./data/results_col_xy.txt')

res_nxy[((XX**2+YY**2)<1.0).T.flatten()] = 0.0
res_nxy[res_nxy<np.amax(res_nxy)*1e-8] = 0.0


fig, ax = plt.subplots()
c = ax.contourf(XX,YY,res_nxy.reshape((nx,ny)).T,locator=ticker.LogLocator(subs=sublevs))
plt.colorbar(c)

t = np.linspace(0,6.3)
ax.plot(73.6*np.cos(t)-73.6,73.6*np.sin(t),'k--')

plt.savefig('colxy.eps')
#plt.show()
