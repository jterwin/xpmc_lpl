from __future__ import print_function, division

import numpy as np
import matplotlib.pyplot as plt


# open ssi file and convert to photons per cm^2 per sec
ssi = np.loadtxt('SSI_2015_03_17.txt', delimiter=',', skiprows=1, usecols=(1,2,))
hc = 6.626095e-34*299792458.0
ssi[:,1] = ssi[:,1]/(hc/(ssi[:,0]*1e-9))*1e-4

# open full solar value
full_solar = np.loadtxt('full_solar.dat', skiprows=1)


indssi = np.argmax(ssi[:,0] > 105) 
print( indssi )
print(ssi[:indssi,0])

indfs = np.argmax(full_solar[:,0] >= 105)
print( indfs )
print(full_solar[indfs:,0])

for i in range(indssi):
    print("%12.4f%12.4f%14.4e"%(ssi[i,0]-0.5, ssi[i,0]+0.5, ssi[i,1]))

for i in range(indfs,len(full_solar[:,0])):
    print("%12.4f%12.4f%14.4e"%(full_solar[i,0], full_solar[i,1], full_solar[i,2]))

if True:
    fig, ax = plt.subplots()
    ax.plot(full_solar[:,0], full_solar[:,2], 'b')
    ax.plot(full_solar[:,0], full_solar[:,2]/(full_solar[:,1]-full_solar[:,0]), 'b--')
    ax.plot(ssi[:,0], ssi[:,1], 'g')

    ax.set_yscale('log')

    plt.show()
