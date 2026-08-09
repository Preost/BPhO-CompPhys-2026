# TASK #9. Compton scattering.
'''Plot the following against photon scattering angle theta:
   - fractional wavelength shift delta-lambda/lambda, 
   - electron recoil speed v 
   - electron recoil angle phi'''
# EXTENSION implement binding energy for hydrogen as tax on electron?

import numpy as np
import matplotlib.pyplot as plt
from constants import h, e, me, c

fig,ax = plt.subplots(2,2,layout="constrained",figsize=(6,6), num='Task 9 — Compton Scattering')
fig.suptitle("Compton Scattering: Various against Photon scattering angle θ")

def plots(energy):
    tdata = np.linspace(0.01,np.pi,400) #0.01 to avoid divide by zero
    l = h * c/(energy*1000*e)
    dll = h*(1-np.cos(tdata))/(me*c)
    ldata = dll / l #TODO checkthis - should it be >1?
    vdata = (1-((me*c**2)/((h*c/l)-(h*c/(dll+l))+(me*c**2)))**2)**0.5
    pdata = np.arctan(1/((1+h/(me*c*l))*np.tan(tdata/2)))
    ax[0,0].plot(tdata,ldata, label=f'{energy}keV')
    ax[0,1].plot(tdata,vdata, label=f'{energy}keV')
    ax[1,0].plot(tdata,pdata, label=f'{energy}keV')

photon_energies = [50, 100, 200, 500, 1000]
for energy in photon_energies:
    plots(energy)

for a in [ax[0,0],ax[0,1],ax[1,0]]:
    a.set_xlabel("θ / radians")
    a.set_xticks([0,np.pi/6,np.pi/3,np.pi/2, 2*np.pi/3, 5*np.pi/6, np.pi])
    a.set_xticklabels([0,"π/6","π/3","π/2", "2π/3", "5π/6", "π"])
    a.set_xlim([0,np.pi])
    a.set_ylim(bottom=0)
    a.grid()

ax[0,0].set_ylabel("Δλ/λ")
ax[0,1].set_ylabel("Electron Recoil Speed v/c")
ax[1,0].set_ylabel("Electron angle ϕ / radians")
ax[1,0].set_yticks([0,np.pi/6,np.pi/3,np.pi/2])
ax[1,0].set_yticklabels([0,"π/6","π/3","π/2"])
ax[1,0].set_ylim(top=np.pi/2)
ax[1,1].axis("off")
ax[1,1].legend(*ax[0,0].get_legend_handles_labels(), loc="center")

plt.show()
