# TASK #9. Compton scattering.
'''Plot the following against photon scattering angle theta:
   - fractional wavelength shift delta-lambda/lambda, 
   - electron recoil speed v 
   - electron recoil angle phi'''
# EXTENSION implement binding energy for hydrogen as tax on electron?

import numpy as np
import matplotlib.pyplot as plt

h = 6.63e-34
e = 1.60e-19
me = 9.11e-31
c = 299792458

fig,ax = plt.subplots(2,2,layout="constrained",figsize=(6,6), num='Task 9 — Compton Scattering')
def plots(pE):
    ldata,tdata,vdata,pdata = [],[],[],[]
    l = h * c/(pE*1000*e)
    theta = 0.01
    while theta < np.pi:
        tdata.append(theta)
        dll = h*(1-np.cos(theta))/(me*c)
        ldata.append(dll/l)
        # vdata.append((1-(me*c**2)/(h*c/l - h*c/(dll+l)+ me*c**2))**0.5)
        vdata.append((1-((me*c**2)/((h*c/l)-(h*c/(dll+l))+(me*c**2)))**2)**0.5)
        try:
            pdata.append(np.arctan(1/((1+h/(me*c*l))*np.tan(theta/2)))) # NOTE this has a divide by 0 but it seems to run anyway - will fix later
        except:
            pdata.append(inf)
        theta+=0.01

    ax[0,0].plot(tdata,ldata, label=f'{pE}keV')
    ax[0,1].plot(tdata,vdata, label=f'{pE}keV')
    ax[1,0].plot(tdata,pdata, label=f'{pE}keV')

pEs = [50, 100, 200, 500, 1000]
for energy in pEs:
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
fig.suptitle("Compton Scattering: Various against Photon scattering angle θ")

plt.show()
