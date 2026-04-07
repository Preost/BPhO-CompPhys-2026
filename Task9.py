# TASK #9. Compton scattering.
'''Plot the following against photon scattering angle theta:
    fractional wavelength shift delta-lambda/lambda, 
    electron recoil speed v 
    electron recoil angle phi'''

h = 6.63e-34
e = 1.60e-19
me = 9.11e-31
c = 299792458
# l = 1e-13 #nb not a constant just a picked wavelength value
photone = 500000 * e
l = h * c / photone
import numpy as np
import matplotlib.pyplot as plt

# ACTUAL FORMULAE  https://en.wikipedia.org/wiki/Compton_scattering
# TODO: extension - implement binding energy for hydrogen as tax on electron
''' 
GRAPH 1: delta-lambda/lambda = l2 - l1 = h(1-cos(theta))/(me*c)
GRAPH 2: me*ve = h(1/l1 - 1/l2) = h/l*(1 - 1/(1+dl/l))
            ve = h/(me*l) * (1 - 1/(1 + dl/l))
GRAPH 3: cot(phi) = (1 + (h)/(me*c*l))tan(theta/2)
'''
fig,ax = plt.subplots(1,3,layout="constrained",figsize=(9,3))

ldata,tdata,vdata,pdata = [],[],[],[]
theta = 0
while theta < np.pi:
    tdata.append(theta)
    dll = h*(1-np.cos(theta))/(me*c)
    ldata.append(dll)
    # vdata.append((h/me*l) * (1-1/(1+dll)))
    v =(1-(me*c**2)/(h*c/l - h*c/(dll+l)+ me*c**2))
    vdata.append(v)
    try:
        pdata.append(np.arctan(1/((1+h/(me*c*l))*np.tan(theta/2)))) # yes this has a divide by 0 but it seems to run anyway - will fix later
    except:
        pdata.append(inf)
    theta+=0.01

ax[0].plot(tdata,ldata)
ax[1].plot(tdata,vdata)
ax[2].plot(tdata,pdata)

for a in ax:
    a.set_xlabel("θ / radians")
    a.set_xticks([0,np.pi/6,np.pi/3,np.pi/2, 2*np.pi/3, 5*np.pi/6, np.pi])
    a.set_xticklabels([0,"π/6","π/3","π/2", "2π/3", "5π/6", "π"])
    a.set_xlim([0,np.pi])
    a.grid()

ax[0].set_ylabel("Δλ/λ")
ax[1].set_ylabel("v / ms^-1")
ax[2].set_ylabel("electron angle ϕ / radians")
ax[2].set_yticks([0,np.pi/6,np.pi/3,np.pi/2])
ax[2].set_yticklabels([0,"π/6","π/3","π/2"])

ax[0].set_ylim([0,ldata[-1]])
ax[1].set_ylim([0,vdata[-1]])
ax[2].set_ylim([0,np.pi/2])

fig.suptitle("Compton Scattering: Various against Photon scattering angle θ")

plt.show()
