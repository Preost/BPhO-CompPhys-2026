# Black Body radiation spectrum
'''Plot the Planck 'Black Body radiation' spectrum for 
several temperatures, and also plot Einstein's model of
molar heat capacity of solids vs temperature for various 
atomic crystals such as gold, copper, iron.'''

import math
import matplotlib.pyplot as plt
import numpy as np
h = 6.62607015e-34
c = 299792458
kB = 1.380649e-23

fig = plt.figure()
ax = fig.add_subplot()
ax.set_xlabel("Wavelength (nm)")
ax.set_ylabel("Irradiance (Wm-2)")
ax.set_title("Solar Irradiance against Wavelength")
def planck(T):
    w_data = []
    i_data = []
    for w in range(10, 2500, 10):
        w_data.append(w)
        wm = w * 10**-9
        eterm = (h*c)/(wm*kB*T)
        i = ((2*h*c**2)/wm**5) * (1/(math.exp(eterm)-1))
        i_data.append(i)
    ax.plot(w_data, i_data, label = f'{T}K')
    
T_list = [3000, 4000, 5000, 6000]
for T in T_list:
    planck(T)
ax.legend()
plt.show()
