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
pk = fig.add_subplot()

temps = [3000,4000,5000,6000]

def planck(T):
    w_data = []
    i_data = []
    for w in range(10, 2500, 10):
        w_data.append(w)
        eterm = (h*c)/((w * 10**-9)*kB*T)
        i = ((2*h*c**2)/(w * 10**-9)**5) * (1/(math.exp(eterm)-1))
        i_data.append(i)
    pk.plot(w_data, i_data, label = f'{T}K')

for i in temps:
    planck(i)

pk.legend() #huh? need to find syntax for this I guess
pk.set_title(f"Planck Spectrum for T(K)={temps}")
pk.set_ylabel("Spectral radiance / Wm^-2")
pk.set_xlabel("Wavelength / nm")

plt.xlim([0,2500])
plt.ylim([0,3.5e13])
plt.grid()
plt.show()
