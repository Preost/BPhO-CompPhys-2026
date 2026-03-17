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
compound = h*c/kB
# part 1: Planck
fig = plt.figure()
pk = fig.add_subplot()
temps = [3000,4000,5000,6000]

def planck(T):
    w_data = []
    i_data = []
    for w in range(10, 2500, 10):
        w_data.append(w)
        i = ((2*h*c**2)/(w * 10**-9)**5) * (1/(math.exp(compound/((w * 10**-9)*T))-1))
        i_data.append(i)
    pk.plot(w_data, i_data, label = f'{T}K')

for i in temps:
    planck(i)

pk.legend()
pk.set_title(f"Planck Spectrum")
pk.set_ylabel("Spectral radiance / Wm^-2")
pk.set_xlabel("Wavelength / nm")
pk.set_xlim([0,2500])
pk.set_ylim(bottom=0)

fig2 = plt.figure()
es = fig2.add_subplot()

R = 8.314
fE = {"Au": 0.2855e13,
      "Cu": 0.5769e13,
      "Ti": 0.7054e13,
      "Al": 0.7188e13,
      "Fe": 0.7893e13,
      "Si": 1.0832e13,
      "C": 3.7451e13}

for element in fE:
    T_data = []
    C_data = []
    for T in range(5, 800, 5):
        x = (h*fE[element])/(kB*T)
        try:
            term = ((math.exp(x)-1)**2) 
        except OverflowError:
            break
        C = 3*R*(math.exp(x)*x**2)/term
        C_data.append(C)
        T_data.append(T)
    if element == 'C':
        print(C_data)
    es.plot(T_data, C_data, label = element)

es.legend()
plt.show()
