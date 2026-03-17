# Black Body radiation spectrum
'''Plot the Planck 'Black Body radiation' spectrum for 
several temperatures, and also plot Einstein's model of
molar heat capacity of solids vs temperature for various 
atomic crystals such as gold, copper, iron.'''
import math
import matplotlib.pyplot as plt
import numpy as np
h = 6.62607015e-34
kB = 1.380649e-23
R = 8.314

fE = {"Au": 0.2855e13,
      "Cu": 0.5769e13,
      "Ti": 0.7054e13,
      "Al": 0.7188e13,
      "Fe": 0.7893e13,
      "Si": 1.0832e13,
      "C": 3.7451e13}

fig = plt.figure()
ax = fig.add_subplot()
ax.set_title('Einstein Model of Solid Heat Capacity')
ax.set_xlabel('Temperature (K)')
ax.set_ylabel('Molar Heat Capacity (Jmol-1K-1)')
def einstein(element):
    T_data = []
    C_data = []
    for T in range(5, 800, 5):
        x = (h*fE[element])/(kB*T)
        try:
            term = ((math.exp(x)-1)**2) 
        except OverflowError:
            continue
        C = 3*R*(math.exp(x)*x**2)/term
        C_data.append(C)
        T_data.append(T)
    ax.plot(T_data, C_data, label = element)

for element in fE:
    einstein(element)
ax.legend()
plt.show()