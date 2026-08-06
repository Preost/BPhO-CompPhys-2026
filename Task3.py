# Black Body radiation spectrum
'''Plot the Planck 'Black Body radiation' spectrum for 
several temperatures, and also plot Einstein's model of
molar heat capacity of solids vs temperature for various 
atomic crystals such as gold, copper, iron.'''

import matplotlib.pyplot as plt
import numpy as np
from constants import h, c, kB, R
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

# PART 1: Planck Spectrum --------------------

fig = plt.figure(num="Task 3 — Blackbody Radiation and Einstein's model of Molar Heat Capacity",  figsize = (9,4), layout = "constrained")
pk = fig.add_subplot(121)
pk.set_title("Planck Spectrum")
pk.set_ylabel("Spectral radiance / Wm⁻² /nm")
pk.set_xlabel("Wavelength / nm")

temps = [3000,4000,5000,6000]

for T in temps:
    w_data = []
    i_data = []
    for w in range(10, 2500, 10):
        w_data.append(w)
        i_data.append(((2*h*c**2)/((w*1e-9)**5)) * (1/(np.exp((h*c)/(w*1e-9*kB*T))-1)) / (np.pi * 1e9)) # FIXME this is a factor off from French's NOTE quick patch applied (the pi and 1e9)
    pk.plot(w_data, i_data, label = f'{T}K')

pk.set_xlim([0,2500])
pk.set_ylim(bottom=0)
pk.legend()

# PART 2: Einstein ------------------------------

es = fig.add_subplot(122)
es.set_title('Einstein Model of Solid Heat Capacity')
es.set_xlabel('Temperature / K')
es.set_ylabel('Molar Heat Capacity / Jmol⁻¹K⁻¹')

fE = {"Au": 0.2855e13,
      "Cu": 0.5769e13,
      "Ti": 0.7054e13,
      "Al": 0.7188e13,
      "Fe": 0.7893e13,
      "Si": 1.0832e13,
      "C" : 3.7451e13}

DP_limit = 3*R #NOTE Approximation - trying to change that results in a rabbit-hole
es.plot([0,1000],[DP_limit, DP_limit], "0.8", linestyle="--", linewidth = 0.4)

for element in fE:
    T_data = []
    C_data = []
    for T in range(5, 900, 5):
        x = (h*fE[element])/(kB*T)
        try:
            term = ((np.exp(x)-1)**2) 
        except OverflowError:
            continue
        C = 3*R*(np.exp(x)*x**2)/term
        C_data.append(C)
        T_data.append(T)
    es.plot(T_data, C_data, label = element)

es.set_xlim([0,800])
es.set_ylim(bottom=0)
es.legend()

plt.show()
