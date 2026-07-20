# Black Body radiation spectrum
'''Plot the Planck 'Black Body radiation' spectrum for 
several temperatures, and also plot Einstein's model of
molar heat capacity of solids vs temperature for various 
atomic crystals such as gold, copper, iron.'''

import matplotlib.pyplot as plt
import numpy as np
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

h = 6.62607015e-34
c = 299792458
kB = 1.380649e-23
compound = h*c/kB

# PART 1: Planck Spectrum --------------------

fig = plt.figure(num="Task 3 — Blackbody Radiation and Einstein's model of Molar Heat Capacity",  figsize = (9,4), layout = "constrained")
pk = fig.add_subplot(121)
pk.set_title("Planck Spectrum")
pk.set_ylabel("Spectral radiance / Wm⁻²")
pk.set_xlabel("Wavelength / nm")

temps = [3000,4000,5000,6000]

for T in temps:
    w_data = []
    i_data = []
    for w in range(10, 2500, 10):
        w_data.append(w)
        i_data.append(((2*h*c**2)/(w*1e-9)**5) * (1/(np.exp(compound/((w*1e-9)*T))-1))) # this is a factor of 3 off from French's but I can't see an error with it - was French wrong? or was it some sort of crude easter egg?
    pk.plot(w_data, i_data, label = f'{T}K')

pk.set_xlim([0,2500])
pk.set_ylim(bottom=0)
pk.legend()

# PART 2: Einstein ------------------------------

es = fig.add_subplot(122)
es.set_title('Einstein Model of Solid Heat Capacity')
es.set_xlabel('Temperature / K')
es.set_ylabel('Molar Heat Capacity / Jmol⁻¹K⁻¹')

R = 8.314
fE = {"Au": 0.2855e13,
      "Cu": 0.5769e13,
      "Ti": 0.7054e13,
      "Al": 0.7188e13,
      "Fe": 0.7893e13,
      "Si": 1.0832e13,
      "C": 3.7451e13}
# DP_limit = 3*R* #NOTE can implement Dulong-Petit limit to be really fancy schmancy
es.plot([0,1000],[3*R,3*R], "0.8", linestyle="--", linewidth = 0.4)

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
