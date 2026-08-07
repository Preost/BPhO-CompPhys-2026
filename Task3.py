# Black Body radiation spectrum
'''Plot the Planck 'Black Body radiation' spectrum for 
several temperatures, and also plot Einstein's model of
molar heat capacity of solids vs temperature for various 
atomic crystals such as gold, copper, iron.'''

import matplotlib.pyplot as plt
import matplotlib.image as img
import numpy as np
from constants import h, c, kB, R
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

fig = plt.figure(num="Task 3 — Blackbody Radiation and Einstein's model of Molar Heat Capacity",  figsize = (9,4), layout = "constrained")

# Planck Spectrum --------------------------------

pk = fig.add_subplot(121)
pk.set_title("Planck Spectrum B(λ)")
pk.set_ylabel("Spectral radiance / Wm⁻²sr⁻¹ nm⁻¹")
pk.set_xlabel("Wavelength / nm")

spectrum = img.imread("spectrum.png")
pk.imshow(spectrum, extent = [700, 400, 0, 40000], aspect = 'auto', alpha = 0.1) 

temps = [3000,4000,5000,6000]
for T in temps:
    w = np.linspace(10e-9, 2500e-9, 400)
    b = ((2*h*c**2)/((w)**5)) * (1/(np.exp((h*c)/(w*kB*T))-1)) * 1e-9 
    pk.plot(w*1e9, b, label = f'{T}K')
# NOTE converting /m to /nm fixes factor of 1e9 -- ignore the factor of Pi as French is plotting irradiance not B(w)

pk.set_xlim([0,2500])
pk.set_ylim([0,35000])
pk.legend()

# Einstein ---------------------------------------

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

for element in fE:
    T = np.linspace(5, 1100, 400)
    x = (h*fE[element])/(kB*T)
    C = 3*R*(np.exp(x)*x**2)/((np.exp(x)-1)**2) 
    es.plot(T, C, label = element)

DP_limit = 3*R #Approximation - trying to change that results in a rabbit-hole
es.plot([0,1100],[DP_limit, DP_limit], "0.8", linestyle="--", linewidth = 0.4)
es.set_xlim([0,1000])
es.set_ylim(bottom=0)

plt.show()
