# TASK #5. Hydrogen emission spectrum and Bohr’s model of a hydrogenic atom.
'''Create a graph of photon energy vs wavelength for photon emissions 
from hydrogen atoms due to transitions between electron energy levels.'''

import matplotlib.pyplot as plt
import matplotlib.image as img
from constants import c, e, e0, h, me

fig, ax = plt.subplots(num="Task 5 — Hydrogen Emission Spectrum and Bohr's Model of a Hydrogenic Atom", layout="constrained")

spectrum = img.imread("spectrum.png")
ax.imshow(spectrum, extent = [700, 400, 0, 15], aspect = 'auto', alpha = 0.1) 

series = {1:"Lyman",
          2:"Balmer",
          3:"Paschen",
          4:"Brackett",
          5:"Pfund"}

Z=1
Ryd = (me * e**4)/(8 * e0**2 * h**3 * c)

for m in series:
    w_data = []
    e_data = []
    for n in range(m+1, m+10):  
        wnm = 1/((Ryd*Z**2)*(m**-2 - n**-2)) * 1e9
        em = -(me* Z**2 * e**4)/(8* e0**2 * h**2 * m**2)
        en = -(me* Z**2 * e**4)/(8* e0**2 * h**2 * n**2)
        w_data.append(wnm)
        e_data.append((en-em)/e)
    scatters = ax.scatter(w_data, e_data, marker="x", label = series[m])
    for w in w_data:
        ax.vlines(w, 0, 15, ls = 'dashed', linewidth=0.7, color = scatters.get_facecolors())

ax.legend()
ax.set_xlim([0, 8000])
ax.set_ylim([0, 14])
ax.set_title(f"Bohr Model of Photon Emissions from a Hydrogenic Atom (Z = {Z})")
ax.set_xlabel("Wavelength / nm")
ax.set_ylabel("Photon Energy / eV")

plt.show()
