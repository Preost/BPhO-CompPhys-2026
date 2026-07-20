# TASK #5. Hydrogen emission spectrum and Bohr’s model of a hydrogenic atom.
'''Create a graph of photon energy vs wavelength for photon emissions 
from hydrogen atoms due to transitions between electron energy levels.'''

import matplotlib.pyplot as plt

c = 2.99792458e8
e = 1.60217663e-19
e0 = 8.85418782e-12
h = 6.62607015e-34
me = 9.1093837e-31

Ryd = (me * e**4)/(8*e0**2*h**3*c)
Z=1

fig, ax = plt.subplots(num="Task 5 — Hydrogen Emission Spectrum and Bohr's Model of a Hydrogenic Atom", layout="constrained")

series = {1:"Lyman",
          2:"Balmer",
          3:"Paschen",
          4:"Brackett",
          5:"Pfund"}

for m in series:
    w_data = []
    e_data = []
    for n in range(m+1, 10):  
        wnm = 1/((Ryd*Z**2)*(m**-2 - n**-2))
        if wnm > 91.13e-19: #NOTE what is this value? is it just from the pdf as a threshold?
            em = -(me* Z**2 * e**4)/(8* e0**2 * h**2 * m**2)
            en = -(me* Z**2 * e**4)/(8* e0**2 * h**2 * n**2)
            w_data.append(wnm*1e9)
            e_data.append((en-em)/e)
    scatters = ax.scatter(w_data, e_data, marker="x", label = series[m])
    for w in w_data:
        ax.vlines(w, 0, 13.6, ls = 'dashed', linewidth=0.7, color = scatters.get_facecolors())

ax.legend()
ax.set_xlim(left = 0)
ax.set_ylim([0, 13.6])
ax.set_title(f"Bohr model of photon emissions from hydrogenic atom (Z = {Z})")
ax.set_xlabel("Wavelength / nm")
ax.set_ylabel("Photon Energy / eV")

plt.show()
