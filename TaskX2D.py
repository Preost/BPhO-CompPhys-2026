# TASK #10. Hydrogenic orbitals. 
'''Plot 2D slices and 3D visualizations of the probability density mod-phi-squared
for an electron in a hydrogenic atom, given n, l, m, quantum numbers.
Use the provided solutions to the Schrödinger Equation as a recipe 
(i.e. no need to derive).'''

import numpy as np
import matplotlib.pyplot as plt
import scipy.special as sspec
import sys

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*np.pi)
me = 9.11e-31
A = 1 #Hydrogen mass number (protium)
M = A * 1.66054e-27 #M = Au
mu = (me*M)/(me+M)

atomic_Z = 1
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)

orbitals = {0:'S', 1:'P', 2: 'D', 3:'F', 4:'G'}

if len(sys.argv) < 4:
    n, l, m = 3, 2, 1
    print(f"Values for n, l, or m missing in system arguments - running instead with script values ({n}, {l}, {m}). Try calling as 'py Task1.py n l m'.")
else:
    n = int(sys.argv[1])
    l = int(sys.argv[2])
    m = int(sys.argv[3])

size = int(sys.argv[4])*1e-10 if len(sys.argv) > 4 else 10e-10
pixelwidth = int(sys.argv[5]) if len(sys.argv) > 5 else 500

space = np.empty((pixelwidth,pixelwidth, pixelwidth))
coords = np.linspace(-size, size, pixelwidth)
X, Y = np.meshgrid(coords, coords)

fig = plt.figure(num = "Task 10.2 — Hydrogenic Orbitals (2D)")

def calculate2D(x, y, n, l, m): # compare orbitals to https://al2me6.github.io/evanescence/.
    r = np.sqrt(x**2 + y**2)
    theta = np.pi / 2 # Elev
    phi = np.arctan2(y,x) # Azi
    s_x = (2*r) / (a*n)
    # Radial (Laguerre)
    L = sspec.genlaguerre(n-l-1, 2*l+1)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x)
    norm = np.sqrt(sspec.factorial(n-l-1)/(2*n*sspec.factorial(n+l))) * (2/(a*n))**1.5
    R *= norm
    # Angular 
    if m < 0: omega = 1j/np.sqrt(2) * (sspec.sph_harm_y(l, m, theta, phi) - (-1)**m * sspec.sph_harm_y(l, -1*m, theta, phi))
    elif m == 0: omega = sspec.sph_harm_y(l, m, theta, phi)
    elif m > 0: omega = 1/np.sqrt(2) * (sspec.sph_harm_y(l, -1*m, theta, phi) + (-1)**m * sspec.sph_harm_y(l, m, theta, phi))    
    psi = R * omega
    return psi

def plot():
    psis = calculate2D(X, Y, n, l, m)
    space = np.abs(psis)**2 * np.sign(np.real(psis))
    cmax = np.max(np.abs(space))
    threshold = 1
    if cmax < threshold: 
        print(f"Maximum value found {cmax} < threshold {threshold}! Possible node detected - colourmap re-scaled to not exaggerate floating-point errors.")
        cmax = threshold

    im = plt.imshow(space, cmap='seismic', extent=[-size,size,-size,size], vmin = -1*cmax, vmax = cmax)
    plt.colorbar(im, fraction=0.046, pad=0.025)
    plt.title(f"Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}")
    plt.xlabel("x / Å")
    plt.ylabel("y / Å")
    plt.show()

if n > 0 and l >= 0 and l < n and np.abs(m) <= l:
    plot()
else: print(f"Invalid values for n, l, m ({n}, {l}, {m}) encountered. Please ensure\n 1. n > 0 \n 2. 0 <= l < n \n 3. -l <= m <= l")
