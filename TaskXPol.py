# TASK #10. Hydrogenic orbitals. 
# 3d visualisation using pyvista
# TODO add window title

import numpy as np
import pyvista as pv
import scipy.special as sspec
import sys
# pv.global_theme.font.family = 'arial'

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
    n, l, m = 4, 2, 2
    print(f"Values for n, l, or m missing in system arguments - running instead with script values ({n}, {l}, {m}). Try calling as 'py Task1.py n l m'.")
else:
    n = int(sys.argv[1])
    l = int(sys.argv[2])
    m = int(sys.argv[3])

size = int(sys.argv[4])*1e-10 if len(sys.argv) > 4 else 40e-10
pixelwidth = int(sys.argv[5]) if len(sys.argv) > 5 else 300

r_space = np.linspace(0, size, 100)
t_space = np.linspace(0, np.pi, 100)
p_space = np.linspace(0, 2*np.pi, 200)
R, THETA, PHI = np.meshgrid(r_space, t_space, p_space) #indexing ="ij")

def calculate(r, theta, phi, n, l, m): # compare orbitals to https://al2me6.github.io/evanescence/.
    s_x = (2*r) / (a*n)
    # Radial (Laguerre)
    L = sspec.genlaguerre(n-l-1, 2*l+1)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x)
    R *= np.sqrt(sspec.factorial(n-l-1)/(2*n*sspec.factorial(n+l))) * (2/(a*n))**1.5
    # Angular 
    if m < 0: omega = 1j/np.sqrt(2) * (sspec.sph_harm_y(l, m, theta, phi) - (-1)**m * sspec.sph_harm_y(l, -1*m, theta, phi))
    elif m == 0: omega = sspec.sph_harm_y(l, m, theta, phi)
    elif m > 0: omega = 1/np.sqrt(2) * (sspec.sph_harm_y(l, -1*m, theta, phi) + (-1)**m * sspec.sph_harm_y(l, m, theta, phi))    
    psi = R * omega
    return psi

def plot():
    psis = calculate(R, THETA, PHI, n, l, m)
    values = np.abs(psis)**2 * np.sign(np.real(psis))
    values /= np.max(np.abs(values))

    X = R * np.sin(THETA) * np.cos(PHI)
    Y = R * np.sin(THETA) * np.sin(PHI)
    Z = R * np.cos(THETA)

    grid = pv.StructuredGrid(X, Y, Z)
    grid["values"] = values.ravel(order="F")
    contours = grid.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.05, -0.01, 0.01, 0.05, 0.2, 0.4, 0.8], scalars="values")
    pl = pv.Plotter()
    pl.add_mesh(contours, scalars="values", cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
    pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
    pl.show()

if n > 0 and l >= 0 and l < n and np.abs(m) <= l:
    plot()
else: print(f"Invalid values for n, l, m ({n}, {l}, {m}) encountered. Please ensure\n 1. n > 0 \n 2. 0 <= l < n \n 3. -l <= m <= l")
