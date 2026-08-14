# TASK #10. Hydrogenic orbitals. 
# 3d visualisation using pyvista
# TODO add window title

import numpy as np
import pyvista as pv
import scipy.special as sspec
import sys
from constants import A, M, a, a0, atomic_Z, e, e0, h, h_, me, mu, orbitals

if len(sys.argv) < 4:
    n, l, m = 4, 3, 2
    print(f"Values for n, l, or m missing in system arguments - running instead with script values ({n}, {l}, {m}). Try calling as 'py TaskXPol.py n l m'.")
else:
    n = int(sys.argv[1])
    l = int(sys.argv[2])
    m = int(sys.argv[3])

size = (n-1)*10e-10 if n >1 else 5e-10

r_space = np.linspace(0, size, 200, dtype=np.float32) #radius
t_space = np.linspace(0, np.pi, 200, dtype=np.float32) #elev
p_space = np.linspace(0, 2*np.pi, 400, dtype=np.float32) #azi
R, THETA, PHI = np.meshgrid(r_space, t_space, p_space, indexing="ij", sparse = "true")

L = sspec.genlaguerre(n-l-1,2*l+1)
Rad_mult = np.sqrt(sspec.factorial(n-l-1)/(2*n*sspec.factorial(n+l))) * (2/(a*n))**1.5

def calculate(r, theta, phi, n, l, m): # compare orbitals to https://al2me6.github.io/evanescence/.
    # Radial
    s_x = (2*r) / (a*n)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x) * Rad_mult
    # Angular 
    if m < 0: omega = 1j/np.sqrt(2) * (sspec.sph_harm_y(l, m, theta, phi) - (-1)**m * sspec.sph_harm_y(l, -1*m, theta, phi))
    elif m == 0: omega = sspec.sph_harm_y(l, m, theta, phi)
    elif m > 0: omega = 1/np.sqrt(2) * (sspec.sph_harm_y(l, -1*m, theta, phi) + (-1)**m * sspec.sph_harm_y(l, m, theta, phi))    
    psi = R * omega
    return psi

def plot():
    psis = calculate(R, THETA, PHI, n, l, m)
    values = np.abs(psis)**2 * np.sign(np.real(psis))
    values /= np.abs(values).max()

    grid = pv.grid_from_sph_coords(np.degrees(p_space),np.degrees(t_space),r_space)
    grid["values"] = np.transpose(values, (1, 2, 0)).ravel(order="F")
    contours = grid.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.1, 0.1, 0.2, 0.4, 0.8], scalars="values")
    node = grid.contour(isosurfaces=[0], scalars='values')
    pl = pv.Plotter()
    if node.n_cells != 0:
        node_mesh = pl.add_mesh(node, scalars=node['values'], color='green', opacity=0.2)
        pl.remove_scalar_bar()
def toggle_node(flag):
            node_mesh.SetVisibility(flag)
        pl.add_checkbox_button_widget(toggle_node, value=True, color_on = "black", color_off = "white")
    pl.add_mesh(contours, scalars="values", cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
    pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
    pl.show()

if n > 0 and l >= 0 and l < n and np.abs(m) <= l:
    plot(title = "Task 10.3 — Hydrogenic Orbitals (3D)"))
else: print(f"Invalid values for n, l, m ({n}, {l}, {m}) encountered. Please ensure\n 1. n > 0 \n 2. 0 <= l < n \n 3. -l <= m <= l")
