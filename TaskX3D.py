# TASK #10. Hydrogenic orbitals. 
# 3d visualisation using pyvista
# TODO add window title

import numpy as np
import pyvista as pv
import scipy.special as sspec
import sys
from constants import A, M, a, a0, atomic_Z, e, e0, h, h_, me, mu, orbitals

if len(sys.argv) < 4:
    n, l, m = 3, 2, 0
    print(f"Values for n, l, or m missing in system arguments - running instead with script values ({n}, {l}, {m}). Try calling as 'py Task1.py n l m'.")
else:
    n = int(sys.argv[1])
    l = int(sys.argv[2])
    m = int(sys.argv[3])

size = (n-1)*10e-10 if n >1 else 5e-10
pixelwidth = 200

coords = np.linspace(-size, size, pixelwidth)
X, Y, Z = np.meshgrid(coords, coords, coords)

def y(l, m, theta, phi):
    Y = np.sqrt((2*l+1)/(4*np.pi) * sspec.factorial(l-m)/sspec.factorial(l+m)) * 1
                
    return None

def calculate(x, y, z, n, l, m): # compare orbitals to https://al2me6.github.io/evanescence/.
    r = np.sqrt(x**2 + y**2 + z**2)
    theta = np.arccos(z/r) # Elev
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
    return psi #np.abs(psi)**2

def plot(X, Y, Z, n, l, m):
    psis = calculate(X, Y, Z, n, l, m)
    values = np.abs(psis)**2 * np.sign(np.real(psis))
    values /= np.max(np.abs(values))

    grid = pv.StructuredGrid(X, Y, Z)
    grid["values"] = values.ravel(order="F")
    grid_point_data = grid.cell_data_to_point_data()
    contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.1, 0.1, 0.2, 0.4, 0.8], scalars="values")
    node = grid_point_data.contour(isosurfaces=[0], scalars='values')
    pl = pv.Plotter()
    if node.n_cells != 0: #TODO fix this at extreme edge
        node_mesh = pl.add_mesh(node, scalars=node['values'], color='green', opacity=0.2)
        pl.remove_scalar_bar()
        def toggle_node(flag):
            node_mesh.SetVisibility(flag)
        pl.add_checkbox_button_widget(toggle_node, value=True, color_on = "black", color_off = "white")
    pl.add_mesh(contours, scalars="values", cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
    # grid = pv.ImageData()
    # grid.dimensions = np.array(values.shape) +1
    # grid.cell_data['values'] = values.ravel(order='F')
    # pl = pv.Plotter()
    # vol = pl.add_volume(grid, cmap='seismic',clim=[-1,1],opacity=[1,0,1]) #TODO make opacity nicer
    # vol.mapper.dataset.center = (0,0,0)
    pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
    # axes = pl.show_grid()
    # axes.x_title='x'
    # axes.y_title='y'
    # axes.z_title='z' #FIXME axes seem broken for isosurfaces
    # axes.x_axis_range = (-size*1e10, size*1e10)
    # axes.y_axis_range = (-size*1e10, size*1e10)
    # axes.z_axis_range = (-size*1e10, size*1e10)
    pl.show()

if n > 0 and l >= 0 and l < n and np.abs(m) <= l:
    plot(X, Y, Z, n, l, m)
else: print(f"Invalid values for n, l, m ({n}, {l}, {m}) encountered. Please ensure\n 1. n > 0 \n 2. 0 <= l < n \n 3. -l <= m <= l")
