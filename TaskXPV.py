# TASK #10. Hydrogenic orbitals. 
# 3d visualisation using pyvista

import numpy as np
import pyvista as pv
import scipy.special as sspec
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
n = 4
l = 2
m = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)
orbitals = {0:'S', 1:'P', 2: 'D', 3:'F', 4:'G'}

size = 15e-10
pixelwidth = 320
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)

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
    if m < 0: omega = sspec.sph_harm_y(l, -1*m, theta, phi) - sspec.sph_harm_y(l, m, theta, phi) 
    elif m == 0: omega = sspec.sph_harm_y(l, m, theta, phi)
    elif m < 0: omega = sspec.sph_harm_y(l, m, theta, phi) + sspec.sph_harm_y(l, -1*m, theta, phi) 
    psi = R * omega
    return psi #np.abs(psi)**2

psis = calculate(X, Y, Z, n, l, m)
values = np.abs(psis)**2 # * np.sign(psis.real)
# values = calculate(X, Y, Z, n, l, m)
values /= np.max(values)

valbool = np.greater(np.abs(values), 0.15) # NOTE: does it look better with or without thresholds?
vallimit = np.where(valbool, values, np.nan)
# grid = pv.examples.load_hydrogen_orbital(3, 2, -2)
coords = np.linspace(-size, size, pixelwidth**3).reshape((pixelwidth,pixelwidth,pixelwidth))

grid = pv.ImageData()
grid.dimensions = np.array(coords.shape) +1
grid.cell_data['values'] = vallimit.ravel(order='F')
pl = pv.Plotter()
vol = pl.add_volume(grid, cmap='plasma')
vol.mapper.dataset.center = (0,0,0)
pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
axes = pl.show_grid()
axes.x_title='x'
axes.y_title='y'
axes.z_title='z'
axes.x_axis_range = (-size*1e10, size*1e10)
axes.y_axis_range = (-size*1e10, size*1e10)
axes.z_axis_range = (-size*1e10, size*1e10)
pl.show()
