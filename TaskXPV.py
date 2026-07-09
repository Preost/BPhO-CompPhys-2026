# TASK #10. Hydrogenic orbitals. 
# 3d visualisation using pyvista

import numpy as np
import pyvista as pv
import scipy.special as sspec

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*np.pi)
me = 9.11e-31
mu = me #NOTE Approximation

atomic_Z = 1
n = 3
l = 1
m = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)
orbitals = {0:'S', 1:'P', 2: 'D', 3:'F', 4:'G'}

size = 10e-10
pixelwidth = 64
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)

def calculate(x, y, z, n, l, m): # compare orbitals to https://al2me6.github.io/evanescence/.
    #FIXME incorrect shown for 310,320 etc. purely spherical ones are fine but for dumbbells it messes up the "x-axis" as seen in pyvista
    #NOTE could be to do with what we're plotting? though surely a psi-squared plot should preserve shape even if it misses sign.
    # I've tried out of desparation getting ChatGPT to check this function and it hallucinated a bunch of nonsense saying we were calculating phi or r incorrectly -- after trying 3-4 alternative ways of calculating phi I haven't had any luck there.
    r = np.sqrt(x**2 + y**2 + z**2)
    theta = np.arctan2(y,x) # Azi
    phi = np.arccos(r,z) # Elev
    s_x = (2*r) / (a*n)
    # Radial (Laguerre)
    L = sspec.genlaguerre(n-l-1, 2*l+1)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x)
    norm = np.sqrt(sspec.factorial(n-l-1)/(2*n*sspec.factorial(n+l))) * (2/(a*n))**1.5
    R *= norm
    # Angular 
    omega = sspec.sph_harm_y(l, m, theta, phi) 
        #NOTE why do the docs say this takes arguments backwards? it clearly doesn't: (a) the old sph_harm took the angles this way around and (b) putting them in the other way breaks it.
    psi = R * omega
    return np.abs(psi)**2

values = calculate(X, Y, Z, n, l, m)
values /= np.max(values)

valbool = np.greater(values, 0.15) # NOTE: does it look better with or without thresholds?
vallimit = np.where(valbool, values, 0)
# grid = pv.examples.load_hydrogen_orbital(3, 2, -2)
coords = np.linspace(-size, size, pixelwidth**3).reshape((pixelwidth,pixelwidth,pixelwidth))

grid = pv.ImageData()
grid.dimensions = np.array(coords.shape) +1
grid.cell_data['values'] = values.ravel(order='F')
pl = pv.Plotter()
vol = pl.add_volume(grid, cmap='viridis')
vol.prop.interpolation_type = 'linear'#NOTE not sure what affect this has
pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
pl.show_axes()
pl.show()
