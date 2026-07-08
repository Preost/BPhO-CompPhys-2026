import numpy as np
import pyvista as pv
#SYMPY??
import math
import scipy.special as sspec

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*math.pi)
me = 9.11e-31
mu = me # Approximation

atomic_Z = 1
n = 3
l = 2
m = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)

size = 20e-10
asize = 20
pixelwidth = 100#64
# print(type(pixelwidth))
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)

# print(x_coords)
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)
Xc, Yc = np.meshgrid(x_coords, y_coords)
# print(Xc)
# print(X)

def calculate(x, y, z, n, l, m):
    r = np.sqrt(x**2 + y**2 + z**2)
    theta = np.arctan2(y,x) + np.pi/2
    phi = np.arccos(r,z)
    s_x = (2*r) / (a*n)
    # Radial (Laguerre)
    L = sspec.genlaguerre(n-l-1, 2*l+1)
    R = L(s_x) * s_x**l * np.exp(-0.5*s_x)
    norm = np.sqrt(math.factorial(n-l-1)/(2*n*math.factorial(n+l))) * (2/(a*n))**1.5
    R *= norm
    # Angular 
    omega = sspec.sph_harm_y(l, m, theta, phi)
    psi = R * omega
    return np.abs(psi)**2

values = calculate(X, Y, Z, n, l, m)
values /= np.max(values)

valbool = np.greater(values, 0.15)
vallimit = np.where(valbool, values, 0)
from pyvista import examples
# grid = examples.load_hydrogen_orbital(3, 2, -2)
# print(type(grid))
coords = np.linspace(-size, size, pixelwidth**3).reshape((pixelwidth,pixelwidth,pixelwidth))

# vals = np.linspace(0,10,1000).reshape((20, 5, 10))
# print(vals.shape)
# coords = np.reshape(coords1, (pixelwidth, pixelwidth, pixelwidth))
grid = pv.ImageData()
grid.dimensions = np.array(coords.shape) +1
# print(grid)
# print(values. ravel(order='F'))
grid.cell_data['values'] = vallimit.ravel(order='F')
pl = pv.Plotter()
vol = pl.add_volume(grid, cmap='viridis') #, opacity=[1,0,1])
# vol.prop.interpolation_type = 'linear'
pl.show_axes()
pl.show()
# """
