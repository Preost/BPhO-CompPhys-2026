import numpy as np
import pyvista as pv
import scipy.special as sspec
import matplotlib.pyplot as plt

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*np.pi)
me = 9.11e-31
mu = me #NOTE Approximation

atomic_Z = 1
n = 3
l = 0
m = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)
orbitals = {0:'S', 1:'P', 2: 'D', 3:'F', 4:'G'}

size = 10e-10
pixelwidth = 200
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_coords = np.linspace(-size, size, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)

def calculate(x, y, z, n, l, m): 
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
    omega = sspec.sph_harm_y(l, m, theta, phi) 
    psi = R * omega
    return np.abs(psi)**2

values = calculate(X, Y, Z, n, l, m)
values /= np.max(values)
valbool = np.greater(values, 0.15) # NOTE: does it look better with or without thresholds?
vallimit = np.where(valbool, values, 0)
coords = np.linspace(-size, size, pixelwidth**3).reshape((pixelwidth,pixelwidth,pixelwidth))

grid = pv.ImageData()
grid.dimensions = np.array(coords.shape) +1
grid.cell_data['values'] = values.ravel(order='F')
pl = pv.Plotter()
vol = pl.add_volume(grid, cmap='viridis')
vol.mapper.dataset.center = (0,0,0)

vol.prop.interpolation_type = 'linear'#NOTE not sure what affect this has
pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
# vol.center = (0,0,0)
zorigin = 0
zslice = pv.Plane(center=(0,0,zorigin), i_size =pixelwidth, j_size =pixelwidth, i_resolution=10, j_resolution=10)
pl.add_mesh(zslice, color='red',opacity=0.2, show_edges=True)#edge_opacity=1, edge_color='#800020')#, opacity=0.2)#, edge_color='black')#,) edge_color = 'red', opacity=0.2)#  line_width =2, show_edges=True)
# _ = pl.add_mesh_clip_plane(vol, normal = [0,0,1])

pl.show_grid()
# pl.camera.zoom(2)
pl.show()
