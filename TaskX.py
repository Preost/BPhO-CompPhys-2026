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
radius = 1e-10
pixelwidth = 64
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
xA = np.linspace(-size-radius, size-radius, pixelwidth)
xB = np.linspace(-size+radius, size+radius, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)
XA, Y, Z = np.meshgrid(xA, y_coords, z_coords)
XB, Y, Z = np.meshgrid(xB, y_coords, z_coords)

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
    return psi #np.abs(psi)**2

valuesA = calculate(XA, Y, Z, n, l, m)
valuesB = calculate(XB, Y, Z, n, l, m)
def process(vals):
    values = np.abs(vals)**2
    values /= np.max(values)
    valbool = np.greater(values, 0.15)
    vallimit = np.where(valbool, values, 0)
    return vallimit
p_resvals = valuesA + valuesB
n_resvals = valuesA - valuesB
p_vallimit = process(p_resvals)
n_vallimit = process(n_resvals)
# valbool = np.greater(values, 0.15) # NOTE: does it look better with or without thresholds?
# vallimit = np.where(valbool, values, 0)
coords = np.linspace(-size, size, pixelwidth**3).reshape((pixelwidth,pixelwidth,pixelwidth))

grid1 = pv.ImageData()
grid1.dimensions = np.array(coords.shape) +1
grid1.cell_data['values'] = p_vallimit.ravel(order='F')

grid2 = pv.ImageData()
grid2.dimensions = np.array(coords.shape) +1
grid2.cell_data['values'] = n_vallimit.ravel(order='F')
pl = pv.Plotter()
vol1 = pl.add_volume(grid1, cmap='Reds')
vol1.mapper.dataset.center = (0,0,0)
vol2 = pl.add_volume(grid2, cmap='Blues')
vol2.mapper.dataset.center = (0,0,0)

vol1.prop.interpolation_type = 'linear'#NOTE not sure what affect this has
vol2.prop.interpolation_type = 'linear'#NOTE not sure what affect this has
pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
# vol.center = (0,0,0)
"""
zorigin = 0
zslice = pv.Plane(center=(0,0,zorigin), i_size =pixelwidth, j_size =pixelwidth, i_resolution=10, j_resolution=10)
pl.add_mesh(zslice, color='red',opacity=0.2, show_edges=True)#edge_opacity=1, edge_color='#800020')#, opacity=0.2)#, edge_color='black')#,) edge_color = 'red', opacity=0.2)#  line_width =2, show_edges=True)
# _ = pl.add_mesh_clip_plane(vol, normal = [0,0,1])
"""
axes = pl.show_grid()
axes.x_title='x'
axes.y_title='y'
axes.z_title='z'
axes.x_axis_range = (-size*1e10, size*1e10)
axes.y_axis_range = (-size*1e10, size*1e10)
axes.z_axis_range = (-size*1e10, size*1e10)
# pl.camera.zoom(2)
pl.show()
