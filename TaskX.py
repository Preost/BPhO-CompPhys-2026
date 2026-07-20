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
n = 1
l = 0
m = 0
k = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)
orbitals = {0:'S', 1:'P', 2: 'D', 3:'F', 4:'G'}

size = 50e-10
radius = 1e-10
pixelwidth = 64
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_mu = np.linspace(-size-radius, size-radius, pixelwidth)
x_v = np.linspace(-size+radius, size+radius, pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)
X_mu, Y, Z = np.meshgrid(x_mu, y_coords, z_coords)
X_v , Y, Z = np.meshgrid(x_v, y_coords, z_coords)

def GTO(x, y, z, k, m, n, a, c): #l = k+m+n #Cartesian primitive GTO
    r2 = x**2 + y**2 + z**2
    g_r = x**k * y**m * z**n * np.exp(-a*r2)
    return c * g_r
av = [None, 2.22766, 0.405771, 0.109818]
cv = [None, 0.154329, 0.535328, 0.444635]
def CG(x, y, z, k, m, n):
    cg = 0
    for v in range(1, 4):
        term = GTO(x,y,z,k,m,n,av[v],cv[v])
        cg += term
    return cg
R = radius*2
from pydft import MoleculeBuilder, DFT
# mol = MoleculeBuilder.print_list_molecules()
def SF(): #for two 1s orbitals only! 
    #ZETA = 1
    # s = (1+R+(R**2)/e-3) * np.exp(-R)
    # S = [[1,s],[s,1]]  
    # print(S)
    H2 = MoleculeBuilder().from_name("H2")
    dft = DFT(H2, basis='sto3g')
    res = dft.scf(1e-6, verbose=False)
    coeff = res['orbc']
    return coeff   

coeff = SF()
# print(coeff)
psi_a = CG(X_mu,Y,Z,n,l,m)*coeff[0][0] + CG(X_v, Y,Z,n,l,m)*coeff[1][0]
psi_b = CG(X_mu,Y,Z,n,l,m)*coeff[0][1] + CG(X_v, Y,Z,n,l,m)*coeff[1][1]
vals = np.abs(psi_b)**2 #ADD psi_b
# print(vals)
vals /= np.max(vals)
valbool = np.greater(vals, 0.15)
vallimit = np.where(valbool, vals, 0)


"""
def psi(x, y, z, n, l, m): 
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
"""
coords = np.linspace(-size, size, pixelwidth**3).reshape((pixelwidth,pixelwidth,pixelwidth))

grid = pv.ImageData()
grid.dimensions = np.array(coords.shape) +1
grid.cell_data['values'] = vallimit.ravel(order='F')

pl = pv.Plotter()
vol = pl.add_volume(grid, cmap='viridis')
vol.mapper.dataset.center = (0,0,0)
vol.prop.interpolation_type = 'linear'#NOTE not sure what affect this has
pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
# vol.center = (0,0,0)

# zorigin = 0
# zslice = pv.Plane(center=(0,0,zorigin), i_size =pixelwidth, j_size =pixelwidth, i_resolution=10, j_resolution=10)
# pl.add_mesh(zslice, color='red',opacity=0.2, show_edges=True)#edge_opacity=1, edge_color='#800020')#, opacity=0.2)#, edge_color='black')#,) edge_color = 'red', opacity=0.2)#  line_width =2, show_edges=True)
# _ = pl.add_mesh_clip_plane(vol, normal = [0,0,1])

axes = pl.show_grid()
axes.x_title='x'
axes.y_title='y'
axes.z_title='z'
axes.x_axis_range = (-size*1e10, size*1e10)
axes.y_axis_range = (-size*1e10, size*1e10)
axes.z_axis_range = (-size*1e10, size*1e10)
# pl.camera.zoom(2)
pl.show()

