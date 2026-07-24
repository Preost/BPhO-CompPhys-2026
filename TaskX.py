import numpy as np
import pyvista as pv
import scipy.special as sspec
import matplotlib.pyplot as plt

e = 1.60e-19
e0 = 8.85e-12
h = 6.63e-34
h_ = h/(2*np.pi)
me = 9.11e-31
mu = me # Approximation

atomic_Z = 1
n = 1
l = 0
m = 0
k = 0
a0 = e0 * h ** 2 / (np.pi*me*e**2) # Bohr Rad
a = me * a0 / (mu * atomic_Z)
orbitals = {0:'S', 1:'P', 2: 'D', 3:'F', 4:'G'}

size = 1.2e-10 #?
radius = 0.74e-10 #H2 bond length
pixelwidth = 64
eff_width = size/pixelwidth
x_px = int(np.round((size+radius)/eff_width))
Space = np.empty((pixelwidth,pixelwidth, pixelwidth))
x_mu = np.linspace(-size-(radius/2), size-(radius/2), x_px)#(size+radius)/eff_width)
x_v = np.linspace(-size+(radius/2), size+(radius/2), x_px)# (size+radius)/eff_width)
x_coords = np.linspace(-size-(radius/2), size+(radius/2), pixelwidth)
y_coords = np.linspace(-size, size, pixelwidth)
z_coords = np.linspace(-size, size, pixelwidth)
X_mu, Y, Z = np.meshgrid(x_mu, y_coords, z_coords)
X_v , Y, Z = np.meshgrid(x_v, y_coords, z_coords)

def GTO(x, y, z, k, m, n, a, c): #l = k+m+n #Cartesian primitive GTO
    r2 = x**2 + y**2 + z**2
    g_r = (x**k) * (y**m) * (z**n) * np.exp(-a*r2)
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
    H2 = MoleculeBuilder().from_name("H2")
    dft = DFT(H2, basis='sto3g')
    res = dft.scf(1e-6, verbose=False)
    coeff = res['orbc']
    return coeff

# coeff = SF()
# print(coeff)
g = 1/(2**0.5)
C = [[g,g],[g,-g]]

# print(coeff)
# psi_a = CG(X_mu,Y,Z,n,l,m)*coeff[0][0] + CG(X_v, Y,Z,n,l,m)*coeff[1][0]
# print(psi_a)
# psi_b = CG(X_mu,Y,Z,n,l,m)*coeff[0][1] + CG(X_v, Y,Z,n,l,m)*coeff[1][1]
# vals = np.abs(psi_a*psi_b)**2 #ADD psi_b
# print(vals)

sz = 4
npts = 100
x = np.linspace(-sz/2,sz/2,npts)
# zz, yy, xx = np.meshgrid(x, x, x, indexing='ij')
zz, xx = np.meshgrid(x, x, indexing='ij')#.ravel(order='F')#, indexing='ij')
gridpoints = np.zeros((zz.shape[0], xx.shape[1], 3))
gridpoints[:,:,0] = xx
gridpoints[:,:,2] = zz
gridpoints[:,:,1] = xx # set y-values to 0
gridpoints = gridpoints.reshape((-1,3))
print(gridpoints.shape)
H2 = MoleculeBuilder().from_name("H2")
dft = DFT(H2, basis='sto3g')
res = dft.scf(1e-6, verbose=False)
orbc = res['orbc']
molgrid = dft.get_molgrid_copy()
field = molgrid.get_amplitude_at_points(gridpoints, orbc[:,0])
print(field.shape)
fig, ax = plt.subplots()


# vals /= np.max(vals)
# valbool = np.greater(vals, 0.15)
# vallimit = np.where(valbool, vals, np.nan)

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

# coords = np.linspace(-size, size, x_px * (pixelwidth**3)).reshape((x_px,pixelwidth,pixelwidth))
"""
grid = pv.ImageData()
grid.dimensions = np.array((npts, npts, 3)) +1
grid.cell_data['values'] = field#.ravel(order='F') #VALS OR VALLIMIT??

pl = pv.Plotter()
vol = pl.add_volume(grid, cmap='viridis')
vol.mapper.dataset.center = (0,0,0)
vol.prop.interpolation_type = 'linear'#NOTE not sure what affect this has
pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
# vol.center = (0,0,0)
"""
# zorigin = 0
# zslice = pv.Plane(center=(0,0,zorigin), i_size =pixelwidth, j_size =pixelwidth, i_resolution=10, j_resolution=10)
# pl.add_mesh(zslice, color='red',opacity=0.2, show_edges=True)#edge_opacity=1, edge_color='#800020')#, opacity=0.2)#, edge_color='black')#,) edge_color = 'red', opacity=0.2)#  line_width =2, show_edges=True)
# _ = pl.add_mesh_clip_plane(vol, normal = [0,0,1])
"""
axes = pl.show_grid()
axes.x_title='x'
axes.y_title='y'
axes.z_title='z'
# axes.x_axis_range = ((-size-(radius/2))*1e10, (size+(radius/2))*1e10)
# axes.y_axis_range = (-size*1e10, size*1e10)
# axes.z_axis_range = (-size*1e10, size*1e10)
# pl.camera.zoom(2)"""
pl.show()
