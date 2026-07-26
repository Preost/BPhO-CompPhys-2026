import matplotlib.pyplot as plt 
import numpy as np
import pyvista as pv
import math

#H-H bond distance 1.4 a.u.
#A at (0,0,-0.7) B at (0,0,0.7)
#STO-3G used
#Matrices from textbook
#H2 Molecule
S = [[1.000, 0.6593], [0.6593, 1.000]] #Overlap
T = [[0.7600, 0.2365], [0.2365, 0.7600]] #Kinetic
V1 = [[-1.2266, -0.5974], [-0.5974, -0.6538]] #Nuc. Attr.
V2 = [[-0.6538, -0.5974], [-0.5874, -1.2266]] #Nuc. Attr.
H_core = [[-1.1204, -0.9584], [-0.9584, -1.1204]] #Core Hamiltonian
U = [[-0.7071, 0.7071], [0.7071, 0.7071]] #Diagonalization
e_mat = [[0.3407, 0.000],[0.000, 1.6593]] #Diagonalization
X = [[-1.2115, 0.5489], [1.2115, 0.5489]] #Unitary Transformation
P = [[0.6027, 0.6027], [0.6027, 0.6027]] #Density
G = [[0.7549, 0.3645], [0.3645, 0.7549]] #Two-electron
F = [[-0.3655, -0.5939], [-0.5939, -0.3655]] #Fock
F_prime = [[0.6703, 0.000], [0.000, -0.5782]] #Orthonormal Fock
C = [[0.5489, -1.2115], [0.5489, 1.2115]] #Yayy!
#Bonding psi = 0.5489phi1 + 0.5489phi2
#Energy = -0.5782 Ht
#Anti-Bonding psi = -1.2115phi1 + 1.2115phi2
#Energy = 0.6703 Ht

#BH3 Molecule
#MO2: 1sB 2sB 2pxB 2pyB 2pzB 1sH1 1sH2 1sH3

BH3_coeff = [
  [-0.9895, 0.0067, -0.0000, -0.0000, 0.0000, -0.0171, -0.0171, -0.0171], # -7.7226
  [-0.3303, 0.1968, 0.0000, -0.0002, 0.0000, 0.3569, 0.3571, 0.3571],     # -0.8924
  [0.0000, -0.0003, -0.0000, -0.0000, -0.0000, -0.4635, 0.2317, 0.2317],  # -0.6778 NOTE 2py orig -0.6040
  [-0.0000, 0.0000, -0.0000, 0.0000, -0.0000, 0.0000, -0.4015, 0.4015],   # -0.6777 NOTE 2px orig -0.6040
  [0.0000, -0.0000, -0.0000, -0.0000, 0.0000, -0.0000, -0.0000, 0.0000],  #  0.1034 NOTE 2pz orig  1.0000
  [0.0000, 0.0000, -2.1380, 0.0000, 0.0000, -0.0000, 2.0702, -2.0702],    #  1.5390
  [0.0008, 0.0681, 0.0000, 2.1383, 0.0000, -2.4184, 1.1667, 1.1667],      #  1.5395
  [-0.0699, -4.4676, -0.0000, 0.0345, -0.0000, 1.8161, 1.8737, 1.8737]]   #  1.5793

#[a, c] zeta = 1
s_1 = [[2.22766, 0.154329],
       [0.405771, 0.535328],
       [0.109818, 0.444635]]
s_2 = [[0.994203, -0.0999672],
       [0.231031, 0.399515],
       [0.0751386, 0.700115]]
p_2 = [[0.994203, 0.155916], 
       [0.231031, 0.607684], 
       [0.0751386, 0.391957]]

B_s_1 = [[48.791113, 0.154329],
    [8.887362, 0.535328],
    [2.405267, 0.444635]]

B_s_2 = [[2.236956, -0.099967],
    [0.519821, 0.399513],
    [0.169062, 0.700115]]

B_p_2 = [[2.236956, 0.155916],
    [0.519821, 0.607684],
    [0.169062, 0.391957]]

def calc_coords(x, y, z, l, m, n, coeff_set):
    G_sum = 0
    for v in coeff_set:
        N = (2*v[0]/np.pi)**3/4 * ((8*v[0])**(l+m+n)*math.factorial(l)*math.factorial(m)*math.factorial(n)/(math.factorial(2*l)*math.factorial(2*m)*math.factorial(2*l)))**0.5
        g_v_r = N* (x**l)*(y**m)*(z**n) * np.exp(-1* v[0] * (x**2+y**2+z**2))
        G_sum += (v[1]*g_v_r)
    return G_sum

# k = 0
# n = 0
# l = 0 
# m = 0

little_size = 4
big_size = 7
little_pix = 100
big_pix = int(np.round(little_pix * (big_size/little_size),0))
diff = int((big_pix - little_pix)/2)
x_coords = np.linspace(-little_size, little_size, little_pix)
y_coords = np.linspace(-little_size, little_size, little_pix)
z_coords = np.linspace(-little_size, little_size, little_pix)
X, Y, Z = np.meshgrid(x_coords, y_coords, z_coords)
# B_1s = (X, Y, Z, 
def paddy(orbital, r, azi, elev):
    disp = np.array([r*np.cos(azi)*np.sin(elev),r*np.sin(azi)*np.sin(elev),r*np.cos(elev)])
    disp_pix = [int(np.round(i * little_pix / little_size,0)) for i in disp]
    return np.pad(orbital, (
        (diff + disp_pix[0],diff - disp_pix[0]),
        (diff + disp_pix[1],diff - disp_pix[1]),
        (diff + disp_pix[2],diff - disp_pix[2])))
"""
B_1s =  paddy(calc_coords(X, Y, Z, 0, 0, 0, s_1), 0, 0, 0)
B_2s =  paddy(calc_coords(X, Y, Z, 0, 0, 1, s_2), 0, 0, 0)
B_2px = paddy(calc_coords(X, Y, Z, 1, 1, 1, p_2), 0, 0, 0)
B_2py = paddy(calc_coords(X, Y, Z, 0, 1, 1, p_2), 0, 0, 0)
B_2pz = paddy(calc_coords(X, Y, Z, 1, 1, 1, p_2), 0, 0, 0)#FIXME negative l???
H_1s =  calc_coords(X, Y, Z, 0, 0, 0, s_1)
r = 1.19
H_1s_A = paddy(H_1s, r, 0, np.pi/2)
H_1s_B = paddy(H_1s, r, 2*np.pi/3, np.pi/2)
H_1s_C = paddy(H_1s, r, 4*np.pi/3, np.pi/2)

AOs = [B_1s, B_2s, B_2px, B_2py, B_2pz, H_1s_A, H_1s_B, H_1s_C]
psi = 0
MO = 1
for i in range(0, len(AOs)):
    coeff = BH3_coeff[MO-1][i]
    psi += AOs[i] * coeff

"""
l = 0
m =0
n=0
GA = paddy(calc_coords(X, Y, Z, l, m, n, s_1) * C[0][0], 0.7, 0, np.pi/2)
GB = paddy(calc_coords(X, Y, Z, l, m, n, s_1) * C[1][0], 0.7, np.pi, np.pi/2)
#Antibonding (Should be)
# GA = calc_coords(X, Y, Z_A, k, m, n) * C[0][1]
# GB = calc_coords(X, Y, Z_B, k, m, n) * C[1][1]
#Debug zeros
# GA = np.zeros(GB.shape)
# GB = np.zeros(GB.shape)
# z_coords_comb = np.linspace(-size-(blength/2), size+(blength/2), zixelwidth)
# psiX, psiY, psiZ = np.meshgrid(x_coords, y_coords, z_coords_comb)
# GA_long = np.pad(GA, ((0,0), (0,0), (0,zixelwidth-pixelwidth)))
# GB_long = np.pad(GB, ((0,0), (0,0), (zixelwidth-pixelwidth,0)))
psi = GA + GB

# values = np.abs(psi)**2* np.sign(psi)
values = np.abs(psi) * np.sign(psi)
# values = calculate(X, Y, Z, n, l, m)
values /= np.max(np.abs(values))

valbool = np.greater(np.abs(values), 0.05) # NOTE: does it look better with or without thresholds?
vallimit = np.where(valbool, values, 0)
# grid = pv.examples.load_hydrogen_orbital(3, 2, -2)
# coords = np.linspace(-size, size, pixelwidth**2 * zixelwidth).reshape((pixelwidth,pixelwidth,zixelwidth))

grid = pv.ImageData()
grid.dimensions = np.array(values.shape) +1
grid.cell_data['values'] = values.ravel(order='F')
pl = pv.Plotter()
vol = pl.add_volume(grid, cmap='seismic',clim = [-0.1,0.1], opacity = [1,0,1])
vol.mapper.dataset.center = (0,0,0)
# pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
# pl.add_title(f'MO #{MO} for BH3', font_size=12)
axes = pl.show_grid()
axes.x_title='x'
axes.y_title='y'
axes.z_title='z'
# axes.x_axis_range = (-size*1e10, size*1e10)
# axes.y_axis_range = (-size*1e10, size*1e10)
# axes.z_axis_range = (-size*1e10, size*1e10)
pl.show()
