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
# C = [[0.5489, -1.2115], [0.5489, 1.2115]] #Yayy!
C =[[ 0.63841934, -0.80413047],[ 0.63841934,  0.80413047]] #MINE!!!!!!!
#Bonding psi = 0.5489phi1 + 0.5489phi2
#Energy = -0.5782 Ht
#Anti-Bonding psi = -1.2115phi1 + 1.2115phi2
#Energy = 0.6703 Ht

#BH3 Molecule
#MO2: 1sB 2sB 2pxB 2pyB 2pzB 1sH1 1sH2 1sH3

BH3_coeff = [[-0.9895,  0.0067, -0.0000, -0.0000,  0.0000, -0.0171, -0.0171, -0.0171], #-7.7226
             [-0.3303,  0.1968,  0.0000, -0.0002,  0.0000,  0.3569,  0.3571,  0.3571], #-0.8924
             [ 0.0000, -0.0003, -0.0000, -0.0000, -0.0000, -0.4635,  0.2317,  0.2317], #-0.6778 NOTE 2py orig -0.6040
             [-0.0000,  0.0000, -0.0000,  0.0000, -0.0000,  0.0000, -0.4015,  0.4015], #-0.6777 NOTE 2px orig -0.6040
             [ 0.0000, -0.0000, -0.0000, -0.0000,  0.0000, -0.0000, -0.0000,  0.0000], # 0.1034 NOTE 2pz orig  1.0000
             [ 0.0000,  0.0000, -2.1380,  0.0000,  0.0000, -0.0000,  2.0702, -2.0702], # 1.5390
             [ 0.0008,  0.0681,  0.0000,  2.1383,  0.0000, -2.4184,  1.1667,  1.1667], # 1.5395
             [-0.0699, -4.4676, -0.0000,  0.0345, -0.0000,  1.8161,  1.8737,  1.8737]] # 1.5793

H2O_coeff = [[-9.92676084e-01, -2.28108510e-01,  7.00237461e-16, -1.32626239e-01, -1.40476142e-16, -1.17099426e-01,  1.65886939e-15],
             [-3.22198992e-02,  8.03609345e-01, -2.96135001e-15,  6.30316576e-01,  6.21381673e-16,  7.33030533e-01, -1.02826465e-14],
             [-3.89221693e-17,  1.41012753e-16, -1.59425124e-16,  1.13258665e-15, -1.00000000e+00,  1.76476240e-16, -1.50216085e-16],
             [ 1.25952762e-16,  1.10490196e-15,  6.26324514e-01,  2.26742984e-15, -5.58394029e-17,  1.25336276e-14,  9.25238819e-01],
             [ 4.74586742e-03, -2.00937662e-01, -5.90275596e-16,  7.10564148e-01,  8.84425137e-16, -7.83207169e-01,  9.66396500e-15],
             [ 7.23842444e-03,  1.76839865e-01,  4.45849857e-01, -3.04323263e-01, -4.28099668e-17, -7.36780535e-01, -7.90758094e-01],
             [ 7.23842444e-03,  1.76839865e-01, -4.45849857e-01, -3.04323263e-01, -2.06059050e-16, -7.36780535e-01,  7.90758094e-01]]

#[a, c] zeta = 1
s_1 = [[2.22766,  0.154329],
       [0.405771, 0.535328],
       [0.109818, 0.444635]]
s_2 = [[0.994203, -0.0999672],
       [0.231031,  0.399515],
       [0.0751386, 0.700115]]
p_2 = [[0.994203,  0.155916], 
       [0.231031,  0.607684], 
       [0.0751386, 0.391957]]

H_s_1 = [[3.425251,  0.154329],
         [0.623914,  0.535328],
         [0.168855,  0.444635]]

B_s_1 = [[48.791113, 0.154329],
         [ 8.887362, 0.535328],
         [ 2.405267, 0.444635]]

B_s_2 = [[2.236956, -0.099967],
         [0.519821,  0.399513],
         [0.169062,  0.700115]]

B_p_2 = [[2.236956,  0.155916],
         [0.519821,  0.607684],
         [0.169062,  0.391957]]

def calc_coords(x, y, z, l, m, n, coeff_set):
    G_sum = 0
    for v in coeff_set:
        N = (2*v[0]/np.pi)**3/4 * ((8*v[0])**(l+m+n)*math.factorial(l)*math.factorial(m)*math.factorial(n)/(math.factorial(2*l)*math.factorial(2*m)*math.factorial(2*l)))**0.5
        g_v_r = N* (x**l)*(y**m)*(z**n) * np.exp(-1* v[0] * (x**2+y**2+z**2))
        G_sum += (v[1]*g_v_r)
    return G_sum

little_size = 4
big_size = 7
little_pix = 100
big_pix = int(np.round(little_pix * (big_size/little_size),0))
if big_pix % 2 != little_pix % 2: #Paddy only supports adding even numbers so easiest to keep things even
    big_pix += 1 
diff = int((big_pix - little_pix)/2)
coords = np.linspace(-little_size, little_size, little_pix)
big_coords = np.linspace(-big_size, big_size, big_pix)
X, Y, Z = np.meshgrid(coords, coords, coords)
big_X, big_Y, big_Z = np.meshgrid(big_coords, big_coords, big_coords)

def paddy(orbital, r, azi, elev):
    disp = np.array([r*np.cos(azi)*np.sin(elev),r*np.sin(azi)*np.sin(elev),r*np.cos(elev)])
    disp_pix = [int(np.round(i * little_pix / little_size,0)) for i in disp]
    return np.pad(orbital, (
        (diff + disp_pix[0],diff - disp_pix[0]),
        (diff + disp_pix[1],diff - disp_pix[1]),
        (diff + disp_pix[2],diff - disp_pix[2])))

def BH3():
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
    MO = 2
    for i in range(0, len(AOs)):
        coeff = BH3_coeff[MO-1][i]
        psi += AOs[i] * coeff
    return psi

def H2():
    # Bonding
    GA = paddy(calc_coords(X, Y, Z, 0, 0, 0, s_1) * C[0][0], 0.7, 0, np.pi/2)
    GB = paddy(calc_coords(X, Y, Z, 0, 0, 0, s_1) * C[1][0], 0.7, np.pi, np.pi/2)
    # Antibonding
    # GA = paddy(calc_coords(X, Y, Z, 0, 0, 0, s_1) * C[0][1], 0.7, 0, np.pi/2)
    # GB = paddy(calc_coords(X, Y, Z, 0, 0, 0, s_1) * C[1][1], 0.7, np.pi, np.pi/2)
    psi = GA + GB
    return psi

from pydft import MoleculeBuilder, DFT
def H2O():
    # mol = MoleculeBuilder.print_list_molecules()
    mol = MoleculeBuilder().from_name("h2o")
    dft = DFT(mol, basis='sto3g')
    res = dft.scf(1e-4, verbose=False)
    H2O_coeff = res['orbc']
    print(res['orbe'])
    O_1s =  paddy(calc_coords(X, Y, Z, 0, 0, 0, s_1), 0, 0, 0)
    O_2s =  paddy(calc_coords(X, Y, Z, 0, 0, 1, s_2), 0, 0, 0)
    O_2px = paddy(calc_coords(X, Y, Z, 1, 1, 1, p_2), 0, 0, 0)
    O_2py = paddy(calc_coords(X, Y, Z, 0, 1, 1, p_2), 0, 0, 0)
    O_2pz = paddy(calc_coords(X, Y, Z, 1, 1, 1, p_2), 0, 0, 0)#FIXME negative l???
    H_1s =  calc_coords(X, Y, Z, 0, 0, 0, s_1)
    r = 1.811
    H_1s_A = paddy(H_1s, r, 0, 2.2301)
    H_1s_B = paddy(H_1s, r, np.pi, 2.2301)
    AOs = [O_1s, O_2s, O_2px, O_2py, O_2pz, H_1s_A, H_1s_B]
    psi = 0
    MO = 1
    for i in range(0, len(AOs)):
        coeff = H2O_coeff[MO-1][i]
        psi += AOs[i] * coeff
    return psi

# psi = H2()
psi = BH3()
values = np.abs(psi) * np.sign(psi)
values /= np.max(np.abs(values))

grid = pv.StructuredGrid(big_X, big_Y, big_Z)
grid["values"] = values.ravel(order="F")
grid_point_data = grid.cell_data_to_point_data()
contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.05,-0.01, 0.01, 0.05, 0.2, 0.4, 0.8], scalars="values")
node = grid_point_data.contour(isosurfaces=[0], scalars='values')
pl = pv.Plotter()
pl.add_mesh(contours, scalars="values", cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
# if node.n_cells != 0:
    # pl.add_mesh(node, scalars='values', color='green', opacity=0.2)
# pl.add_title(f'MO #{MO} for BH3', font_size=12) #TODO find a good way of autotitling
pl.show()

# Old Volumetric Rendering
# grid = pv.ImageData()
# grid.dimensions = np.array(values.shape) +1
# grid.cell_data['values'] = values.ravel(order='F')
# pl = pv.Plotter()
# vol = pl.add_volume(grid, cmap='seismic',clim = [-0.1,0.1], opacity = [1,0,1])
# vol.mapper.dataset.center = (0,0,0)
# # pl.add_title(f'Hydrogenic Orbital {n}{orbitals[l]}\n n,l,m=({n},{l},{m}) Z={atomic_Z}', font_size=12, shadow=True)
# # pl.add_title(f'MO #{MO} for BH3', font_size=12)
# axes = pl.show_grid()
# axes.x_title='x'
# axes.y_title='y' #FIXME axes broken for isosurfaces
# axes.z_title='z'
# axes.x_axis_range = (-size*1e10, size*1e10)
# axes.y_axis_range = (-size*1e10, size*1e10)
# axes.z_axis_range = (-size*1e10, size*1e10)
