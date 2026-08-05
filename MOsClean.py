import numpy as np
import math
import pyvista as pv
from pyqint import PyQInt, MoleculeBuilder, HF, Molecule
import scipy as sp

#Coefficients from Elements of Electronic Structure Theory
#TODO Neaten up when expanding to Carbon, Oxygen etc.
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

BH3_coeff = [[-0.9895,  0.0067, -0.0000, -0.0000,  0.0000, -0.0171, -0.0171, -0.0171], #-7.7226
             [-0.3303,  0.1968,  0.0000, -0.0002,  0.0000,  0.3569,  0.3571,  0.3571], #-0.8924
             [ 0.0000, -0.0003, -0.0000, -0.0000, -0.0000, -0.4635,  0.2317,  0.2317], #-0.6778 NOTE 2py orig -0.6040
             [-0.0000,  0.0000, -0.0000,  0.0000, -0.0000,  0.0000, -0.4015,  0.4015], #-0.6777 NOTE 2px orig -0.6040
             [ 0.0000, -0.0000, -0.0000, -0.0000,  0.0000, -0.0000, -0.0000,  0.0000], # 0.1034 NOTE 2pz orig  1.0000
             [ 0.0000,  0.0000, -2.1380,  0.0000,  0.0000, -0.0000,  2.0702, -2.0702], # 1.5390
             [ 0.0008,  0.0681,  0.0000,  2.1383,  0.0000, -2.4184,  1.1667,  1.1667], # 1.5395
             [-0.0699, -4.4676, -0.0000,  0.0345, -0.0000,  1.8161,  1.8737,  1.8737]] # 1.5793

#Set up grids
little_size = 3
big_size = 7
little_pix = 100
big_pix = int(np.round(little_pix * (big_size/little_size),0))
if big_pix % 2 != little_pix % 2: #Paddy only supports adding even numbers so easiest to keep things even
    big_pix += 1 
diff = int(np.round((big_pix - little_pix)/2,0))
coords = np.linspace(-little_size, little_size, little_pix)
big_coords = np.linspace(-big_size, big_size, big_pix)
X, Y, Z = np.meshgrid(coords, coords, coords, indexing='ij')
big_X, big_Y, big_Z = np.meshgrid(big_coords, big_coords, big_coords, indexing='ij')

dx = X[1,0,0] - X[0,0,0]
dy = Y[0,1,0] - Y[0,0,0]
dz = Z[0,0,1] - Z[0,0,0]

grid_spacing = 2*little_size/little_pix
dV = grid_spacing**3

#Gaussian Basis Functions 
def calc_coords(x, y, z, l, m, n, coeff_set): 
    G_sum = 0
    for v in coeff_set:
        N = (2*v[0]/np.pi)**0.75 * ((8*v[0])**(l+m+n)*math.factorial(l)*math.factorial(m)*math.factorial(n)/(math.factorial(2*l)*math.factorial(2*m)*math.factorial(2*n)))**0.5
        g_v_r = N* (x**l)*(y**m)*(z**n) * np.exp(-1* v[0] * (x**2+y**2+z**2))
        G_sum += (v[1]*g_v_r)
    return G_sum

#Pad Gaussians
def paddy(orbital, r, azi, elev):
    disp = np.array([r*np.cos(azi)*np.sin(elev), r*np.sin(azi)*np.sin(elev), r*np.cos(elev)])
    # print(disp)
    disp_pix = [int(np.round(i * little_pix / little_size,0)) for i in disp]
    return np.pad(orbital, (
        (diff + disp_pix[0], diff - disp_pix[0]),
        (diff + disp_pix[1], diff - disp_pix[1]),
        (diff + disp_pix[2], diff - disp_pix[2])),
                  mode='linear_ramp')

def mat_calcs(arrays, Zcharges, R):
    flarrays = [f.flatten() for f in arrays]
    N = len(arrays)
    S = np.empty((N, N))
    T = np.empty((N, N))
    VAB = np.zeros_like(big_X)
    for ZA, RA in zip(Zcharges, R):
        delta_x = big_X - RA[0]
        delta_y = big_Y - RA[1]
        delta_z = big_Z - RA[2]
        r = np.sqrt(delta_x**2 + delta_y**2 + delta_z**2)
        r[r < 1e-12] = 1e-12 #Avoid division by zero errors
        VAB -= ZA / r
    V = np.empty((N, N))
    for i in range(N):
        for j in range(N):
            #Overlap S
            S[i,j] = np.sum(flarrays[i] * flarrays[j])*dV
            #Kinetic T
            d2x = (np.roll(arrays[j], -1, axis=0) - 2*arrays[j] + np.roll(arrays[j], 1, axis=0)) / dx**2
            d2y = (np.roll(arrays[j], -1, axis=1) - 2*arrays[j] + np.roll(arrays[j], 1, axis=1)) / dy**2
            d2z = (np.roll(arrays[j], -1, axis=2) - 2*arrays[j] + np.roll(arrays[j], 1, axis=2)) / dz**2
            T[i,j] = -0.5 * np.sum(arrays[i] * (d2x+d2y+d2z)) * dx * dy * dz
            #Potential V
            V[i,j] = np.sum(arrays[i] * VAB * arrays[j]) * dV
    return S, T, V

def get_G(tensor, P):
    G = np.zeros_like(P)
    N = len(G)
    for i in range(N):
        for j in range(N):
            kl_sum = 0
            for k in range(N): 
                for l in range(N):
                    P_val = P[k][l]
                    crap = tensor[i][j][l][k]- 0.5*tensor[i][k][l][j]
                    kl_sum += P_val * crap
            G[i, j] = kl_sum
    return G

#Coefficient Matrix 
def build_C(b_funcs, b_Zs, b_Rs, density, tensor): #Basis Functions, Nuclear Charges, Nuclear Positions, Tetensor (from PyQInt)
    S, T, V = mat_calcs(b_funcs, b_Zs, b_Rs)
<<<<<<< HEAD
    # mol = MoleculeBuilder().from_name("borane")
    # res = HF(mol, 'sto3g').rhf()
    # print(res['cgfs'])
    # print(S)
    # return
    # print(S, T, V)
=======
>>>>>>> refs/remotes/origin/main
    S_eigenvals, S_eigenvecs = np.linalg.eig(S)
    e_mat = np.rot90(np.flipud(np.diag(S_eigenvals))) # NOTE jank as shit
    U = np.fliplr(S_eigenvecs) #NOTE also jank as shit
    X = np.matmul(U, sp.linalg.fractional_matrix_power(e_mat, -0.5))
    H_core = np.add(T, V)
    # P = np.multiply((1+S[0][1])**-1, np.ones_like(S))
    # P = density
    # print(P)
    G = get_G(tensor, density)
    F = np.add(H_core, G)
    F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
<<<<<<< HEAD
    # print(np.linalg.eig(F_prime))
=======
>>>>>>> refs/remotes/origin/main
    C_prime = np.fliplr(np.linalg.eig(F_prime)[1])
    C = np.matmul(X, C_prime)
    return C

def H2():
    mol = MoleculeBuilder().from_name("H2")
    res = HF(mol, 'sto3g').rhf()
    tetensor = res['tetensor']
    density = res['density']
# print(res['overlap'])
    GA = paddy(calc_coords(X, Y, Z, 0, 0, 0, H_s_1), 0.7, 0, np.pi/2)
    GB = paddy(calc_coords(X, Y, Z, 0, 0, 0, H_s_1), 0.7, np.pi, np.pi/2)
    for AO in [GA, GB]:
        AO /= np.sqrt(np.sum(np.abs(AO)**2)*dV)

<<<<<<< HEAD
    C = build_C([GA, GB], [1.0,1.0], [[0.7,0,0],[-0.7,0,0]], density, tetensor)
    #Bonding H2
    psi = (GA*C[0][0]) + (GB*C[1][0])
    #Antibonding H2
    # psi = (GA*C[0][1]) + (GB*C[1][1])
=======
    C = build_C([GA, GB], [1.0,1.0], [[0.7,0,0],[-0.7,0,0]], tetensor)
    psi = (GA*C[0][0]) + (GB*C[1][0]) #Bonding H2
    # psi = (GA*C[0][1]) + (GB*C[1][1]) #Antibonding H2
>>>>>>> refs/remotes/origin/main
    return psi

def BH3():
    # print(res['overlap'])

    mol = Molecule('borane')
    mol.add_atom('B', 0.0, 0.0, 0.0)
    mol.add_atom('H', 1.19, 0.0, 0.0)
    mol.add_atom('H', -0.595, 1.03057, 0.0)
    mol.add_atom('H', -0.595, -1.0357, 0.0)
    # print(mol)
    # mol = MoleculeBuilder().from_name("borane")
    res = HF(mol, 'sto3g').rhf()
    tetensor = res['tetensor']
    density = res['density']
    B_1s =  paddy(calc_coords(X, Y, Z, 0, 0, 0, B_s_1), 0, 0, 0)
    B_2s =  paddy(calc_coords(X, Y, Z, 0, 0, 0, B_s_2), 0, 0, 0)
    B_2px = paddy(calc_coords(X, Y, Z, 1, 0, 0, B_p_2), 0, 0, 0)
    B_2py = paddy(calc_coords(X, Y, Z, 0, 1, 0, B_p_2), 0, 0, 0)
    B_2pz = paddy(calc_coords(X, Y, Z, 0, 0, 1, B_p_2), 0, 0, 0)#FIXME negative l???
    H_1s =  calc_coords(X, Y, Z, 0, 0, 0, H_s_1)
    r = 1.19
    H_1s_A = paddy(H_1s, r, 0, np.pi/2)
    H_1s_B = paddy(H_1s, r, 2*np.pi/3, np.pi/2)
    H_1s_C = paddy(H_1s, r, 4*np.pi/3, np.pi/2)

    for AO in [B_1s, B_2s, B_2px, B_2py, B_2pz, H_1s_A, H_1s_B, H_1s_C]:
        AO /= np.sqrt(np.sum(np.abs(AO)**2)*dV)
    charges = [5.0, 5.0, 5.0, 5.0, 5.0, 1.0, 1.0, 1.0] #TODO dict for charges? NOTE How do you want to do this?
    positions = [[0,0,0],
                 [0,0,0],
                 [0,0,0],
                 [0,0,0], 
                 [0,0,0], 
                 [ 1.19000000e+00,  0.00000000e+00, 7.28664845e-17], 
                 [-5.95000000e-01,  1.03057023e+00, 7.28664845e-17], 
                 [-5.95000000e-01, -1.03057023e+00, 7.28664845e-17]]
    psi = 0
    MO = 2
    # C = build_C(AOs, charges, positions, density, tetensor)
    # print(C)
    # print(C)
    C = BH3_coeff
    for i in range(0, len(AOs)):
        coeff = C[i][MO-1]
        psi += AOs[i] * coeff
    return psi
psi = BH3()
# mol = MoleculeBuilder().from_name("borane")
# res = HF(mol, 'sto3g').rhf()
# print(res['density'])
values = np.abs(psi)**2 * np.sign(psi)
values /= np.max(np.abs(values))

grid = pv.StructuredGrid(big_X, big_Y, big_Z)
grid["values"] = values.ravel(order="F")
grid_point_data = grid.cell_data_to_point_data()
<<<<<<< HEAD
contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.1, -0.01, -0.005, -0.001, 0.001, 0.005, 0.01, 0.1, 0.2, 0.4, 0.8], scalars="values")
# node = grid_point_data.contour(isosurfaces=[0], scalars='values')
# print(node)
=======
contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.1, -0.01, 0.01, 0.1, 0.2, 0.4, 0.8], scalars="values")
node = grid_point_data.contour(isosurfaces=[0], scalars='values')
>>>>>>> refs/remotes/origin/main
pl = pv.Plotter()

pl.add_mesh(contours, scalars=contours["values"].astype(np.float32), cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
# if node.n_cells != 0:
    # pl.add_mesh(node, scalars='values', color='green', opacity=0.2)
pl.show()

