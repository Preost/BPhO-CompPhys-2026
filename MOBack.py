import numpy as np
import scipy as sp
import math

S = np.array([[1.000, 0.6593], [0.6593, 1.000]]) #TODO
# S_eigenvals, S_eigenvecs = np.linalg.eig(S)
# e_mat = np.rot90(np.flipud(np.diag(S_eigenvals))) # NOTE jank as shit
# U = np.fliplr(S_eigenvecs) #NOTE also jank as shit
# X = np.matmul(U, sp.linalg.fractional_matrix_power(e_mat, -0.5))
# print(X)
T = np.array([[0.7600, 0.2365], [0.2365, 0.7600]]) #Kinetic TODO
V1 = np.array([[-1.2266, -0.5974], [-0.5974, -0.6538]]) #Nuc. Attr. TODO
V2 = np.array([[-0.6538, -0.5974], [-0.5874, -1.2266]]) #Nuc. Attr. TODO

# H_core = np.add(T, np.add(V1, V2))

# P = np.multiply((1+S[0][1])**-1, np.ones_like(S))
P = [[0.6027,0.6027],
[0.6027, 0.6027]]
G = np.array([[0.7549, 0.3645], [0.3645, 0.7549]]) #Two-electron TODO
# F = np.add(H_core, G)
# F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
# C_prime = np.fliplr(np.linalg.eig(F_prime)[1])
# C = np.matmul(X, C_prime)
# print(C)

def build_C():
    S, T, V = mat_calcs([GA, GB])
    S_eigenvals, S_eigenvecs = np.linalg.eig(S)
    e_mat = np.rot90(np.flipud(np.diag(S_eigenvals))) # NOTE jank as shit
    U = np.fliplr(S_eigenvecs) #NOTE also jank as shit
    X = np.matmul(U, sp.linalg.fractional_matrix_power(e_mat, -0.5))
    H_core = np.zeros_like(S)
    # for V in Vs:
    H_core = np.add(H_core, V)
    P = np.multiply((1+S[0][1])**-1, np.ones_like(S))
    G = get_G(tetensor)
    F = np.add(H_core, G)
    F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
    C_prime = np.fliplr(np.linalg.eig(F_prime)[1])
    C = np.matmul(X, C_prime)
    return C

# s_1 = [[2.22766, 0.154329],
#        [0.405771, 0.535328],
#        [0.109818, 0.444635]]
# s_2 = [[0.994203, -0.0999672],
#        [0.231031, 0.399515],
#        [0.0751386, 0.700115]]
# p_2 = [[0.994203, 0.155916], 
#        [0.231031, 0.607684], 
#        [0.0751386, 0.391957]]

s_1 = [[3.425251, 0.154329],
       [0.623914, 0.535328],
       [0.168855, 0.444635]]

def calc_coords(x, y, z, l, m, n, coeff_set):
    G_sum = 0
    for v in coeff_set:
        N = (2*v[0]/np.pi)**0.75 #* ((8*v[0])**(l+m+n)*math.factorial(l)*math.factorial(m)*math.factorial(n)/(math.factorial(2*l)*math.factorial(2*m)*math.factorial(2*n)))**0.5
        g_v_r = N* (x**l)*(y**m)*(z**n) * np.exp(-1* v[0] * (x**2+y**2+z**2))
        G_sum += (v[1]*g_v_r)
    return G_sum

little_size = 3
big_size = 7
little_pix =100
big_pix = int(np.round(little_pix * (big_size/little_size),0))
if big_pix % 2 != little_pix % 2: #Paddy only supports adding even numbers so easiest to keep things even
    big_pix += 1 
diff = int(np.round((big_pix - little_pix)/2,0))
coords = np.linspace(-little_size, little_size, little_pix)
big_coords = np.linspace(-big_size, big_size, big_pix-1) # NOTE jank as shit
X, Y, Z = np.meshgrid(coords, coords, coords, indexing='ij')
big_X, big_Y, big_Z = np.meshgrid(big_coords, big_coords, big_coords, indexing='ij')

dx = X[1,0,0] - X[0,0,0]
dy = Y[0,1,0] - Y[0,0,0]
dz = Z[0,0,1] - Z[0,0,0]

def paddy(orbital, r, azi, elev):
    disp = np.array([r*np.cos(azi)*np.sin(elev), r*np.sin(azi)*np.sin(elev), r*np.cos(elev)])
    disp_pix = [int(np.round(i * little_pix / little_size,0)) for i in disp]
    return np.pad(orbital, (
        (diff + disp_pix[0], diff - disp_pix[0]),
(diff + disp_pix[1], diff - disp_pix[1]),
        (diff + disp_pix[2], diff - disp_pix[2])))

grid_spacing = 2*little_size/little_pix
dV = grid_spacing**3

GA = paddy(calc_coords(X, Y, Z, 0, 0, 0, s_1), 0.7, 0, np.pi/2)
GA /= np.sqrt(np.sum(np.abs(GA)**2)*dV)
GB = paddy(calc_coords(X, Y, Z, 0, 0, 0, s_1), 0.7, np.pi, np.pi/2)
GB /= np.sqrt(np.sum(np.abs(GB)**2)*dV)
# GA_vec = GA.flatten()
# GB_vec = GB.flatten()
# print(np.sum(GA_vec * GB_vec*dV))
R = np.array([[0.7, 0.0, 0.0],   # nucleus 1
              [-0.7, 0.0, 0.0]]) # nucleus 2

Zcharges = np.array([1.0, 1.0])
VAB = np.zeros_like(big_X)

for ZA, RA in zip(Zcharges, R):
    delta_x = big_X - RA[0]
    delta_y = big_Y - RA[1]
    delta_z = big_Z - RA[2]
    r = np.sqrt(delta_x**2 + delta_y**2 + delta_z**2)
    # avoid dividing by zero
    r[r < 1e-12] = 1e-12
    VAB -= ZA / r
def mat_calcs(arrays):
    flarrays = [f.flatten() for f in arrays]
    N = len(arrays)
    S = np.empty((N, N))
    T = np.empty((N, N))
    V = np.empty((N, N))
    for i in range(N):
for j in range(N):
            #OVERLAP (S)
            S[i,j] = np.sum(flarrays[i] * flarrays[j])*dV
            #KINETIC (T) + POTENTIAL (V)
            d2x = (np.roll(arrays[j], -1, axis=0) - 2*arrays[j] + np.roll(arrays[j], 1, axis=0)) / dx**2
            d2y = (np.roll(arrays[j], -1, axis=1) - 2*arrays[j] + np.roll(arrays[j], 1, axis=1)) / dy**2
            d2z = (np.roll(arrays[j], -1, axis=2) - 2*arrays[j] + np.roll(arrays[j], 1, axis=2)) / dz**2
            T[i,j] = -0.5 * np.sum(arrays[i] * (d2x+d2y+d2z)) * dx * dy * dz
    V[i,j] = np.sum(arrays[i] * VAB * arrays[j]) * dV
    return S, T, V
# mat_calcs([GA, GB])
"""PYQINT
from pyqint import PyQInt, CGF
from copy import deepcopy
integrator = PyQInt()
cgf1 = CGF([0.0, 0.0, 0.7])

cgf1.add_gto(0.154329, 3.425251, 0, 0, 0)
cgf1.add_gto(0.535328, 0.623914, 0, 0, 0)
cgf1.add_gto(0.444635, 0.168855, 0, 0, 0)

cgf2 = deepcopy(cgf1)
cgf2.p[2] = -0.7
print(cgf2.get_amp(0, 0, -0.65))

print(integrator.overlap(cgf1, cgf2))
"""
def overlap_matrix(arrays):
    dV=(2*little_size/little_pix)**3
    # dV =100000
    dV = 1.0
    vecs = [a.ravel().copy() for a in arrays]
    for v in vecs:
        v /= np.sqrt(np.dot(v, v) * dV)
    n = len(vecs)
    S = np.empty((n,n))
    # S = np.eye(n)
    for i in range(n):
        for j in range( n): #upper triangle
            overlap = np.dot(vecs[i], vecs[j]) # * dV
            S[i, j] = overlap
            # S[j, i] = overlap
    return S 
# print(overlap_matrix([GA,GB]))
grid_spacing = little_size/little_pix
# print(grid_spacing)
# print(big_size/big_pix)
def overlap_mollz(b_funcs):
    n = len(b_funcs)
    flat_b_funcs = np.array([b.flatten(order='C') for b in b_funcs])
    overlap_matrix = (flat_b_funcs @ flat_b_funcs.T)  #* grid_spacing**3
    return overlap_matrix
# print(overlap_mollz([GA, GB]))
"""
S_BH3 = [[1.0000, 0.2693, 0.0000, 0.0000, 0.0000, 0.2282, 0.2284, 0.2284],
         [0.2693, 1.0000, 0.0000, 0.0000, 0.0000, 0.7734, 0.7736, 0.7736],
         [0.0000, 0.0000, 1.0000, 0.0000, 0.0000, 0.0000, 0.4704,-0.4704],
         [0.0000, 0.0000, 0.0000, 1.0000, 0.0000, 0.5433,-0.2717,-0.2717],
         [0.0000, 0.0000, 0.0000, 0.0000, 1.0000, 0.0000, 0.0000, 0.0000],
         [0.2282, 0.7734, 0.0000, 0.5433, 0.0000, 1.0000, 0.4448, 0.4448],
         [0.2284, 0.7736, 0.4704,-0.2717, 0.0000, 0.4448, 1.0000, 0.4450],
         [0.2284, 0.7736,-0.4704,-0.2717, 0.0000, 0.4448, 0.4450, 1.0000]]

T_BH3 = [[10.8263,-0.0480, 0.0000, 0.0000, 0.0000, 0.1039, 0.1040, 0.1040],
         [-0.0480, 0.3592, 0.0000, 0.0000, 0.0000, 0.2783, 0.2784, 0.2784],
         [ 0.0000, 0.0000, 1.1239, 0.0000, 0.0000, 0.0000, 0.4447,-0.4447],
         [ 0.0000, 0.0000, 0.0000, 1.1239, 0.0000, 0.5135,-0.2569,-0.2569],
         [ 0.0000, 0.0000, 0.0000, 0.0000, 1.1239, 0.0000, 0.0000, 0.0000],
         [ 0.1039, 0.2783, 0.0000, 0.5135, 0.0000, 0.7600, 0.0811, 0.0811],
         [ 0.1040, 0.2784, 0.4447,-0.2569, 0.0000, 0.0811, 0.7600, 0.0812],
         [ 0.1040, 0.2784,-0.4447,-0.2569, 0.0000, 0.0811, 0.0812, 0.7600]]

V_BH3 = [[-25.6690, -3.8155,  0.0000,  0.0001,  0.0000, -3.3930, -3.3949, -3.3949],
         [ -3.8155, -5.6721,  0.0000,  0.0001,  0.0000, -4.5180, -4.5192, -4.5192],
         [  0.0000,  0.0000, -5.7414,  0.0000,  0.0000,  0.0000, -2.6214,  2.6214],
         [  0.0001,  0.0001,  0.0000, -5.7416,  0.0000, -3.0274,  1.5144,  1.5144],
         [  0.0000,  0.0000,  0.0000,  0.0000, -5.4330,  0.0000,  0.0000,  0.0000],
         [ -3.3930, -4.5180,  0.0000, -3.0274,  0.0000, -5.8338, -2.7560, -2.7560],
         [ -3.3949, -4.5192, -2.6214,  1.5144,  0.0000, -2.7560, -5.8350, -2.7577],
         [ -3.3949, -4.5192,  2.6214,  1.5144,  0.0000, -2.7560, -2.7577, -5.8350]]
"""
# from pydft import MoleculeBuilder, DFT
from pyqint import PyQInt, MoleculeBuilder, HF
mol = MoleculeBuilder().from_name("H2")
res = HF(mol, 'sto3g').rhf()
# res = dft.scf(1e-6, verbose=False)
# F = res['fock']
# print(np.round(build_C(np.transpose(S_BH3), np.transpose(T_BH3), np.transpose(V_BH3), F),4))
tetensor = res['tetensor']
# P = res['density']
# print(tetensor.flatten())
# print(np.sum(tetensor))
# print(tetensor.shape)
def get_G(tensor):
    G = np.zeros_like(P)
    for i in range(2):
        for j in range(2):
            kl_sum = 0
            for k in range(2): #2 because 2x2 schtuffs
                for l in range(2):
                    P_val = P[k][l]
                    crap = tetensor[i][j][l][k]- 0.5*tetensor[i][k][l][j]
                    kl_sum += P_val * crap
            G[i, j] = kl_sum
    return(G)
# print(get_G(tetensor))
print(build_C())
