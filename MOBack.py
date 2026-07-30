import numpy as np
import scipy as sp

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
G = np.array([[0.7549, 0.3645], [0.3645, 0.7549]]) #Two-electron TODO
# F = np.add(H_core, G)
# F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
# C_prime = np.fliplr(np.linalg.eig(F_prime)[1])
# C = np.matmul(X, C_prime)
# print(C)

def build_C(S, T, Vs, F):
    S_eigenvals, S_eigenvecs = np.linalg.eig(S)
    e_mat = np.rot90(np.flipud(np.diag(S_eigenvals))) # NOTE jank as shit
    U = np.fliplr(S_eigenvecs) #NOTE also jank as shit
    X = np.matmul(U, sp.linalg.fractional_matrix_power(e_mat, -0.5))
    H_core = np.zeros_like(S)
    for V in Vs:
        H_core = np.add(H_core, V)
    P = np.multiply((1+S[0][1])**-1, np.ones_like(S))
    # F = np.add(H_core, G)
    F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
    C_prime = np.fliplr(np.linalg.eig(F_prime)[1])
    C = np.matmul(X, C_prime)
    return C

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
 [0.0000, 0.0000, 1.1239, 0.0000, 0.0000, 0.0000, 0.4447, -0.4447],
 [0.0000, 0.0000, 0.0000, 1.1239, 0.0000, 0.5135, -0.2569, -0.2569],
 [0.0000, 0.0000, 0.0000, 0.0000, 1.1239, 0.0000, 0.0000, 0.0000],
 [0.1039, 0.2783, 0.0000, 0.5135, 0.0000, 0.7600, 0.0811, 0.0811],
 [0.1040, 0.2784, 0.4447, -0.2569, 0.0000, 0.0811, 0.7600, 0.0812],
 [0.1040, 0.2784, -0.4447, -0.2569, 0.0000, 0.0811, 0.0812, 0.7600]]

V_BH3 = [[-25.6690, -3.8155, 0.0000, 0.0001, 0.0000, -3.3930, -3.3949, -3.3949],
 [-3.8155, -5.6721, 0.0000, 0.0001, 0.0000, -4.5180, -4.5192, -4.5192],
[0.0000, 0.0000, -5.7414, 0.0000, 0.0000, 0.0000, -2.6214, 2.6214],
[0.0001, 0.0001, 0.0000, -5.7416, 0.0000, -3.0274, 1.5144, 1.5144],
[0.0000, 0.0000, 0.0000, 0.0000, -5.4330, 0.0000, 0.0000, 0.0000],
[-3.3930, -4.5180, 0.0000, -3.0274, 0.0000, -5.8338, -2.7560, -2.7560],
[-3.3949, -4.5192, -2.6214, 1.5144, 0.0000, -2.7560, -5.8350, -2.7577],
[-3.3949, -4.5192, 2.6214, 1.5144, 0.0000, -2.7560, -2.7577, -5.8350]]
from pydft import MoleculeBuilder, DFT
mol = MoleculeBuilder().from_name("borane")
dft = DFT(mol, basis='sto3g')
res = dft.scf(1e-6, verbose=False).rhf
F = res['fock']
# print(np.round(build_C(np.transpose(S_BH3), np.transpose(T_BH3), np.transpose(V_BH3), F),4))
print(res['orbe'])
