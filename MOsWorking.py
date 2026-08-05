import numpy as np
import pyvista as pv
import math
from pyqint import PyQInt, MoleculeBuilder, HF, Molecule
import scipy as sp
H_s_1 = [[3.425251, 0.154329],
       [0.623914, 0.535328],
       [0.168855, 0.444635]]

size = 5
pix = 100
coords = np.linspace(-size, size, pix)
X, Y, Z = np.meshgrid(coords, coords, coords, indexing='ij')
grid_spacing = 2*size/pix
dV = grid_spacing**3

def calc_coords(x, y, z, r, l, m, n, coeff_set): 
    G_sum = 0
    for v in coeff_set:
        N = (2*v[0]/np.pi)**0.75 * ((8*v[0])**(l+m+n)*math.factorial(l)*math.factorial(m)*math.factorial(n)/(math.factorial(2*l)*math.factorial(2*m)*math.factorial(2*n)))**0.5
        # g_v_r = N* (x**l)*(y**m)*(z**n) * np.exp(-1* v[0] * (x**2+y**2+z**2))
        g_v_r = N*np.exp(-1* v[0] * ((x-r[0])**2+(y-r[1])**2+(z-r[2])**2))
        # g_v_r = N* ((x-r[0])**l)*((y-r[1]**m))*((z-r[2])**n)*np.exp(-1* v[0] * ((x-r[0])**2+(y-r[1])**2+(z-r[2])**2))
        G_sum += (v[1]*g_v_r)
    return G_sum

def mat_calcs_v2(arrays, bcharges, bpos):
    flarrays = [f.flatten() for f in arrays]
    N = len(arrays)
    S = np.empty((N, N))
    T = np.empty((N, N))
    VAB = np.zeros_like(X)
    for Z, R in zip(bcharges, bpos):
        delta_x = X - R[0]
        delta_y = Y - R[1]
        delta_z = Z - R[2]
        r = np.sqrt(delta_x**2 + delta_y**2 + delta_z**2)
        r[r < 1e-12] = 1e-12 #Avoid division by zero errors
        VAB -= Z / r
    V = np.empty((N, N))
    for i in range(N):
        for j in range(i, N):
            overlap = np.sum(flarrays[i] * flarrays[j])
            S[i, j] = overlap
            S[j, i] = overlap
            d2x = (np.roll(arrays[j], -1, axis=0) - 2*arrays[j] + np.roll(arrays[j], 1, axis=0)) / grid_spacing**2
            d2y = (np.roll(arrays[j], -1, axis=1) - 2*arrays[j] + np.roll(arrays[j], 1, axis=1)) / grid_spacing**2
            d2z = (np.roll(arrays[j], -1, axis=2) - 2*arrays[j] + np.roll(arrays[j], 1, axis=2)) / grid_spacing**2
            kinetic = -0.5 * np.sum(arrays[i] * (d2x+d2y+d2z))
            T[i,j] = kinetic
            T[j, i] = kinetic
            potential = np.sum(arrays[i] * VAB * arrays[j])
            V[i,j] = potential
            V[j,i] = potential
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
def build_C(b_funcs, b_Zs, b_Rs, P, tensor): #Basis Functions, Nuclear Charges, Nuclear Positions, Tetensor (from PyQInt)
    S, T, V = mat_calcs_v2(b_funcs, b_Zs, b_Rs)
    S_eigenvals, S_eigenvecs = np.linalg.eig(S)
    # e_mat = np.rot90(np.flipud(np.diag(S_eigenvals))) # NOTE jank as shit
    U = np.flipud(S_eigenvecs)*-1 #NOTE also jank as shit
    e_mat = np.diag(S_eigenvals)
    X = np.matmul(U, sp.linalg.fractional_matrix_power(e_mat, -0.5))
    H_core = np.add(T, V)
    G = get_G(tensor, P)
    F = np.add(H_core, G)
    F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
    C_prime = np.fliplr(np.linalg.eig(F_prime)[1])
    C = np.matmul(X, C_prime)
    return C

def H2(MO):
    pos = [[0, 0, -0.7], [0, 0, 0.7]]
    charges = [1.0, 1.0]
    H_A = calc_coords(X, Y, Z, pos[0], 0, 0, 0, H_s_1)
    H_B = calc_coords(X, Y, Z, pos[1], 0, 0, 0, H_s_1)
    AOs_temp = [H_A, H_B]
    AOs = [AO/np.sqrt(np.sum(np.abs(AO)**2)) for AO in AOs_temp]
    mol = Molecule('H2')
    mol.add_atom('H', pos[0][0], pos[0][1], pos[0][2])
    mol.add_atom('H', pos[1][0], pos[1][1], pos[1][2])
    res = HF(mol, 'sto3g').rhf()
    tetensor = res['tetensor']
    P = res['density']
    C = build_C(AOs, charges, pos, P, tetensor)
    psi = 0
    for i in range(len(AOs)):
        psi += AOs[i] * C[i][MO-1]
    return psi
psi = H2(1)
values = np.abs(psi)**2 * np.sign(psi)
values /= np.max(np.abs(values))

grid = pv.StructuredGrid(X, Y, Z)
grid["values"] = values.ravel(order="F")
grid_point_data = grid.cell_data_to_point_data()
contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.1, -0.01, 0.01, 0.1, 0.2, 0.4, 0.8], scalars="values")
# node = grid_point_data.contour(isosurfaces=[0], scalars='values')
# contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.1, -0.01, 0.01, 0.1, 0.2, 0.4, 0.8], scalars="values")
# node = grid_point_data.contour(isosurfaces=[0], scalars='values')
pl = pv.Plotter()
pl.add_mesh(contours, scalars=contours["values"].astype(np.float32), cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
# if node.n_cells != 0:
    # pl.add_mesh(node, scalars='values', color='green', opacity=0.2)
pl.show()
