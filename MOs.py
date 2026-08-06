import numpy as np
import pyvista as pv
import math
from pyqint import PyQInt, MoleculeBuilder, HF, Molecule
import scipy as sp

H_s_1 = [[3.425251, 0.154329],
         [0.623914, 0.535328],
         [0.168855, 0.444635]]

B_s_1 = [[48.791113, 0.154329],
         [8.887362, 0.535328],
         [2.405267, 0.444635]]
B_s_2 = [[2.236956,-0.099967],
         [0.519821, 0.399513],
         [0.169062, 0.700115]]
B_p_2 = [[2.236956, 0.155916],
         [0.519821, 0.607684],
         [0.169062, 0.391957]]

O_s_1 = [[130.709320, 0.154329],
         [23.808861, 0.535328],
         [6.443608, 0.444635]]
O_s_2 = [[5.033151,-0.099967],
         [1.169596, 0.399513],
         [0.380389, 0.700115]]
O_p_2 = [[5.033131, 0.155916],
         [1.169596, 0.607684],
         [0.380389, 0.391957]]

C_s_1 = [[71.616837, 0.154329],
         [13.045096, 0.535328],
         [3.530512, 0.444635]]
C_s_2 = [[2.941249,-0.099967],
         [0.683483, 0.399513],
         [0.222290, 0.700115]]
C_p_2 = [[2.941249, 0.155916],
         [0.683483, 0.607684],
         [0.222290, 0.391957]]

size = 5
pix = 200
coords = np.linspace(-size, size, pix)
X, Y, Z = np.meshgrid(coords, coords, coords, indexing='ij')
grid_spacing = 2*size/pix
dA = grid_spacing**2
dV = grid_spacing**3

def calc_coords(x, y, z, r, l, m, n, coeff_set): 
    xx = x-r[0]
    yy = y-r[1]
    zz = z-r[2]
    no_v = (xx**l)*(yy**m)*(zz**n)
    r_squared = xx**2+yy**2+zz**2
    fact_lmn = math.factorial(l)*math.factorial(m)*math.factorial(n)
    fact_double_lmn = math.factorial(2*l)*math.factorial(2*m)*math.factorial(2*n)
    G_sum = 0
    for v in coeff_set:
        N = (2*v[0]/np.pi)**0.75 * ((8*v[0])**(l+m+n)*fact_lmn/fact_double_lmn)**0.5
        g_v_r = N * no_v*np.exp(-1* v[0] * r_squared)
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
        # r[r < 1e-12] = 1e-12 #Avoid division by zero errors
        VAB -= Z / r
    V = np.empty((N, N))
    for i in range(N):
        for j in range(i, N):
            overlap = np.sum(arrays[i] * arrays[j])
            S[i, j] = overlap
            S[j, i] = overlap #symmetry about axis
            d2x = (np.roll(arrays[j], -1, axis=0) - 2*arrays[j] + np.roll(arrays[j], 1, axis=0)) / dA
            d2y = (np.roll(arrays[j], -1, axis=1) - 2*arrays[j] + np.roll(arrays[j], 1, axis=1)) / dA
            d2z = (np.roll(arrays[j], -1, axis=2) - 2*arrays[j] + np.roll(arrays[j], 1, axis=2)) / dA
            kinetic = -0.5 * np.sum(arrays[i] * (d2x+d2y+d2z))
            T[i, j] = kinetic
            T[j, i] = kinetic
            potential = np.sum(arrays[i] * VAB * arrays[j])
            V[i, j] = potential
            V[j, i] = potential
    return S, T, V

# Two-Electron Matrix
def get_G(tensor, P):
    G = np.zeros_like(P)
    N = len(G)
    for i in range(N):
        for j in range(N):
            kl_sum = 0
            for k in range(N): 
                for l in range(N):
                    P_val = P[k][l]
                    crap = tensor[i][j][l][k]- 0.5*tensor[i][k][l][j] #TODO rename this
                    kl_sum += P_val * crap
            G[i, j] = kl_sum
    return G

# Coefficient Matrix 
def build_C(b_funcs, b_Zs, b_Rs, P, tensor, res): #Basis Functions, Nuclear Charges, Nuclear Positions, Tetensor (from PyQInt)
    #NOTE S is correct, T is acceptable, V is way off
    S, T, V = mat_calcs_v2(b_funcs, b_Zs, b_Rs)
    V = res['nuclear']
    S_eigenvals, S_eigenvecs = np.linalg.eigh(S)
    #NOTE FLIPPED/UNFLIPPED MATTERS A LOT
    # e_mat = np.rot90(np.flipud(np.diag(S_eigenvals))) # NOTE jank as shit
    # U = np.flipud(S_eigenvecs)*-1 #NOTE also jank as shit
    # U = -1* S_eigenvecs #NOTE also jank as shit
    U = S_eigenvecs
    e_mat = np.diag(S_eigenvals)
    # X = np.matmul(U, np.real(sp.linalg.fractional_matrix_power(e_mat, -0.5)))
    X = res['transform']
    H_core = np.add(T, V)
    G = get_G(tensor, P)
    F = np.add(H_core, G)
    F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
    # C_prime = np.fliplr(np.linalg.eig(F_prime)[1]) #NOTE is this wrong?
    energies, C_prime = np.linalg.eigh(F_prime)
    # energies = np.flip(np.linalg.eig(F_prime)[0])
    # C_prime = np.linalg.eig(F_prime)[1] #NOTE is this wrong?
    C = np.matmul(X, C_prime)
    # print(np.round((C-res['orbc']), 4))
    return C, energies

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
    C, energies = build_C(AOs, charges, pos, P, tetensor, res)
    # C, energies = res['orbc'], res['orbe']
    psi = 0
    for i in range(len(AOs)):
        psi += AOs[i] * C[i][MO-1]
    return psi, energies[MO-1]

def BH3(MO):
    pos = [[0,0,0], [0,0,0], [0,0,0], [0,0,0], [0,0,0], [1.19, 0, 0], [-0.595,  1.03057023,  0], [-0.595, -1.03057023,  0]]
    charges = [5, 5, 5, 5, 5, 1, 1, 1]
    coeffs = [B_s_1, B_s_2, B_p_2, B_p_2, B_p_2, H_s_1, H_s_1, H_s_1]
    ints = [[0, 0, 0], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0], [0, 0, 0], [0, 0, 0]]
    AOs = []
    for i in range(len(pos)):
        CGF = calc_coords(X, Y, Z, pos[i], ints[i][0], ints[i][1], ints[i][2], coeffs[i])
        CGF /= np.sqrt(np.sum(np.abs(CGF)**2))
        AOs.append(CGF)
    mol = Molecule('BH3')
    mol.add_atom('B', pos[0][0], pos[0][1], pos[0][2])
    mol.add_atom('H', pos[5][0], pos[5][1], pos[5][2])
    mol.add_atom('H', pos[6][0], pos[6][1], pos[6][2])
    mol.add_atom('H', pos[7][0], pos[7][1], pos[7][2])
    res = HF(mol, 'sto3g').rhf()
    tetensor = res['tetensor']
    P = res['density']
    C, energies = build_C(AOs, charges, pos, P, tetensor, res)
    # C, energies = res['orbc'], res['orbe']
    psi = 0
    for i in range(len(AOs)):
        psi += AOs[i] * C[i][MO-1]
    return psi, energies[MO-1]

def H2O(MO):
    pos = [[0,0,0], [0,0,0], [0,0,0], [0,0,0], [0,0,0], [0, 1.42, -1.908], [0, -1.42, -1.908]] 
    charges = [8, 8, 8, 8, 8, 1, 1]
    coeffs = [O_s_1, O_s_2, O_p_2, O_p_2, O_p_2, H_s_1, H_s_1]
    ints = [[0, 0, 0], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0], [0, 0, 0]]
    AOs = []
    for i in range(len(pos)):
        CGF = calc_coords(X, Y, Z, pos[i], ints[i][0], ints[i][1], ints[i][2], coeffs[i])
        CGF /= np.sqrt(np.sum(np.abs(CGF)**2))
        AOs.append(CGF)
    mol = Molecule('H20')
    mol.add_atom('O', pos[0][0], pos[0][1], pos[0][2])
    mol.add_atom('H', pos[5][0], pos[5][1], pos[5][2])
    mol.add_atom('H', pos[6][0], pos[6][1], pos[6][2])
    res = HF(mol, 'sto3g').rhf()
    tetensor = res['tetensor']
    P = res['density']
    C, energies = build_C(AOs, charges, pos, P, tetensor, res)
    # C, energies = res['orbc'], res['orbe']
    psi = 0
    for i in range(len(AOs)):
        psi += AOs[i] * C[i][MO-1]
    return psi, energies[MO-1]

def CH4(MO):
    pos = [[0,0,0], [0,0,0], [0,0,0], [0,0,0], [0, 0, 0], [0.635085296, 0.635085296, 0.635085296], [0.635085296, -0.635085296, -0.635085296], [-0.635085296, 0.635085296, -0.635085296], [-0.635085296, -0.635085296, 0.635085296]]
    charges = [6, 6, 6, 6, 6, 1, 1, 1, 1]
    coeffs = [C_s_1, C_s_2, C_p_2, C_p_2, C_p_2, H_s_1, H_s_1, H_s_1, H_s_1]
    ints = [[0, 0, 0], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]]
    AOs = []
    for i in range(len(pos)):
        CGF = calc_coords(X, Y, Z, pos[i], ints[i][0], ints[i][1], ints[i][2], coeffs[i])
        CGF /= np.sqrt(np.sum(np.abs(CGF)**2))
        AOs.append(CGF)
    mol = Molecule('CH4')
    mol.add_atom('C', pos[0][0], pos[0][1], pos[0][2])
    mol.add_atom('H', pos[5][0], pos[5][1], pos[5][2])
    mol.add_atom('H', pos[6][0], pos[6][1], pos[6][2])
    mol.add_atom('H', pos[7][0], pos[7][1], pos[7][2])
    mol.add_atom('H', pos[8][0], pos[8][1], pos[8][2])
    res = HF(mol, 'sto3g').rhf()
    tetensor = res['tetensor']
    P = res['density']
    C, energies = build_C(AOs, charges, pos, P, tetensor, res)
    # C, energies = res['orbc'], res['orbe']
    psi = 0
    for i in range(len(AOs)):
        psi += AOs[i] * C[i][MO-1]
    # return psi, res['orbe'][MO-1]
    return psi, energies[MO-1]

def switchboard_and_plotter(molecule, MO, source):
    mol_names = {"Hydrogen":"H2","Borane":"BH3","Water":"H2O","Methane":"CH4"}
    molecule.strip()
    if molecule in mol_names:
        molecule = mol_names[molecule]
    key = next(key for key, val in mol_names.items() if val == molecule) #reverse lookup
    if molecule not in mol_names.values():
        print("Molecule name not recognised. This program accepts the following formulae and names (case-sensitive):\n", mol_names)
        return

    match molecule:
        case "H2":
            psi, energy = H2(MO)
        case "BH3":
            psi, energy = BH3(MO)
        case "H2O":
            psi, energy = H2O(MO)
        case "CH4":
            psi, energy = CH4(MO)

    values = np.abs(psi) * np.sign(psi.real)
    values /= np.max(np.abs(values))

    energy = energy.real #for title
    print(energy)
    bond_or_anti = "Bonding" if energy < 0 else "Antibonding"

    grid = pv.StructuredGrid(X, Y, Z)
    grid["values"] = values.ravel(order="F")
    grid_point_data = grid.cell_data_to_point_data()
    #NOTE Been messing around with different isovals
    contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2,-0.1, 0.1, 0.2, 0.4, 0.8], scalars="values")
    node = grid_point_data.contour(isosurfaces=[0], scalars='values')
    pl = pv.Plotter()
    if node.n_cells != 0: #TODO fix this at extreme edge
        node_mesh = pl.add_mesh(node, scalars=node['values'], color='green', opacity=0.2)
        pl.remove_scalar_bar()
        def toggle_node(flag):
            node_mesh.SetVisibility(flag)
        pl.add_checkbox_button_widget(toggle_node, value=True, color_on = "black", color_off = "white")
    pl.add_mesh(contours, scalars=contours["values"], cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
    pl.add_title(f'{molecule} {key} {bond_or_anti}\nEnergy: {energy:.4f}Ht,  {energy*27.211:.4f}eV', font_size=12, shadow=True)
    pl.show()
# for i in range(8):
    # switchboard_and_plotter("CH4",i ,"placeholder")
switchboard_and_plotter("BH3", 2, "placeholder")
