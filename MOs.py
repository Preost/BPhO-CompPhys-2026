import numpy as np
import pyvista as pv
import math
from math import erf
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
pix = 100 #keep divisible by 4 for tensor calcs?
coords = np.linspace(-size, size, pix)
X, Y, Z = np.meshgrid(coords, coords, coords, indexing='ij')
# grid = np.stack([X, Y, Z], axis=-1).reshape(-1, 3)
# print(grid.shape)
# grid = np.array(np.meshgrid(coords, coords, coords, indexing='ij')).T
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
    #TODO Streamline pos and charges and potentially bring this back into mat_calcs?
    #H2
    # pos = [[0, 0, -0.7], [0, 0, 0.7]]
    # charges = [1, 1]
    #BH3
    # pos = [[0,0,0], [1.19, 0, 0], [-0.595, 1.03057023, 0], [-0.595, -1.03057023, 0]]
    # charges = [5, 1, 1, 1]
    #H2O
    pos = [[0,0,0], [0, 1.42, -1.908], [0, -1.42, -1.908]]
    charges = [8, 1, 1]
    #CH4
    # pos = [[0,0,0], [0.635085296, 0.635085296, 0.635085296], [0.635085296, -0.635085296, -0.635085296], [-0.635085296, 0.635085296, -0.635085296], [-0.635085296, -0.635085296, 0.635085296]]
    # charges = [6, 1, 1, 1, 1]
    
    V_A = np.zeros_like(X)
    for ZA, RA in zip(charges, pos):
        delta_x = X - RA[0]
        delta_y = Y - RA[1]
        delta_z = Z - RA[2]
        r = np.sqrt(delta_x**2 + delta_y**2 + delta_z**2)
        # print(np.min(r))
        # r[r < 1e-12] = 1e-12 #Avoid division by zero errors
        V_A -= ZA / r
    # print(VAB)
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
            potential = np.sum(arrays[i] * V_A * arrays[j])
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
"""
def eri(b_funcs): #Electron Repulsion Integral
    N = len(b_funcs)
    tensor = np.zeros((N, N, N, N))

    for i in range(N):
        for j in range(N):
            rho = b_funcs[i] * b_funcs[j]
            rho_k = np.fft.fftn(rho)
            # k2 = 3*(grid_spacing)**2
            kx = 2*np.pi * np.fft.fftfreq(rho.shape[0], d=grid_spacing)
            KX, KY, KZ = np.meshgrid(kx, kx, kx , indexing='ij')
            k2 = KX**2 + KY**2 + KZ**2
            kernel = 4*np.pi/k2
            kernel[0,0,0]=0
            V = np.fft.ifftn(kernel*rho_k).real
            for k in range(N):
                for l in range( N):
                    val = np.sum(b_funcs[k]*b_funcs[l]*V) * dV * 1e8
                    print(i,j,k,l, val)
                    # tensor[i,j,k,l] = val
                    # tensor[i,k,l,k] = val
    # print(tensor)
"""
def SCF(b_funcs, S, H):
    N = len(b_funcs)
    #Streamline using overlap matrix?
    #Generalized Wolfsberg-Helmholtz Guess Procedure
    K = 1.75 #standard scaling
    H_diag = np.diagonal(H)[:, np.newaxis]
    H_sum = H_diag + H_diag.T
    P = 0.5 * K * H_sum * S
    converged = False
    n_iter = 0
    while converged == False:
        n_iter += 1
        rho = np.zeros_like(b_funcs[0])
        for i in range(N):
            for j in range(N):
                rho += (P[i][j]*b_funcs[i]*b_funcs[j])
        #Pad to prevent wrapping around edges (np assumes periodic)
        rho_pad = np.pad(rho, int(pix/2)) #NOTE pix must be divisible by 2
        kxyz = np.fft.fftfreq(pix*2, d=grid_spacing) * 2 * np.pi
        KX, KY, KZ = np.meshgrid(kxyz, kxyz, kxyz, indexing='ij')
        K2 = KX**2 + KY**2 + KZ**2 
        with np.errstate(divide='ignore', invalid='ignore'):
            kernel = 4 * np.pi / K2
        kernel[0, 0, 0] = 0.0
        H_J_pad = np.fft.ifftn(np.fft.fftn(rho_pad)*kernel).real
        start = pix//2
        end = start+pix
        H_J = H_J_pad[start:end, start:end, start:end]
        J = np.zeros((N,N))
        K = np.zeros((N,N))
        for i in range(N):
            for j in range(N):
                J[i,j] = np.sum(b_funcs[i]*b_funcs[j]*H_J)*dV
                rho_ij_pad = np.pad(S[i,j], int(pix/2))
                V_ij_pad = np.fft.ifftn(np.fft.fftn(rho_ij_pad)*kernel).real
                V_ij = V_ij_pad[start:end, start:end, start:end]
                elem = np.sum(S[i,j]*V_ij)*dV
                elem_sum = 0
                for r in range(N):
                    for s in range(N):
                        elem_sum += P[r][s] * elem
                K[i,j] = elem_sum
        G = J - (0.5*K)
        #Similar to build_C
        F = H+G
        X = sp.linalg.fractional_matrix_power(S, -0.5)
        F_prime = np.matmul(np.transpose(X), np.matmul(F,X))
        energies, C_prime = np.linalg.eigh(F_prime)
        C = np.matmul(X, C_prime)
        n_occ = N//2
        C_occ = C[:, :n_occ]
        P_new = 2*np.matmul(C_occ,C_occ.T)
        delta_P = np.max(np.abs(P_new-P))
        print(n_iter, delta_P)
        if delta_P < 1e-7:
            converged = True
            return C, energies
        elif n_iter > 20:
            converged = True
            return C, energies
        P = P_new
# Coefficient Matrix 
def build_C(b_funcs, b_Zs, b_Rs, density, tensor, res): #Basis Functions, Nuclear Charges, Nuclear Positions, Tetensor (from PyQInt)
    S, T, V = mat_calcs_v2(b_funcs, b_Zs, b_Rs)
    S_eigenvals, S_eigenvecs = np.linalg.eigh(S)
    U = S_eigenvecs
    e_mat = np.diag(S_eigenvals)
    X_mat = np.matmul(U, np.real(sp.linalg.fractional_matrix_power(e_mat, -0.5)))
    H_core = np.add(T, V)
    # M_tensor = eri(b_funcs)
    my_C, my_energies = SCF(b_funcs, S, H_core)
    print(np.round(my_C - res['orbc'], 4))
    return my_C, my_energies
    G = get_G(tensor, density)
    F = np.add(H_core, G)
    F_prime = np.matmul(np.transpose(X_mat), np.matmul(F,X_mat))
    energies, C_prime = np.linalg.eigh(F_prime)
    C = np.matmul(X_mat, C_prime) #* -1 #NOTE for signs- idk why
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
    # print(energy)
    bond_or_anti = "Bonding" if energy < 0 else "Antibonding"

    grid = pv.StructuredGrid(X, Y, Z)
    grid["values"] = values.ravel(order="F")
    grid_point_data = grid.cell_data_to_point_data()
    #NOTE Been messing around with different isovals
    contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2,-0.1, 0.1, 0.2, 0.4, 0.8], scalars="values")
    node = grid_point_data.contour(isosurfaces=[0], scalars='values')
    pl = pv.Plotter()
    if node.n_cells != 0: #TODO fix this at extreme edge
        node_mesh = pl.add_mesh(node, scalars=node['values'], color='green', opacity=0.3)
        pl.remove_scalar_bar()
        def toggle_node(flag):
            node_mesh.SetVisibility(flag)
        pl.add_checkbox_button_widget(toggle_node, value=True, color_on = "black", color_off = "white")
    pl.add_mesh(contours, scalars=contours["values"], cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
    pl.add_title(f'{molecule} {key} {bond_or_anti}\nEnergy: {energy:.4f}Ht,  {energy*27.211:.4f}eV', font_size=12, shadow=True)
    pl.show()
# for i in range(8):
    # switchboard_and_plotter("CH4",i ,"placeholder")
switchboard_and_plotter("H2O",4, "placeholder")
