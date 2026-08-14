import numpy as np
import pyvista as pv
import scipy as sp
import math
from pyqint import HF, Molecule
import sys
import time
starttime = time.perf_counter()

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

N_s_1 = [[99.106169, 0.154329],
         [18.052312, 0.535328],
         [4.885660, 0.444635]]
N_s_2 = [[3.780456, -0.099967],
         [0.878497, 0.399513],
         [0.285714, 0.700115]]
N_p_2 = [[3.780456, 0.155916],
         [0.878497, 0.607684],
         [0.285714, 0.391957]]

if len(sys.argv) < 3:
    mol, MO = "H2", 1
    print(f"Molecule and molecular orbital missing in system arguments - running instead with script values {mol}, {MO}. Try calling as 'py MOsRefactored.py H2 1'.")
else:
    mol = sys.argv[1]
    MO = int(sys.argv[2])

size = 5
pix = 100 #keep divisible by 4 for tensor calcs?
coords = np.linspace(-size, size, pix)
X, Y, Z = np.meshgrid(coords, coords, coords, indexing='ij')
grid_spacing = 2*size/pix
dA = grid_spacing**2
dV = grid_spacing**3

def calc_coords(x, y, z, r, l, m, n, coeff_set):
    print(f"T {time.perf_counter()-starttime:.4}s\t calc_coords")
    xx = x-r[0]
    yy = y-r[1]
    zz = z-r[2]
    no_v = (xx**l)*(yy**m)*(zz**n)
    r_squared = xx**2 + yy**2 + zz**2
    fact_lmn = math.factorial(l)*math.factorial(m)*math.factorial(n)
    fact_double_lmn = math.factorial(2*l)*math.factorial(2*m)*math.factorial(2*n)
    G_sum = 0
    for v in coeff_set:
        N = (2*v[0]/np.pi)**0.75 * ((8*v[0])**(l + m + n)*fact_lmn/fact_double_lmn)**0.5
        g_v_r = N * no_v*np.exp(-1* v[0] * r_squared)
        G_sum += (v[1]*g_v_r)
    return G_sum

def mat_calcs_v2(arrays, bcharges, bpos):
    print(f"T {time.perf_counter()-starttime:.4}s\t mat_calcs_v2")
    N = len(arrays)
    S = np.empty((N, N))
    T = np.empty((N, N))

    V_A = np.zeros((pix,pix,pix))
    n_electrons = 0
    seen = set()
    for ZA, RA in zip(bcharges, bpos):
        if (ZA, RA) not in seen:
            seen.add((ZA, RA))
            n_electrons += ZA
            delta_x = X - RA[0]
            delta_y = Y - RA[1]
            delta_z = Z - RA[2]
            r = np.sqrt(delta_x**2 + delta_y**2 + delta_z**2)
            V_A -= ZA / r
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
    return S, T, V, n_electrons

def two_electron_matrix(tensor, P):
    print(f"T {time.perf_counter()-starttime:.4}s\t two electron matrix")
    G = np.zeros_like(P)
    N = len(G)
    for i in range(N):
        for j in range(N):
            kl_sum = 0
            for k in range(N):
                for l in range(N):
                    kl_sum += P[k][l] * (tensor[i][j][l][k] - 0.5*tensor[i][k][l][j])
            G[i, j] = kl_sum
    return G

def build_coulomb_integrals(b_funcs, kernel):
    print(f"T {time.perf_counter()-starttime:.4}s\t coulomb")
    N = len(b_funcs)
    V = np.zeros((N,N,pix,pix,pix))
    for i in range(N):
        for j in range(i,N):
            rho = b_funcs[i]*b_funcs[j]
            rho_pad.fill(0)
            rho_pad[start:end,start:end,start:end] = rho
            V_pad = sp.fft.ifftn(sp.fft.fftn(rho_pad)*kernel).real
            V[i,j] = V_pad[start:end,start:end,start:end]
            V[j,i] = V[i,j]
    return V

def poisson_solve(rho, kernel, rho_pad, start, end):
    rho_pad[start:end,start:end,start:end] = rho.real
    V_pad = sp.fft.ifftn(sp.fft.fftn(rho_pad, workers = -1)*kernel, workers = -1).real
    return V_pad[start:end,start:end,start:end]

def SCF(b_funcs, S, H, n_electrons): #Self-Consistent Field Procedure
    print(f"T {time.perf_counter()-starttime:.4}s\t SCF")
    N = len(b_funcs)
    WH_K = 1.75 #standard scaling
    H_diag = np.diagonal(H)[:, np.newaxis]
    H_sum = H_diag + H_diag.T
    P = 0.5 * WH_K * H_sum * S
    kxyz = sp.fft.fftfreq(pix*2, d=grid_spacing) * 2*np.pi
    KX, KY, KZ = np.meshgrid(kxyz, kxyz, kxyz, indexing='ij',sparse='true')
    K2 = KX**2 + KY**2 + KZ**2
    kernel = np.zeros_like(K2,dtype=np.complex64)
    kernel[K2 != 0] = 4*np.pi/K2[K2 != 0]
    start = pix//2
    end = start+pix
    rho_pad = np.zeros((2*pix,2*pix,2*pix),dtype = np.float32)

    print(f"T {time.perf_counter()-starttime:.4}s\t V_pair (poisson)")
    Vptime = time.perf_counter()
    V_pair = np.zeros((N,N,pix,pix,pix),dtype=np.float32)
    for i in range(N):
        for j in range(i,N):
            rho = b_funcs[i] * b_funcs[j]
            poisson = poisson_solve(rho, kernel, rho_pad, start, end)
            V_pair[i,j] = poisson
            V_pair[j,i] = poisson
    print(f"\t\tV_pair took {time.perf_counter()-Vptime:.4}s")

    X = sp.linalg.fractional_matrix_power(S, -0.5)
    A = np.einsum("ixyz,jxyz,klxyz->ijkl", b_funcs, b_funcs, V_pair, optimize=True) * dV
    n_occ = int(n_electrons//2)

    for n_iter in range(1,20):
        rho = np.einsum('ij,ixyz,jxyz->xyz', P, b_funcs, b_funcs, optimize=True)
        H_J = poisson_solve(rho, kernel, rho_pad, start, end)
        J = np.einsum('ixyz,jxyz,xyz->ij', b_funcs, b_funcs, H_J, optimize=True) * dV
        K = np.einsum("kl,ijkl->ij",P,A)
        G = J - (0.5*K)
        F = H + G
        F_prime = X.T @ F @ X
        energies, C_prime = np.linalg.eigh(F_prime)
        C = np.real_if_close(X @ C_prime)
        C_occ = C[:, :n_occ]
        P_new = 2 * C_occ @ C_occ.T
        delta_P = np.abs(P_new-P).max()
        P = P_new
        # print(f"T {time.perf_counter()-starttime:.4}s\t", n_iter, delta_P,"\t", energies)
        print(f"T {time.perf_counter()-starttime:.4}s\t", f"Iter {n_iter}", f"delta P {delta_P}")
        if delta_P < 1e-9:
            break
    return C, energies

# Coefficient Matrix
def build_C(b_funcs, b_Zs, b_Rs): #Basis Functions, Nuclear Charges, Nuclear Positions, Tetensor (from PyQInt)
    print(f"T {time.perf_counter()-starttime:.4}s\t build_C")
    S, T, V, n_electrons = mat_calcs_v2(b_funcs, b_Zs, b_Rs)
    S_eigenvals, S_eigenvecs = np.linalg.eigh(S)
    U = S_eigenvecs
    e_mat = np.diag(S_eigenvals)
    X_mat = np.matmul(U, np.real(sp.linalg.fractional_matrix_power(e_mat, -0.5)))
    H_core = np.add(T, V)
    # M_tensor = eri(b_funcs)
    my_C, my_energies = SCF(b_funcs, S, H_core, n_electrons)
    return my_C, my_energies
    # G = two_electron_matrix(tensor, density)
    # F = np.add(H_core, G)
    # F_prime = np.matmul(np.transpose(X_mat), np.matmul(F,X_mat))
    # energies, C_prime = np.linalg.eigh(F_prime)
    # C = np.matmul(X_mat, C_prime) #* -1 #NOTE for signs- idk why
    # return C, energies

# Switching Function & Plotter
def molecular_orbital(molecule, MO, source):
    print(f"T {time.perf_counter()-starttime:.4}s\t switcher")
    mol_names = {"Hydrogen":"H2","Borane":"BH3","Water":"H2O","Methane":"CH4","Ammonia":"NH3"}
    molecule.strip()
    if molecule in mol_names:
        molecule = mol_names[molecule]
    key = next(key for key, val in mol_names.items() if val == molecule) #reverse lookup

    match molecule:
        case "H2":
            pos = ((0, 0, -0.7), (0, 0, 0.7))
            charges = (1.0, 1.0)
            coeffs = (H_s_1, H_s_1)
            ints = ((0,0,0),(0,0,0))
            mol = Molecule('H2')
            mol.add_atom('H', *pos[0])
            mol.add_atom('H', *pos[1])
        case "BH3":
            pos = ((0,0,0), (0,0,0), (0,0,0), (0,0,0), (0,0,0), (1.19, 0, 0), (-0.595, 1.03057023, 0), (-0.595, -1.03057023,  0))
            charges = (5, 5, 5, 5, 5, 1, 1, 1)
            coeffs = (B_s_1, B_s_2, B_p_2, B_p_2, B_p_2, H_s_1, H_s_1, H_s_1)
            ints = ((0, 0, 0), (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0), (0, 0, 0), (0, 0, 0))
            mol = Molecule('BH3')
            mol.add_atom('B', *pos[0])
            mol.add_atom('H', *pos[5])
            mol.add_atom('H', *pos[6])
            mol.add_atom('H', *pos[7])
        case "H2O":
            pos = ((0,0,0), (0,0,0), (0,0,0), (0,0,0), (0,0,0), (0, 1.42, -1.908), (0, -1.42, -1.908))
            charges = (8, 8, 8, 8, 8, 1, 1)
            coeffs = (O_s_1, O_s_2, O_p_2, O_p_2, O_p_2, H_s_1, H_s_1)
            ints = ((0, 0, 0), (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0), (0, 0, 0))
            mol = Molecule('H20')
            mol.add_atom('O', *pos[0])
            mol.add_atom('H', *pos[5])
            mol.add_atom('H', *pos[6])
        case "CH4":
            pos = ((0,0,0), (0,0,0), (0,0,0), (0,0,0), (0, 0, 0), (0.635085296, 0.635085296, 0.635085296), (0.635085296, -0.635085296, -0.635085296), (-0.635085296, 0.635085296, -0.635085296), (-0.635085296, -0.635085296, 0.635085296))
            charges = (6, 6, 6, 6, 6, 1, 1, 1, 1)
            coeffs = (C_s_1, C_s_2, C_p_2, C_p_2, C_p_2, H_s_1, H_s_1, H_s_1, H_s_1)
            ints = ((0, 0, 0), (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0), (0, 0, 0), (0, 0, 0), (0, 0, 0))
            mol = Molecule('CH4')
            mol.add_atom('C', *pos[0])
            mol.add_atom('H', *pos[5])
            mol.add_atom('H', *pos[6])
            mol.add_atom('H', *pos[7])
            mol.add_atom('H', *pos[8])
        case "NH3":
            pos = ((0,0,0), (0,0,0), (0,0,0), (0,0,0), (0,0,0), (1.785, 0, 0.682), (-0.893, 1.546, 0.682), (-0.893, -1.546, 0.682))
            charges = (7, 7, 7, 7, 7, 1, 1, 1)
            coeffs = (N_s_1, N_s_2, N_p_2, N_p_2, N_p_2, H_s_1, H_s_1, H_s_1)
            ints = ((0, 0, 0), (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0), (0, 0, 0), (0, 0, 0))
            mol = Molecule('NH3')
            mol.add_atom('N', *pos[0])
            mol.add_atom('H', *pos[5])
            mol.add_atom('H', *pos[6])
            mol.add_atom('H', *pos[7])
        case _:
            print("Molecule name not recognised. This program accepts the following formulae and names (case-sensitive):\n", mol_names)
            return
    if MO > len(pos) or MO ==0:
        print(f"Invalid molecular orbital, maximum MOs are: \nH2: 2\nBH3: 8\nH2O: 7\nCH4: 9\nNH3: 8")
        return
    AOs = []
    for i in range(len(pos)):
        CGF = calc_coords(X, Y, Z, pos[i], *ints[i], coeffs[i])
        CGF /= np.sqrt(np.sum(np.abs(CGF)**2))
        AOs.append(CGF)
    res = HF(mol, 'sto3g').rhf()
    C, energies = build_C(AOs, charges, pos)
    energies = res['orbe']
    # C, energies = res['orbc'], res['orbe']
    # print(np.round(C - res['orbc'], 4))
    # for MO in range(MO_max):
    psi = 0
    for i in range(len(AOs)):
        psi += AOs[i] * C[i][MO-1]
    energy = energies[MO-1]
    values = np.abs(psi) * np.sign(psi.real)
    values /= np.abs(values).max()

    energy = energy.real #for title
    bond_or_anti = "Bonding" if energy < 0 else "Antibonding"

    grid = pv.StructuredGrid(X, Y, Z)
    grid["values"] = values.ravel(order="F")
    grid_point_data = grid.cell_data_to_point_data()
    contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.1, 0.1, 0.2, 0.4, 0.8], scalars="values")
    node = grid_point_data.contour(isosurfaces=[0], scalars='values')
    pl = pv.Plotter()
    if node.n_cells != 0:
        node_mesh = pl.add_mesh(node, scalars=node['values'], color='green', opacity=0.2)
        pl.remove_scalar_bar()
        def toggle_node(flag):
            node_mesh.SetVisibility(flag)
        pl.add_checkbox_button_widget(toggle_node, value=True, color_on = "black", color_off = "white")
    pl.add_mesh(contours, scalars=contours["values"], cmap="seismic", clim=(-0.5, 0.5), opacity=0.5)
    pl.add_title(f'{molecule} {key} {bond_or_anti}\nEnergy: {energy:.4f}Ht,  {energy*27.211:.4f}eV MO{MO}', font_size=12, shadow=True)
    print(f"T {time.perf_counter()-starttime:.4}s\t Rendered!")
    pl.show(title = "Extension Task — Molecular Orbitals")

molecular_orbital(mol, MO,"placeholder")
