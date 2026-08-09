
def molecular_orbital(molecule, MO, source):
    mol_names = {"Hydrogen":"H2","Borane":"BH3","Water":"H2O","Methane":"CH4"}
    molecule.strip()
    if molecule in mol_names:
        molecule = mol_names[molecule]
    key = next(key for key, val in mol_names.items() if val == molecule) #reverse lookup

    match molecule:
        case "H2":
            pos = [[0, 0, -0.7], [0, 0, 0.7]]
            charges = [1.0, 1.0]
            coeffs = [H_s_1, H_s_1]
            ints = [[0,0,0],[0,0,0]]
            mol = Molecule('H2')
            mol.add_atom('H', *pos[0])
            mol.add_atom('H', *pos[1])
        case "BH3":
            pos = [[0,0,0], [0,0,0], [0,0,0], [0,0,0], [0,0,0], [1.19, 0, 0], [-0.595, 1.03057023, 0], [-0.595, -1.03057023,  0]]
            charges = [5, 5, 5, 5, 5, 1, 1, 1]
            coeffs = [B_s_1, B_s_2, B_p_2, B_p_2, B_p_2, H_s_1, H_s_1, H_s_1]
            ints = [[0, 0, 0], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0], [0, 0, 0], [0, 0, 0]]
            mol = Molecule('BH3')
            mol.add_atom('B', *pos[0])
            mol.add_atom('H', *pos[5])
            mol.add_atom('H', *pos[6])
            mol.add_atom('H', *pos[7])
        case "H2O":
            pos = [[0,0,0], [0,0,0], [0,0,0], [0,0,0], [0,0,0], [0, 1.42, -1.908], [0, -1.42, -1.908]] 
            charges = [8, 8, 8, 8, 8, 1, 1]
            coeffs = [O_s_1, O_s_2, O_p_2, O_p_2, O_p_2, H_s_1, H_s_1]
            ints = [[0, 0, 0], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0], [0, 0, 0]]
            mol = Molecule('H20')
            mol.add_atom('O', *pos[0])
            mol.add_atom('H', *pos[5])
            mol.add_atom('H', *pos[6])
        case "CH4":
            pos = [[0,0,0], [0,0,0], [0,0,0], [0,0,0], [0, 0, 0], [0.635085296, 0.635085296, 0.635085296], [0.635085296, -0.635085296, -0.635085296], [-0.635085296, 0.635085296, -0.635085296], [-0.635085296, -0.635085296, 0.635085296]]
            charges = [6, 6, 6, 6, 6, 1, 1, 1, 1]
            coeffs = [C_s_1, C_s_2, C_p_2, C_p_2, C_p_2, H_s_1, H_s_1, H_s_1, H_s_1]
            ints = [[0, 0, 0], [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]]
            mol = Molecule('CH4')
            mol.add_atom('C', *pos[0])
            mol.add_atom('H', *pos[5])
            mol.add_atom('H', *pos[6])
            mol.add_atom('H', *pos[7])
            mol.add_atom('H', *pos[8])
        case _:
            print("Molecule name not recognised. This program accepts the following formulae and names (case-sensitive):\n", mol_names)
            return

    AOs = []
    for i in range(len(pos)):
        CGF = calc_coords(X, Y, Z, pos[i], *ints[i], coeffs[i])
        CGF /= np.sqrt(np.sum(np.abs(CGF)**2))
        AOs.append(CGF)
    res = HF(mol, 'sto3g').rhf()
    tetensor = res['tetensor']
    P = res['density']
    C, energies = build_C(AOs, charges, pos, P, tetensor, res)
    # C, energies = res['orbc'], res['orbe']
    psi = 0
    for i in range(len(AOs)):
        psi += AOs[i] * C[i][MO-1]
    energy = energies[MO-1]
    values = np.abs(psi) * np.sign(psi.real)
    values /= np.max(np.abs(values))

    energy = energy.real #for title
    bond_or_anti = "Bonding" if energy < 0 else "Antibonding"

    grid = pv.StructuredGrid(X, Y, Z)
    grid["values"] = values.ravel(order="F")
    grid_point_data = grid.cell_data_to_point_data()
    contours = grid_point_data.contour(isosurfaces=[-0.8, -0.4, -0.2, -0.1, 0.1, 0.2, 0.4, 0.8], scalars="values")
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

molecular_orbital("Borane",1,"placeholder")
