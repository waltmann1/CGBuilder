from __future__ import division
from CGBuilder.CGMolyAbs import CGMolyAbs
import numpy as np
import numpy.linalg as la
import Bio.PDB
import copy as cp


class CADimer(CGMolyAbs):

    def __init__(self, ucg=False, henm=None, inter_henm=None, ucg_file=None, exclusion_file=None):
        super(CADimer, self).__init__()
        mass = self.read_mass(self.abs_path("../../data/BottomUpCA_mass.txt"))
        self.site_indexes = [[] for _ in range(462)]
        self.f_weights = [[1] for _ in range(462)]
        self.x_weights = [[10] for _ in range(462)]
        self.name = "CADimer"
        self.positions = self.read_positions(self.abs_path("../../data/BottomUpCA_pos.txt"))
        self.atom_types = [[i+1, mass[i]] for i in range(231)]
        self.atom_types.extend(self.atom_types)
        ave_pos = np.mean(self.positions, axis=0)
        self.positions = np.subtract(self.positions, ave_pos)
        #self.positions = np.add(self.positions, [50, 50, 50])
        self.get_bonds(self.abs_path("../../data/single_cghenm.txt"))
        if henm is not None:
            self.get_bonds(henm)
        more_bonds = []
        for bond in self.bonds:
            new = cp.deepcopy(bond)
            new[0] += 231
            new[1] += 231
            more_bonds.append(new)
        np.array(list(self.bonds).extend(more_bonds))
        self.bonds = np.concatenate((self.bonds, more_bonds), axis=0)
        self.bond_types = np.concatenate((self.bond_types, self.bond_types), axis=0)
        temp = cp.deepcopy(self.bonds)
        temp_types = cp.deepcopy(self.bond_types)

        self.get_bonds(self.abs_path("../../data/single_inter_cghenm.txt"))
        if inter_henm is not None:
            self.get_bonds(inter_henm)
        #print(temp)
        for t in self.bond_types:
            t[0] += len(np.unique(temp_types, axis=0))
        self.bonds = np.concatenate((temp, self.bonds), axis=0)
        self.bond_types = np.concatenate((temp_types, self.bond_types), axis=0)

        switch = [24,  59,  35,  39,  68,  63,  140]
        self.ucg_atom_types = []
        if ucg:
            self.ucg_atom_types = [[i, self.atom_types[switch[i - 232] - 1][1]] for i in range(232, 239)]
        elif ucg_file is not None:
            print("reading the file")
            involved, pairs = self.get_ucg_atoms_from_file(ucg_file)
            print(len(involved))
            num_atoms = max([sa[0] for sa in self.atom_types])
            self.ucg_atom_types = [[num_atoms+i, self.atom_types[involved[i]-1][1]] for i in range(len(involved))]
            self.write_ucg_contacts_file(pairs, involved)
            self.write_ucg_rates_file(involved)
            self.write_ucg_off_file(ucg_file, involved)
            self.write_exclusion_file(exclusion_file, involved)



    def n_atom_types(self):

        return len(np.unique(self.atom_types, axis=0)) + len(np.unique(self.ucg_atom_types, axis=0))

    def get_unique_atoms(self):

        a = np.unique(self.atom_types, axis=0)
        b = np.unique(self.ucg_atom_types, axis=0)

        if len(b) > 0:
            return np.concatenate((a, b), axis=0)
        else:
            return a