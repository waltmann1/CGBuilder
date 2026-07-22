from __future__ import division
from CGBuilder.CGMolyAbs import CGMolyAbs
import numpy as np
import numpy.linalg as la
import Bio.PDB
import copy as cp
import MDAnalysis as mda
from MDAnalysis.analysis import distances


class INOctamer(CGMolyAbs):

    def __init__(self):
        super(INOctamer, self).__init__()
        mass = self.read_mass(self.abs_path("../../data/INOctamer_mass.txt"))
        self.site_indexes = [[] for _ in range(len(mass))]
        self.f_weights = [[1] for _ in range(len(mass))]
        self.x_weights = [[10] for _ in range(len(mass))]
        self.name = "INOctamer"
        self.positions = self.read_positions(self.abs_path("../../data/INOctamer_pos.txt"))
        self.atom_types = [[i+1, mass[i]] for i in range(348)]
        self.atom_types.extend([[349, mass[349]] for _ in range(8)])
        self.atom_types.extend([[350, mass[350]] for _ in range(8)])
        self.atom_types.extend([[351, mass[351]] for _ in range(8)])
        self.atom_types.extend([[352, mass[352]] for _ in range(8)])
        self.atom_types.extend([[353, mass[353]] for _ in range(8)])

        self.get_bonds(self.abs_path("../../data/INOctamer_henm.txt"))

        ave_pos = np.mean(self.positions, axis=0)
        self.positions = np.subtract(self.positions, ave_pos)


class INOctamerChain(CGMolyAbs):

    def __init__(self, n=5, inter_enm=True, inter_k=None):
        super(INOctamerChain, self).__init__()
        mass = self.read_mass(self.abs_path("../../data/INOctamer_mass.txt"))
        self.n = n
        self.site_indexes = [[] for _ in range(388)]
        self.f_weights = [[1] for _ in range(388)]
        self.x_weights = [[10] for _ in range(388)]
        self.name = "INOctamerChain"
        self.positions = self.read_positions(self.abs_path("../../data/INOctamer_pos.txt"))
        self.atom_types = [[i + 1, mass[i]] for i in range(348)]
        self.atom_types.extend([[349, mass[349]] for _ in range(8)])
        self.atom_types.extend([[350, mass[350]] for _ in range(8)])
        self.atom_types.extend([[351, mass[351]] for _ in range(8)])
        self.atom_types.extend([[352, mass[352]] for _ in range(8)])
        self.atom_types.extend([[353, mass[353]] for _ in range(8)])

        self.get_bonds(self.abs_path("../../data/INOctamer_henm.txt"))
        intra_bonds = cp.deepcopy(self.bonds)
        intra_bond_types = cp.deepcopy(self.bond_types)
        if inter_enm:
            self.get_bonds(self.abs_path("../../data/INOctamer_inter_enm.txt"))
            if inter_k is not None:
                self.bond_types = [ [bond_type[0], inter_k, bond_type[2]] for bond_type in self.bond_types]
        else:
            self.get_bonds(self.abs_path("../../data/INOctamer_inter_henm.txt"))
        # print(temp)
        for t in self.bond_types:
            t[0] += len(np.unique(intra_bond_types, axis=0))
        inter_bond_types = cp.deepcopy(self.bond_types)
        inter_bonds = cp.deepcopy(self.bonds)
        shift = [33,-89,0]
        self.bonds = cp.deepcopy(intra_bonds)
        self.bond_types = cp.deepcopy(intra_bond_types)

        for i in range(1, n):
            self.site_indexes.extend(self.site_indexes[-388:])
            self.f_weights.extend(self.f_weights[-388:])
            self.x_weights.extend(self.x_weights[-388:])
            self.atom_types.extend(self.atom_types[-388:])
            old_pos = self.positions[-388:]
            new_pos = np.add(old_pos, shift)
            self.positions.extend(new_pos)
            more_intra_bonds = np.add(intra_bonds, 388 * i)
            more_inter_bonds = np.add(inter_bonds, 388 * (i-1))

            self.bonds = np.concatenate((self.bonds, more_inter_bonds), axis=0)
            self.bond_types = np.concatenate((self.bond_types, inter_bond_types), axis=0)

            self.bonds = np.concatenate((self.bonds, more_intra_bonds), axis=0)
            self.bond_types = np.concatenate((self.bond_types, intra_bond_types), axis=0)



        ave_pos = np.mean(self.positions, axis=0)
        self.positions = np.subtract(self.positions, ave_pos)

    def get_rna_positions(self):

        size = 388
        positions = []
        old_pos = np.average([self.positions[140], self.positions[295]], axis=0)
        #print("length of self.posiitons")
        #print(len(self.positions))
        i=0
        for i in range(1, self.n):
            sub_pos = []
            #print(i*size)
            #print(np.average([self.positions[59 + i*size], self.positions[213 + i*size]], axis=0))
            new_pos = np.average([self.positions[140 + i*size], self.positions[295 + i*size]], axis=0)
            #print(new_pos, old_pos)
            vector = np.subtract(new_pos, old_pos)
            nm_length = int(np.ceil(np.linalg.norm(vector)/10))
            for j in range(nm_length):
                sub_pos.append(np.add(old_pos, j/nm_length * vector))
            positions.extend(sub_pos)
            old_pos = new_pos
        new_pos = np.average([self.positions[278 + i*size], self.positions[292 + i*size]], axis=0)
        vector = np.subtract(new_pos, old_pos)
        nm_length = int(np.ceil(np.linalg.norm(vector) / 10))
        for j in range(nm_length + 5):
            positions.append(np.add(old_pos, j / nm_length * vector))


        return positions

    
    def get_rna_bonds(self, cut=10):
        
        rna_positions = self.get_rna_positions()

        distance_matrix = distances.distance_array(np.array(self.positions), np.array(rna_positions))
        connected = distance_matrix < cut

        return [[i,j, distance_matrix[i][j]] for j in range(len(rna_positions)) for i in range(len(self.positions)) if connected[i][j]]



class INOctamerChainLow(CGMolyAbs):

    def __init__(self, n=5, inter_k=None):
        super(INOctamerChainLow, self).__init__()
        mass = self.read_mass(self.abs_path("../../data/INOctamerLow_mass.txt"))
        self.n = n
        self.site_indexes = [[] for _ in range(160)]
        self.f_weights = [[1] for _ in range(160)]
        self.x_weights = [[10] for _ in range(160)]
        self.name = "INOctamerChainLow"
        self.positions = self.read_positions(self.abs_path("../../data/INOctamerLow_pos.txt"))
        self.atom_types = [[i + 1, mass[i]] for i in range(120)]
        self.atom_types.extend([[121, mass[121]] for _ in range(8)])
        self.atom_types.extend([[122, mass[122]] for _ in range(8)])
        self.atom_types.extend([[123, mass[123]] for _ in range(8)])
        self.atom_types.extend([[124, mass[124]] for _ in range(8)])
        self.atom_types.extend([[125, mass[125]] for _ in range(8)])

        self.get_bonds(self.abs_path("../../data/INOctamerLow_henm.txt"))
        intra_bonds = cp.deepcopy(self.bonds)
        intra_bond_types = cp.deepcopy(self.bond_types)
        
        self.get_bonds(self.abs_path("../../data/INOctamerLow_inter_enm.txt"))
        if inter_k is not None:
                self.bond_types = [ [bond_type[0], bond_type[1], inter_k] for bond_type in self.bond_types]
        for t in self.bond_types:
            t[0] += len(np.unique(intra_bond_types, axis=0))
        inter_bond_types = cp.deepcopy(self.bond_types)
        inter_bonds = cp.deepcopy(self.bonds)
        shift = [33,-89,0]
        self.bonds = cp.deepcopy(intra_bonds)
        self.bond_types = cp.deepcopy(intra_bond_types)

        for i in range(1, n):
            self.site_indexes.extend(self.site_indexes[-160:])
            self.f_weights.extend(self.f_weights[-160:])
            self.x_weights.extend(self.x_weights[-160:])
            self.atom_types.extend(self.atom_types[-160:])
            old_pos = self.positions[-160:]
            new_pos = np.add(old_pos, shift)
            self.positions.extend(new_pos)
            more_intra_bonds = np.add(intra_bonds, 160 * i)
            more_inter_bonds = np.add(inter_bonds, 160 * (i-1))

            self.bonds = np.concatenate((self.bonds, more_inter_bonds), axis=0)
            self.bond_types = np.concatenate((self.bond_types, inter_bond_types), axis=0)

            self.bonds = np.concatenate((self.bonds, more_intra_bonds), axis=0)
            self.bond_types = np.concatenate((self.bond_types, intra_bond_types), axis=0)



        ave_pos = np.mean(self.positions, axis=0)
        self.positions = np.subtract(self.positions, ave_pos)

    def get_rna_positions(self):

        size = 160
        #118, 66
        #105, 10
        positions = []
        old_pos = np.average([self.positions[10], self.positions[105]], axis=0)
        # print("length of self.posiitons")
        # print(len(self.positions))
        i = 0
        for i in range(1, self.n):
            sub_pos = []
            # print(i*size)
            # print(np.average([self.positions[59 + i*size], self.positions[213 + i*size]], axis=0))
            new_pos = np.average([self.positions[10 + i * size], self.positions[105 + i * size]], axis=0)
            # print(new_pos, old_pos)
            vector = np.subtract(new_pos, old_pos)
            nm_length = int(np.ceil(np.linalg.norm(vector) / 10))
            for j in range(nm_length):
                sub_pos.append(np.add(old_pos, j / nm_length * vector))
            positions.extend(sub_pos)
            old_pos = new_pos
        new_pos = np.average([self.positions[118 + i * size], self.positions[66 + i * size]], axis=0)
        vector = np.subtract(new_pos, old_pos)
        nm_length = int(np.ceil(np.linalg.norm(vector) / 10))
        for j in range(nm_length + 5):
            positions.append(np.add(old_pos, j / nm_length * vector))

        return positions

    def get_rna_bonds(self, cut=10):

        rna_positions = self.get_rna_positions()

        distance_matrix = distances.distance_array(np.array(self.positions), np.array(rna_positions))
        connected = distance_matrix < cut

        return [[i, j, distance_matrix[i][j]] for j in range(len(rna_positions)) for i in range(len(self.positions)) if
                connected[i][j]]

