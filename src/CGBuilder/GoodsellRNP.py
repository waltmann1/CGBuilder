from __future__ import division

import os
import shutil

from CGBuilder.CGMolyComplex import CGMolyComplex
from CGBuilder.CGMolyAbs import CGMolyAbs
from CGBuilder.BasicPolymer import BasicPolymer
from MDAnalysis.analysis import distances
from CGBuilder.INOctamer import INOctamerChainLow
from CGBuilder.Quaternion import QuaternionBetween
import numpy as np
import numpy.linalg as la
import Bio.PDB
import copy as cp


class GoodsellRNP(CGMolyComplex):

    def __init__(self, PDBName, model_number=1, mass=None, l_integrase=False, in_rna_bonds=True,
                 top_spacing=70):

        molys = None
        parser = Bio.PDB.PDBParser()
        self.struct = parser.get_structure(PDBName[:-4], PDBName)
        chains = [chain.get_atoms() for chain in self.struct.get_chains()]
        positions = []
        for ind, chain in enumerate(chains[(model_number-1)*5: (model_number) * 5]):
            pos = [np.multiply(atom.get_coord(),10) for atom in chain]
            positions.append(pos)
        dimer_pos = positions[0]
        dimer_pos.extend(positions[1])
        rna = GoodsellRNADimer(dimer_pos)
        grace_pos = self.read_integrase(pdbname=PDBName, modelnumber=model_number)
        #print(grace_pos[:4])
        #quit()
        indiv_pos = []
        in_rna_crosslinks = []
        in_unit_counter = 0
        #bond_types = rna.n_bond_types()
        for i in range(int(len(grace_pos)/4)):
            indiv_pos.append(grace_pos[i*4:(i+1)*4])
            ave_pos = np.average(grace_pos[i*4:(i+1)*4], axis=0)
            in_rna_dist = distances.distance_array(np.array(grace_pos[i*4:(i+1)*4]), np.array(dimer_pos))
            ave_rna_dist = distances.distance_array(np.array(ave_pos), np.array(dimer_pos))
            ave_rna_exclude = 5000 * (ave_rna_dist[0] < 46)

            #in_rna_dist = np.abs(np.subtract(in_rna_dist, 23))
            for k in range(4):
                in_rna_dist[k] = np.add(in_rna_dist[k], ave_rna_exclude)

            rna_indices = [np.argmin(in_rna_dist[i])  for i in range(4)]
            #bond_type = bond_types + 1
            for i in range(0,4):
                #for j in range(i+1,4):
                    #link_dist = 6.5
                 #   if (i == 0 and j == 1) or (i == 2) and (j == 3):
                  #      link_dist = 92
                  #      bond_type = bond_types + 2
                  #  else:
                  #      bond_type = bond_types + 1
                  #      link_dist = 65

                # add bonds from in to rna
                in_rna_crosslinks.append([rna_indices[i], len(dimer_pos) + in_unit_counter +1])
                in_unit_counter += 1
                if l_integrase and in_unit_counter % 7 == 4:
                    in_unit_counter += 3

        integrase = GoodsellINTetramer()
        if l_integrase:
            integrase = LyumkisINTetramer(top_spacing=top_spacing)
        molys = [rna, integrase]
        super(GoodsellRNP, self).__init__(molys, numbers=[1, len(indiv_pos)])
        # set integrase positions
        self.reset_master_positions()
        for i in range(len(indiv_pos)):
            self.set_moly_positions(integrase.get_positions(indiv_pos[i]), 1, i)
        #add RNA-IN crosslinks
        if in_rna_bonds:
            self.intra_bonds = in_rna_crosslinks
            length = 23
            if l_integrase:
                length= 15
            self.intra_bond_types = [[1, length, 1] for _ in range(len(self.intra_bonds))]
        #else:
        #    print("succesfully avoided bonding the IN to the RNA")
        #    quit()

    def read_integrase(self, pdbname, modelnumber):

        f = open(pdbname, "r")
        data = f.readlines()
        positions = []
        on = False
        for ind, line in enumerate(data):
            s = line.split()
            if len(s) > 3:
                if s[3] == "IN" and on:
                    #print(s)
                    pos = [float(s[6]) * 10, float(s[7]) * 10, float(s[8]) * 10]
                    #print(pos)
                    #quit()
                    positions.append(pos)
            if s[0] == "MODEL":
                if s[1] == str(modelnumber):
                    on =True
                else:
                    on = False
        return positions


class GoodsellRNADimer(BasicPolymer):

    def __init__(self, positions, diff_types=True, mass=None):
        #mass includes NC


        if mass is not None:
            mass =10
        else:
            mass = 330 * 3 + 1800

        super(GoodsellRNADimer, self).__init__(len(positions),10.0, k=5, mass=mass)
        self.bonds.remove([3058,3059])
        self.bond_types = self.bond_types[:-1]
        self.positions = positions
        mono_length = int(len(self.positions)/2)

        if diff_types:
            for i in range(112, mono_length):
                self.atom_types[i][0] = 2
                self.atom_types[i+ mono_length][0] = 2

        crosslinks = [[1, 19], [2,18], [3,17], [4,16], [6,15], [7,14], [9, 13], [10,12], [20,35],
                      [21,34], [22,32], [23,31], [24,30], [25,29], [36,112], [37,111], [38, 110],
                      [41,74], [42,73], [43, 72], [44,59], [45,58], [46,57], [48,53], [49, 52],
                      [76,109], [77, 108], [78,93], [80,92], [81,91], [82,89], [83,88]]
        c2 = np.add(crosslinks, 3058)

        crosslinks.extend(c2)
        crosslinks.append([85, 85 + 3058])
        crosslinks.append([86, 86 + 3058])
        crosslinks.append([87, 87 + 3058])

        for crosslink in crosslinks:
            self.bonds.append(crosslink)
            self.bond_types.append([2, self.bond_length, self.k])

        angles_A = [[i, i + 1, i + 2] for i in range(1, mono_length-1)]
        angles_B = np.add(angles_A, mono_length)
        self.angles = angles_A
        self.angles.extend(angles_B)
        theta = 180
        k= 2.5 * .6
        #k=0
        self.angle_types = [[1, theta, k] for _ in range(len(self.angles))]


class GoodsellINOctamerRNP(CGMolyComplex):

    def __init__(self, PDBName, octamer_chain_lengths, model_number=1, oct_inter_k=None, stiffen_integrase=False,
                 locations=None, in_rna_bond_cut=10):

        rna = GoodsellRNADimerRandomWalk(PDBName, model_number=model_number)
        octamers = [INOctamerChainLow(n=l, inter_k=oct_inter_k) for l in octamer_chain_lengths]
        oct_rna = [octamer.get_rna_positions() for octamer in octamers]
        if locations is None:
            locations = rna.get_integrase_locations([len(rna) for rna in oct_rna])
        #print(locations)
        #quit()

        if stiffen_integrase:
            for ind, angle in enumerate(rna.angles):
                angle = list(angle)
                all_locations = []
                for loc in locations:
                    all_locations.extend(loc)
                if np.sum([int(atom in all_locations) for atom in angle]) == len(angle):
                    rna.angle_types[ind] = [2, 180, 10000]

        oct_rna_bonds = []
        oct_rna_bond_types = []
        for ind, location in enumerate(locations):
            shift = - oct_rna[ind][0]
            octamers[ind].shift(shift)
            oct_rna[ind] = np.subtract(oct_rna[ind], oct_rna[ind][0])
            
            start = rna.positions[location[0] - 1]
            end = rna.positions[location[-1] + 1]
            vector = np.subtract(end, start)
            vector_mag = np.linalg.norm(vector)
            oct_rna_vector = np.subtract(oct_rna[ind][-1], oct_rna[ind][0])
            q = QuaternionBetween(oct_rna_vector, vector)
            
            octamers[ind].align_to_q(q)
            oct_rna[ind] = [q.orient(oct_rna[ind][i]) for i in range(len(oct_rna[ind]))]

            start_pos = np.add(start, np.multiply(10, np.divide(vector, vector_mag)))
            oct_rna[ind] = np.add(oct_rna[ind], start_pos)
            octamers[ind].shift(start_pos)

            rna.positions[location[0]:location[-1]+1] = oct_rna[ind]

        toal_rna_pos = cp.deepcopy(rna.positions)
        total_octamer_positions = [cp.deepcopy(octa.positions) for octa in octamers]
        total_octamer_length = np.sum([len(pos) for pos in total_octamer_positions])
        oct_count = 0

        for ind, octamer in enumerate(octamers):
            new_bonds = octamer.get_rna_bonds(cut=in_rna_bond_cut)
            print("new bonds", len(new_bonds))

            oct_rna_bonds.extend([[oct_count + new_bond[0], total_octamer_length + locations[ind][new_bond[1]]]
                                  for new_bond in new_bonds])
            oct_rna_bond_types.extend([[j+1, round(new_bond[2],2), .01]  for j, new_bond in enumerate(new_bonds)])

            oct_count += len(octamer.positions)


        super(GoodsellINOctamerRNP, self).__init__([cp.deepcopy(octamers[0]), rna], numbers=[len(octamers), 1])
        self.reset_master_positions()
        self.set_moly_positions(toal_rna_pos, 1, 0)
        for i in range(len(octamers)):
            self.set_moly_positions(total_octamer_positions[i], 0, i)
        self.intra_bonds = oct_rna_bonds
        self.intra_bond_types = oct_rna_bond_types

    def recalc_intra_bonds_from_positions(self, all_positions, bond_k=.0001, cut=10):

        n_oct_pos= self.numbers[0]* len(self.molys[0].positions)
        octamer_positions = all_positions[:n_oct_pos]
        rna_positions = all_positions[n_oct_pos:]
        distance_matrix = distances.distance_array(np.array(octamer_positions), np.array(rna_positions))
        connected = distance_matrix < cut
        bonds = [[i+1,j + len(octamer_positions) + 1, distance_matrix[i][j]] for j in range(len(rna_positions)) for i in range(len(octamer_positions)) if connected[i][j]]
        self.intra_bonds = [ bond[:2] for bond in bonds ]
        self.intra_bond_types = [ [ind+1, bond[2], bond_k] for ind, bond in enumerate(bonds)]

    def get_intra_bonds_from_file(self, file_bonds="bonds.ff", file_coeff="bonds_coeff.ff", bond_k=.01):

        intra_bond_types = {}
        with open(file_coeff) as f:
            data = f.readlines()
            for line in data:
                line = line.split()
                type =int(line[0])
                if type not in intra_bond_types.keys():
                    intra_bond_types[type] = [float(line[1]), float(line[2])]

        with open(file_bonds) as f:
            data = f.readlines()
            ind = 1
            #print(self.intra_bonds)
            self.intra_bond_types = []
            self.intra_bonds = []
            #print(self.intra_bonds)
            for line in data:
                line = line.split()
                new_bond = [int(line[2]), int(line[3])]
                coeffs = intra_bond_types[int(line[1])]
                first_coeff = bond_k
                new_bond_type = [ind, coeffs[1], first_coeff]
                self.intra_bonds.append(new_bond)
                self.intra_bond_types.append(new_bond_type)
                ind += 1


    def get_intra_bonds_from_datafile(self, datafile, loc="temp/", bond_k=.01, angle_k=0):

        b = self.get_intra_bonds(datafile, 2400)
        os.mkdir(loc)
        with open(loc + "bonds.ff", "w") as f_write:
            for bond in b:
                f_write.write(bond)
        bonds = []
        for thing in b:
            s = thing.split()
            bonds.append([int(s[0]), int(s[1]), int(s[2]), int(s[3])])

        bc = self.get_bond_coeffs(datafile, bonds)
        with open(loc + "bonds_coeffs.ff", "w") as f_write:
            for bond in bc:
                f_write.write(bond)
        self.get_intra_bonds_from_file(file_bonds=loc+"bonds.ff", file_coeff=loc+"bonds_coeffs.ff", bond_k=bond_k)
        shutil.rmtree(loc)

        n_oct_pos = len(self.molys[0].positions) * self.numbers[0]

        if angle_k:
            keep_angles = self.get_angles(datafile)
            keep_angles = np.subtract(keep_angles, n_oct_pos)
            for ind, angle in enumerate(self.molys[1].angles):
                if angle in keep_angles:
                    #print(angle, np.add(angle, n_oct_pos))
                    self.molys[1].angle_types[ind] = [2, 180, angle_k]
        #quit()

    def get_bond_coeffs(self, datafile, bonds):

        coeffs = [bond[1] for bond in bonds]

        #print(coeffs)
        bonds_coeffs = []
        bonds_on = False
        with open(datafile) as f:
            data = f.readlines()
            for line in data:
                s = line.split()
                if len(s) > 2:
                    if s[0] == "Bond" and s[1] == "Coeffs":
                        #print("bonds tunred on")
                        bonds_on = True
                    if s[0] == "Angle" and s[1] == "Coeffs":
                        #print("bonds turned off")
                        bonds_on = False
                if len(s) == 3 and bonds_on:
                    tipe = int(s[0])
                    if tipe in coeffs:
                        #print(line)
                        bonds_coeffs.append(line)
        return bonds_coeffs

    def get_angles(self, datafile, keep=2):

        angles = []
        bonds_on = False
        with open(datafile) as f:
            data = f.readlines()
            for line in data:
                s = line.split()
                if len(s) > 0:
                    if s[0] == "Angles":
                        # print("bonds tunred on")
                        bonds_on = True
                if len(s) == 5 and bonds_on:
                    tipe = int(s[1])
                    if tipe == keep:
                        # print(line)
                        angles.append([int(s[2]), int(s[3]), int(s[4])])
        return angles
    def get_intra_bonds(self, datafile, oct_len):

        bonds = []
        bonds_on = False
        with open(datafile) as f:
            data = f.readlines()
            for line in data:
                s = line.split()
                if len(s) == 1:
                    if s[0] == "Bonds":
                        #print("bonds turned on")
                        bonds_on = True
                    if s[0] == "Angles":
                        #print("bonds turned off")
                        #quit()
                        return bonds
                if len(s) == 4 and bonds_on:
                    bead1 = float(s[2])
                    bead2 = float(s[3])
                    if bead1 <= oct_len and bead2 > oct_len:
                        bonds.append(line)
                        #print(line)
        return bonds




class GoodsellRNADimerRandomWalk(GoodsellRNADimer):

    def __init__(self, PDBName, model_number=1):
        #get the chains from Goodsell
        parser = Bio.PDB.PDBParser()
        self.struct = parser.get_structure(PDBName[:-4], PDBName)
        chains = [chain.get_atoms() for chain in self.struct.get_chains()]
        positions = []
        for ind, chain in enumerate(chains[(model_number - 1) * 5: (model_number) * 5]):
            pos = [np.multiply(atom.get_coord(), 10) for atom in chain]
            positions.append(pos)
        rna_pos1 = positions[0]
        utr1 = rna_pos1[:112]
        rna_pos2 = positions[1]
        utr2 = rna_pos2[:112]

        #define the orthonormal basis for the random walk
        new1 = cp.deepcopy(utr1)
        new2 = cp.deepcopy(utr2)
        seg_length = 100
        old_pos1 = utr1[-1]
        old_pos2 = utr2[-1]
        old_vec = np.subtract(utr2[-1], old_pos1)
        vec_1 = np.divide(old_vec, np.linalg.norm(old_vec))

        vec_1 = np.array([1,0,0])

        last_pos = np.add(old_pos1, np.multiply(vec_1, seg_length))
        vec_start = np.subtract(utr1[0],last_pos)
        vec_start = np.divide(vec_start, np.linalg.norm(vec_start))
        vec_start = np.subtract(vec_start, np.multiply(vec_1, np.dot(vec_start, vec_1)))
        vec_2 = np.divide(vec_start, np.linalg.norm(vec_start))

        vec_3 = np.cross(vec_2, vec_1)
        basis1 = [vec_1, vec_2, vec_3]
        basis2 = [-vec_1, -vec_2, vec_3]

        #do the random walk
        n = int(np.ceil((len(rna_pos1) - 112) / seg_length))
        moves = spacefillling_walk(n)


        for move in moves:
            move = np.multiply(move, seg_length* 10)
            move1 = np.dot(basis1, move)
            move2 = np.dot(basis2, move)


            new_positions1 = [np.add(old_pos1, np.multiply(move1, i / seg_length)) for i in range(1, seg_length + 1)]
            new1.extend(new_positions1)
            old_pos1 = new1[-1]

            new_positions2 = [np.add(old_pos2, np.multiply(move2, i / seg_length)) for i in range(1, seg_length + 1)]
            new2.extend(new_positions2)
            old_pos2 = new2[-1]

        new1 = new1[:3058]
        new2 = new2[:3058]
        dimer_pos = new1
        dimer_pos.extend(new2)

        super(GoodsellRNADimerRandomWalk, self).__init__(dimer_pos)

    def get_integrase_locations(self, in_chain_lengths, seg_length=100):

        possible =list(range(58))
        taken = []
        rna_indexes = []
        for l in in_chain_lengths:
            x = np.random.randint(len(possible))
            value = possible[x]
            taken.append(value)
            possible.remove(value)
            start = 3059 * int(value > 28)
            start += 112
            value = value - 29* int(value > 28)
            start += seg_length * value
            start += int((seg_length- l) /2)
            rna_indexes.append([start + i for i in range(l)])
        return rna_indexes



def spacefillling_walk(n):


    moves = []

    l = int(np.ceil(np.power((n), 1/3)))

    l=3
    print(n,l)


    for z in range(l):
        for y in range(l):
            moves.extend([[1-2*int((y+z)%2==1),0,0] for _ in range(l)])
            moves.append([0,1-2*int(z%2==1),0])
            #print(moves)
        moves.append([0,0,1])
    #print(moves)

    #print(len(moves), n)
    #quit()
    return moves[:n]
    


def random_walk(n):

    path = [[1,0,0], [2,0,0],[2,1,0], [2,2,0]]
    moves = [[1,0,0], [1,0,0],[0,1,0], [0,1,0]]
    for i in range(4,n):
        allowed = False
        while not allowed:
            d = np.random.randint(3)
            dir = np.random.randint(2)
            if dir == 0:
                dir = -1
            trial = cp.deepcopy(path[-1])
            trial[d] += dir
            if trial not in path and trial[0] > 0 and trial[1] > 0:
                allowed =True
        moves.append(list(np.subtract(trial, path[-1])))
        path.append(trial)
    return moves

class GoodsellINTetramer(CGMolyAbs):

    def __init__(self, mass=None):

        super(GoodsellINTetramer, self).__init__()
        #print("hi")
        positions = [[0,0,0] for i in range(4)]
        print(positions)
        #print(distances.distance_array(positions, positions))
        nbeads = len(positions)

        if mass is not None:
            mass=10
        else:
            mass = 30000

        #mass = 10
        self.name = "IN" + str(nbeads)
        self.site_indexes = [[] for _ in range(nbeads)]
        self.f_weights = [[1] for _ in range(nbeads)]
        self.x_weights = [[mass] for _ in range(nbeads)]
        self.atom_types = [[1, mass] for _ in range(nbeads)]
        self.bonds = [[1, 2], [3,4], [1,3], [1,4], [2,3], [2,4]]
        k=5
        self.bond_types = [[1, 46, k], [1, 46, k],[2, 32.5, k], [2,32.5,k], [2, 32.5, k], [2,32.5,k]]

    def get_positions(self, g_int_pos):

        return g_int_pos


class LyumkisINTetramer(CGMolyAbs):

    def __init__(self, mass=None, top_spacing=70):

        super(LyumkisINTetramer, self).__init__()

        positions = [[0, 0, 0] for i in range(7)]
        print(positions)
        # print(distances.distance_array(positions, positions))
        nbeads = len(positions)

        if mass is not None:
            mass = 10
        else:
            mass = 30000

        # mass = 10
        self.name = "IN" + str(nbeads)
        self.site_indexes = [[] for _ in range(nbeads)]
        self.f_weights = [[1] for _ in range(nbeads)]
        self.x_weights = [[mass] for _ in range(nbeads)]
        self.atom_types = [[1, mass] for _ in range(4)] + [[2, mass]] + [[3,mass], [3, mass]]
        self.bonds = [[1, 2], [3, 4],
                      [1, 3], [1, 4], [2, 3], [2, 4],
                      [1, 5], [2, 5], [3, 5], [4, 5],
                      [1, 6], [3, 6], [4, 6],
                      [2, 7], [3, 7], [4, 7],
                      [5, 6], [5, 7],
                      [6,7]]

        k = 500
        long = top_spacing
        short = 70 / np.sqrt(2)
        bottom = 46.1
        top = 20
        top_far = np.sqrt(53) * 10
        last = np.sqrt(37.25) * 10
        self.bond_types = [[1, long, k], [1, long, k],
                           [2, short, k], [2, short, k], [2, short, k], [2, short, k],
                           [3, bottom, k], [3, bottom, k], [3, bottom, k], [3, bottom, k],
                           [4, top, k], [5, top_far, k], [5, top_far, k],
                           [4, top, k], [5, top_far, k], [5, top_far, k],
                           [6, last, k], [6, last, k],
                           [7, long, k]]


    def get_positions(self, g_int_pos):

        new_int_pos = []
        one_two_vector = np.subtract(g_int_pos[1], g_int_pos[0])
        three_four_vector= np.subtract(g_int_pos[3], g_int_pos[2])

        one_two_vector = np.divide(one_two_vector, np.linalg.norm(one_two_vector))
        three_four_vector = np.divide(three_four_vector, np.linalg.norm(three_four_vector))
        new_1 = np.add(g_int_pos[0], np.multiply(one_two_vector, -12))
        #new_1 = g_int_pos[0]
        new_2 = np.add(g_int_pos[1], np.multiply(one_two_vector, 12))
        #new_2 = g_int_pos[1]
        new_3 = np.add(g_int_pos[2], np.multiply(three_four_vector, -12))
        #new_3 = g_int_pos[2]
        new_4 = np.add(g_int_pos[3], np.multiply(three_four_vector, 12))
        #new_4 = g_int_pos[3]

        triangle = [new_1, new_2, new_3]
        v1 = np.subtract(triangle[0], triangle[1])
        v2 = np.subtract(triangle[2], triangle[1])
        n_long = np.cross(v1, v2)
        n_unit = np.divide(n_long, np.linalg.norm(n_long))
        center = np.average(g_int_pos, axis=0)

        new_5 = np.add(center, np.multiply(-30, n_unit))
        #new_5 = center
        new_6 = np.add(new_1, np.multiply(20, n_unit))
        #new_6 = new_1
        new_7 = np.add(new_2, np.multiply(20, n_unit))
        #new_7 = new_2
        return [new_1, new_2, new_3, new_4, new_5, new_6, new_7]




