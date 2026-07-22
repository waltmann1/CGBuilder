from __future__ import division
from CGBuilder.CGMolyAbs import CGMolyAbs
import numpy as np
import numpy.linalg as la
import Bio.PDB
import copy as cp
import MDAnalysis as mda
from MDAnalysis.analysis import distances


class CINTetramer(CGMolyAbs):

    def __init__(self):
        super(CINTetramer, self).__init__()
        mass = self.read_mass(self.abs_path("../../data/INTetramer_mass.txt"))
        self.site_indexes = [[] for _ in range(len(mass))]
        self.f_weights = [[1] for _ in range(len(mass))]
        self.x_weights = [[10] for _ in range(len(mass))]
        self.name = "CINTetramer"
        self.positions = self.read_positions(self.abs_path("../../data/INTetramer_pos.txt"))
        self.atom_types = [[i+1, mass[i]] for i in range(70)]
        self.atom_types.extend([[71, mass[70]] for _ in range(4)])
        self.atom_types.extend([[72, mass[71]] for _ in range(4)])
        self.atom_types.extend([[73, mass[72]] for _ in range(4)])
        self.atom_types.extend([[74, mass[73]] for _ in range(4)])
        self.atom_types.extend([[75, mass[74]] for _ in range(4)])

        self.get_bonds(self.abs_path("../../data/INTetramer_henm.txt"))

        ave_pos = np.mean(self.positions, axis=0)
        self.positions = np.subtract(self.positions, ave_pos)
