from __future__ import division
from CGBuilder.CGMolyAbs import CGMolyAbs
import numpy as np
import numpy.linalg as la
import Bio.PDB
import copy as cp


class CAMonomer(CGMolyAbs):

    def __init__(self, henm=None):
        super(CAMonomer, self).__init__()
        mass = self.read_mass(self.abs_path("../../data/BottomUpCA_mass.txt"))
        self.site_indexes = [[] for _ in range(231)]
        self.f_weights = [[1] for _ in range(231)]
        self.x_weights = [[10] for _ in range(231)]
        self.name = "CAMonomer"
        self.positions = self.read_positions(self.abs_path("../../data/BottomUpCA_pos.txt"))[:231]
        self.atom_types = [[i+1, mass[i]] for i in range(231)]

        ave_pos = np.mean(self.positions, axis=0)
        self.positions = np.subtract(self.positions, ave_pos)
        #self.positions = np.add(self.positions, [50, 50, 50])
        self.get_bonds(self.abs_path("../../data/single_cghenm.txt"))
        if henm is not None:
            self.get_bonds(henm)