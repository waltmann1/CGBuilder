
def get_positions_from_lammpstrj(tfile, frame=0):
    from mscg import Trajectory

    cgt = Trajectory(tfile, fmt="lammpstrj")
    for _ in range(frame + 1):
        cgt.read_frame()

    return cgt.x


def get_positions_from_pdb(filename):
    positions = []
    with open(filename) as f:
        data = f.readlines()
        for ind, line in enumerate(data):
            s = line.split()
            if s[0] == "ATOM":
                positions.append([float(line[31:38]), float(line[39:46]), float(line[47:56])])
    return positions