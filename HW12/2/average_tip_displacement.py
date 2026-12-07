"""Integrate the piecewise linear trace along the vertical free end."""
from ast import literal_eval
from pathlib import Path

import numpy as np


def average_tip_displacement(nodes, displacement):
    nodes = np.asarray(nodes)
    tip = np.flatnonzero(nodes[:, 0] == np.max(nodes[:, 0]))
    tip = tip[np.argsort(nodes[tip, 1])]
    y = nodes[tip, 1]
    uy = np.asarray(displacement)[tip, 1]
    return np.sum(np.diff(y) * (uy[:-1] + uy[1:]) / 2) / (y[-1] - y[0])


if __name__ == "__main__":
    nodes = literal_eval(Path("nodal_coordinates.txt").read_text())
    displacement = literal_eval(Path("nodal_displacements.txt").read_text())
    print(average_tip_displacement(nodes, displacement))

