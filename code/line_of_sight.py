"""line_of_sight.py FAMILY EPS LAMBDA - line-of-sight share chi of a TPMS cell (section 6 of the paper).

chi is the share of the pore volume from which a straight path of length 2L along the flow stays in the fluid.
Example: python line_of_sight.py P 0.65 1.0"""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import qmc
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tpms_geom


def line_of_sight(family, eps, lam=1.0, axis=0, length=2.0, points=5000, step=0.01, seed=1):
    c = tpms_geom.continuous_threshold(family, eps, 128); edges = np.array([lam ** -0.5, lam ** -0.5, lam])
    fluid = lambda x: tpms_geom.F(family, *(2 * np.pi * x.T)) < c
    x = qmc.Sobol(3, seed=seed).random(2 ** 14); x = x[fluid(x)][:points]; n = len(x)
    move = np.zeros(3); move[axis] = step; move = move / edges
    for _ in range(int(round(length / step))):
        x = x + move; x = x[fluid(x)]
        if not len(x): break
    return len(x) / n


if __name__ == "__main__":
    fam, eps, lam = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    for ax, name in ((0, "x"), (2, "z")): print(f"{fam} eps {eps} lambda {lam} flow along {name}: chi = {line_of_sight(fam, eps, lam, ax):.4f}")
