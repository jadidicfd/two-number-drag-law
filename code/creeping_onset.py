"""creeping_onset.py FAMILY EPS LAMBDA [N] - onset coefficient of inertia of a TPMS cell from two creeping-flow solves.

Weak inertia adds dp/dp_Darcy - 1 = A Re_K^2. A follows from the Stokes flow u0 and its linear response u1 to -(u0.grad)u0,
A Re_K^2 = Re_L^2 <|grad u1|^2>/<|grad u0|^2> (section 4 of the paper). No inertial run is needed.
Finite differences on the voxel cell of tpms_geom.py, N cells per edge (default 32). Needs numpy and scipy.
Example: python creeping_onset.py G 0.65 1.0"""
import sys
from pathlib import Path
import numpy as np, scipy.sparse as sp
sys.path.insert(0, str(Path(__file__).resolve().parent))
import stokes_series, tpms_geom


class Box(stokes_series.Stokes):
    """The solver of stokes_series.py for a box of nx x ny x nz cubic voxels. Lengths in L = (cell volume)^(1/3)."""

    def __init__(self, solid):
        self.sh = shape = solid.shape; self.V = solid.size; self.h = 1.0 / self.V ** (1 / 3); f = ~solid; self.f = f
        index = np.arange(self.V).reshape(shape); self.lu = []
        self.open = [f & np.roll(f, -1, d) for d in range(3)]
        self.sol2 = [(~f) & np.roll(~f, -1, d) for d in range(3)]
        for d in range(3):
            op = self.open[d]; m = int(op.sum()); number = -np.ones(self.V, int); number[op.ravel()] = np.arange(m)
            diag = np.zeros(m); row = []; col = []; me = np.arange(m)
            for ax in range(3):
                for sg in (-1, 1):
                    near = np.roll(op, sg, ax)[op]; wall = np.roll(self.sol2[d], sg, ax)[op]
                    diag += np.where(wall & (ax != d), 2.0, 1.0)
                    row.append(me[near]); col.append(number[np.roll(index, sg, ax)[op]][near])
            row = np.concatenate(row); col = np.concatenate(col)
            A = (sp.diags(diag) - sp.csr_matrix((np.ones(len(row)), (row, col)), shape=(m, m))) / self.h ** 2
            self.lu.append((A.tocsr(), A.tocsr(), 1 / A.diagonal()))

    def _emb(self, d, x):
        a = np.zeros(self.sh); a[self.open[d]] = x; return a


def onset(family, eps, lam=1.0, N=32, tol=1e-7):
    """Returns {axis: (K/L^2, A)} for flow along x and along the stretch z, with A as in dp/dp_Darcy - 1 = A Re_K^2."""
    box = Box(tpms_geom.cell(family, eps, lam, N)[0]); box.factor(); E = []
    for d in range(3):
        force = np.zeros((3,) + box.sh); force[d] = box.open[d]; E.append(box.solve(force, tol)[0])
    M = np.array([box.mean(e) for e in E]).T; inv = np.linalg.inv(M); out = {}
    dissipation = lambda a: (a * box.lap(a)).sum() / box.V
    for ax, name in ((0, "x"), (2, "z")):
        u0 = sum(inv[d, ax] * E[d] for d in range(3))
        w = box.solve(-box.conv(u0, u0), tol)[0]; g = -inv @ box.mean(w)
        u1 = w + sum(g[d] * E[d] for d in range(3))
        out[name] = (M[ax, ax], dissipation(u1) / dissipation(u0) / M[ax, ax])
    return out


if __name__ == "__main__":
    fam, eps, lam = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); N = int(sys.argv[4]) if len(sys.argv) > 4 else 32
    for axis, (K, A) in onset(fam, eps, lam, N).items(): print(f"{fam} eps {eps} lambda {lam} flow along {axis}: K/L^2 = {K:.6g}, A = {A:.5g}")
