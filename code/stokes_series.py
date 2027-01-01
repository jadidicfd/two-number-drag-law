"""Reynolds-number series of the drag of a periodic voxel cell from linear (Stokes) solves only.
Units: cell length L = 1, viscosity 1, superficial velocity 1, so that Re = Re_L.
u = u0 + Re u1 + Re^2 u2 + ..., mean(u0) = U, mean(uk) = 0 for k > 0; force G = G0 + Re G1 + ...
Staggered grid (velocity on faces, pressure in cells), walls on the voxel faces, skew-symmetric central convection."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, time

class Cell:
    def __init__(s, solid):
        s.n = n = solid.shape[0]; assert solid.shape == (n, n, n)
        s.h = 1.0/n; f = ~solid; s.f = f; idx = np.arange(n**3).reshape(n, n, n)
        # face i of direction d lies between cell c and c+e_d
        s.open = [f & np.roll(f, -1, d) for d in range(3)]
        s.sol2 = [(~f) & np.roll(~f, -1, d) for d in range(3)]
        s.lu = []; s.num = []
        for d in range(3):
            op = s.open[d]; num = -np.ones(n**3, int); num[op.ravel()] = np.arange(op.sum()); s.num.append(num)
            m = op.sum(); diag = np.zeros(m); R = []; C = []
            me = np.arange(m)
            for ax in range(3):
                for sg in (-1, 1):
                    nb = np.roll(op, sg, ax)[op]; ns = np.roll(s.sol2[d], sg, ax)[op]
                    diag += np.where(ns & (ax != d), 2.0, 1.0)
                    j = num[np.roll(idx, sg, ax)[op]]; R.append(me[nb]); C.append(j[nb])
            R = np.concatenate(R); C = np.concatenate(C)
            A = (sp.diags(diag) - sp.csr_matrix((np.ones(len(R)), (R, C)), shape=(m, m)))/s.h**2
            s.lu.append((A.tocsr(), A.tocsr().astype(np.float64), 1/A.diagonal()))
        s.nf = f.sum()
    def lap(s, u):
        return np.array([s._emb(d, s.lu[d][0] @ u[d][s.open[d]]) for d in range(3)])
    def _emb(s, d, x):
        a = np.zeros((s.n,)*3); a[s.open[d]] = x; return a
    def grad(s, p):
        return np.array([(np.roll(p, -1, d)-p)/s.h*s.open[d] for d in range(3)])
    def div(s, u):
        return sum((u[d]-np.roll(u[d], 1, d))/s.h for d in range(3))
    def mean(s, u): return u.reshape(3, -1).mean(1)
    def conv(s, a, b):
        """(a.grad) b, skew-symmetric part of the central scheme for divergence-free a."""
        out = np.zeros_like(b)
        for d in range(3):
            for ax in range(3):
                # flux velocity a_ax interpolated to the point between b_d(x) and b_d(x+e_ax)
                if ax == d: af = 0.5*(a[d]+np.roll(a[d], -1, d))
                else: af = 0.5*(a[ax]+np.roll(a[ax], -1, d))
                F = af*0.5*(b[d]+np.roll(b[d], -1, ax))
                out[d] += (F-np.roll(F, 1, ax))/s.h
            out[d] *= s.open[d]
        return out

def mg_solve(A, prec, b, x0, tol):
    x, info = sla.cg(A, b, x0=x0, rtol=tol, atol=0, maxiter=2000, M=prec)
    if info: raise RuntimeError(f'CG failed {info}')
    return x

class Stokes(Cell):
    """Direct factorisation of the three velocity blocks, conjugate gradients on the pressure."""
    def factor(s):
        t = time.time(); s.F = []
        for d in range(3): s.F.append(sla.splu(s.lu[d][0].tocsc(), permc_spec='MMD_AT_PLUS_A', diag_pivot_thresh=0.0, options=dict(SymmetricMode=True)))
        s.tf = time.time()-t
    def ainv(s, r): return np.array([s._emb(d, s.F[d].solve(r[d][s.open[d]])) for d in range(3)])
    def solve(s, rhs, tol=1e-9, itmax=400):
        """-lap u + grad p = rhs, div u = 0"""
        u = s.ainv(rhs); f = s.f; r = -s.div(u)*f; r[f] -= r[f].mean()
        p = np.zeros_like(r); q = r.copy(); rr = (r*r).sum(); r0 = max(np.sqrt((s.div(np.abs(u))**2).sum()), 1e-300); s.it = 0
        # S p = -div A^-1 grad p ; solve S p = -div A^-1 rhs... sign handled below
        while np.sqrt(rr) > tol*r0 and s.it < itmax:
            w = s.ainv(s.grad(q)); Sq = -s.div(w)*f; Sq[f] -= Sq[f].mean()
            al = rr/(q*Sq).sum(); p += al*q; r -= al*Sq; u += -0*w
            u = u  # updated after the loop from p
            rn = (r*r).sum(); q = r+rn/rr*q; rr = rn; s.it += 1
        u = s.ainv(rhs-s.grad(p)); s.res = np.abs(s.div(u)*f).max()
        return u, p

def series(solid, K, axis=0, tol=1e-9, verbose=True):
    c = Stokes(solid); c.factor()
    if verbose: print('unknowns', [int(o.sum()) for o in c.open], 'factor s %.1f' % c.tf, flush=True)
    E = []
    for d in range(3):
        e = np.zeros((3, c.n, c.n, c.n)); e[d] = c.open[d]
        E.append(c.solve(e, tol)[0])
    M = np.array([c.mean(e) for e in E]).T   # mean velocity for unit forces: permeability tensor K/L^2
    U = np.zeros(3); U[axis] = 1; g = np.linalg.solve(M, U)
    us = [sum(g[d]*E[d] for d in range(3))]; G = [g]
    for k in range(1, K+1):
        rhs = -sum(c.conv(us[i], us[k-1-i]) for i in range(k))
        w = c.solve(rhs, tol)[0]; g = -np.linalg.solve(M, c.mean(w))
        us.append(w+sum(g[d]*E[d] for d in range(3))); G.append(g)
    G = np.array(G); return c, us, G, M
