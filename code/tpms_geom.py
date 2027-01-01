"""tpms_geom.py - voxel geometry of stretched TPMS unit cells for the permeability dataset.

Level-set families and stretch convention:
F_k(x*) = c, SOLID where F >= c, FLUID where F < c.  x* = (2 pi / L) S^-1 x with S = diag(lam^-1/2, lam^-1/2, lam),
det S = 1, i.e. one cell is L lam^-1/2 x L lam^-1/2 x L lam (stretch along the cell z axis, the "easy" axis).

Tilt theta is NOT voxelised here: a tilted cell is the same periodic medium seen in a rotated frame, so its
permeability tensor is R_y(theta) K0 R_y(theta)^T with K0 from the cell-aligned run (see rotate_tensor).

One periodic unit cell is voxelised with N^3 voxels of equal volume: nx = ny = round(N lam^-1/2), nz = round(N lam).
Because of the rounding the realised stretch is lam_eff = (nz / nx)^(2/3); it is returned and stored.
The threshold c sits in the gap between level-set values nearest the eps-quantile (threshold_in_gap), so the
voxel porosity is eps to within one symmetric tie group (stored as eps_voxel) and the voxels do not depend on
last-bit rounding of sin/cos (same geometry on every machine, cell symmetry kept).
"""
import numpy as np

FAMILIES = ("G", "D", "P", "I")
NAMES = {"G": "Gyroid", "D": "Diamond", "P": "Primitive", "I": "I-WP", "V": "Neovius", "S": "Fischer-Koch S"}
NEW_FAMILIES = ("V", "S")   # families of the unseen-family test


def F(k, x, y, z):
    if k == "G":
        return np.sin(x) * np.cos(y) + np.sin(y) * np.cos(z) + np.sin(z) * np.cos(x)
    if k == "D":
        return (np.sin(x) * np.sin(y) * np.sin(z) + np.sin(x) * np.cos(y) * np.cos(z)
                + np.cos(x) * np.sin(y) * np.cos(z) + np.cos(x) * np.cos(y) * np.sin(z))
    if k == "P":
        return np.cos(x) + np.cos(y) + np.cos(z)
    if k == "I":
        return (2 * (np.cos(x) * np.cos(y) + np.cos(y) * np.cos(z) + np.cos(z) * np.cos(x))
                - (np.cos(2 * x) + np.cos(2 * y) + np.cos(2 * z)))
    if k == "V":   # Neovius
        return 3 * (np.cos(x) + np.cos(y) + np.cos(z)) + 4 * np.cos(x) * np.cos(y) * np.cos(z)
    if k == "S":   # Fischer-Koch S
        return (np.cos(2 * x) * np.sin(y) * np.cos(z) + np.cos(x) * np.cos(2 * y) * np.sin(z)
                + np.sin(x) * np.cos(y) * np.cos(2 * z))
    raise ValueError(k)


def box_shape(N, lam):
    a = lam ** -0.5
    nx = max(4, int(round(N * a)))
    nz = max(4, int(round(N * lam)))
    return nx, nx, nz


GAP_TOL = 1e-9  # level-set values closer than this are one tie group (symmetric voxels differ only by ~1e-15)


def threshold_in_gap(f, eps, tol=GAP_TOL):
    """Threshold c for 'solid = f >= c' with voxel porosity as close to eps as tie groups allow.

    The plain eps-quantile lands on a value that many voxels share by symmetry; last-bit rounding in sin/cos
    then splits that tie group differently on each processor (and between symmetric voxels on one processor).
    Here c is put in the middle of the nearest gap wider than tol between sorted values of f, so no voxel lies
    within tol/2 of c: the geometry is the same on every machine and keeps the cell's symmetry.
    """
    v = np.sort(f.ravel())
    n = v.size
    k = int(round(eps * n))  # number of fluid voxels wanted (fluid = the k smallest values)
    k = min(max(k, 1), n - 1)
    gaps = np.flatnonzero(np.diff(v) > tol) + 1  # split positions j: v[j-1] < v[j] - tol
    if gaps.size == 0:
        raise ValueError("no gap in level-set values")
    j = int(gaps[np.argmin(np.abs(gaps - k))])
    return float(0.5 * (v[j - 1] + v[j]))


def cell(k, eps, lam=1.0, N=96):
    """Return (solid bool array [nx,ny,nz], info dict) for one periodic unit cell."""
    nx, ny, nz = box_shape(N, lam)
    tx = 2 * np.pi * (np.arange(nx) + 0.5) / nx
    tz = 2 * np.pi * (np.arange(nz) + 0.5) / nz
    X, Y, Z = np.meshgrid(tx, tx, tz, indexing="ij")
    f = F(k, X, Y, Z)
    c = threshold_in_gap(f, eps)
    solid = f >= c
    lam_eff = (nz / nx) ** (2.0 / 3.0)
    info = dict(family=k, eps_target=eps, eps_voxel=float(1 - solid.mean()), lam=lam, lam_eff=lam_eff,
                c=c, nx=nx, ny=ny, nz=nz, N=N)
    return solid, info


def specific_surface(solid):
    """Fluid-solid face area per unit volume, voxel units (periodic)."""
    s = solid.astype(np.int8)
    faces = 0
    for ax in range(3):
        faces += int(np.count_nonzero(s != np.roll(s, 1, axis=ax)))
    return faces / solid.size


def rotate_tensor(K0, theta):
    """K in the frame where the cell is rotated by theta about y: R K0 R^T."""
    c, s = np.cos(theta), np.sin(theta)
    R = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
    return R @ K0 @ R.T


def sc_spheres(N, c_solid):
    """Simple-cubic array of spheres (one sphere per N^3 cell), solid fraction c_solid. Validation case."""
    a = (3 * c_solid / (4 * np.pi)) ** (1 / 3) * N
    t = np.arange(N) + 0.5 - N / 2
    X, Y, Z = np.meshgrid(t, t, t, indexing="ij")
    return (X ** 2 + Y ** 2 + Z ** 2) <= a ** 2, a


def slit(N, h):
    """Plane channel: fluid gap of h voxels, wall of N - h voxels, walls normal to z. Validation case."""
    solid = np.zeros((4, 4, N), bool)
    solid[:, :, h:] = True
    return solid


# ---------- smooth walls: the wall is the continuous surface F = c, not the voxel faces ----------
_C_CONT = {}


def continuous_threshold(k, eps, M=256):
    """Threshold c whose CONTINUOUS porosity (volume fraction of F < c in one period) is eps.

    Estimated from F at M^3 cell-centred sample points of one period (a stretch keeps volume fractions, so c
    does not depend on lam or N). The sample porosity error is far below 1e-4 at M = 256. Used with smooth
    (interpolated bounce-back) walls, where the solver sees the surface itself, so the geometry is the same for
    every N and the porosity is the true one, not a voxel count."""
    key = (k, round(float(eps), 6), M)
    if key not in _C_CONT:
        t = 2 * np.pi * (np.arange(M) + 0.5) / M
        vals = []
        for i0 in range(0, M, 32):                     # in slabs, to keep memory near 70 MB
            X, Y, Z = np.meshgrid(t[i0:i0 + 32], t, t, indexing="ij")
            vals.append(F(k, X, Y, Z).ravel())
        v = np.sort(np.concatenate(vals))
        n = v.size
        j = min(max(int(round(eps * n)), 1), n - 1)
        _C_CONT[key] = float(0.5 * (v[j - 1] + v[j]))
    return _C_CONT[key]


def levelset_fn(k, cell_shape):
    """F at points given in node-index coordinates of a box built from cells of shape cell_shape (any number of
    tiles: F is 2 pi periodic). Node (i, j, k) sits at x* = 2 pi (i + 0.5) / nx, as in cell()."""
    nx, ny, nz = cell_shape

    def f(px, py, pz):
        return F(k, 2 * np.pi * (px + 0.5) / nx, 2 * np.pi * (py + 0.5) / ny, 2 * np.pi * (pz + 0.5) / nz)
    return f


def cell_smooth(k, eps, lam=1.0, N=96, M=256):
    """As cell(), for smooth walls: nodes are solid where F >= c with c = continuous_threshold(k, eps), and the
    returned levelset (node-index coordinates) gives the wall position between nodes. Returns (solid, info, f)."""
    nx, ny, nz = box_shape(N, lam)
    tx = 2 * np.pi * (np.arange(nx) + 0.5) / nx
    tz = 2 * np.pi * (np.arange(nz) + 0.5) / nz
    X, Y, Z = np.meshgrid(tx, tx, tz, indexing="ij")
    f = F(k, X, Y, Z)
    c = continuous_threshold(k, eps, M)
    gap = float(np.abs(f - c).min())
    solid = f >= c
    lam_eff = (nz / nx) ** (2.0 / 3.0)
    info = dict(family=k, eps_target=eps, eps_voxel=float(1 - solid.mean()), eps_continuous=eps, lam=lam,
                lam_eff=lam_eff, c=c, nx=nx, ny=ny, nz=nz, N=N, wall_geometry="levelset", min_node_gap=gap)
    return solid, info, levelset_fn(k, (nx, ny, nz))
