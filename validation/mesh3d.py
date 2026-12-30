#!/usr/bin/env python3
"""
mesh3d.py -- tetrahedral box mesh for agrid3d, written in TetGen format
(<name>.node / <name>.ele), so meshes from TetGen itself can be used the
same way later.

Each cube of a regular lattice is split into 6 tetrahedra (Kuhn/Freudenthal
split, conforming everywhere).  Options:
  --jitter f   random perturbation of the nodes by +-f*h (tests the scheme on
               an irregular mesh; boundary nodes stay on their boundary face)
  --topo  H,W  Gaussian hill of height H and half-width W [m] at (0,0); the
               mesh is stretched vertically, bottom stays flat
  --layer d    element region 2 below depth d (region 1 above)

Node boundary marker: 1 = free surface (top), 2 = other boundary, 0 = interior
Coordinates: x, y horizontal, z UP; surface at z = 0 (before topography).

Example:
  python3 mesh3d.py lamb --x -1200 1200 --y -1200 1200 --zbot -1200 --h 20
"""
import argparse
import time
import numpy as np


def build(xr, yr, zbot, h):
    nx = int(round((xr[1] - xr[0]) / h)) + 1
    ny = int(round((yr[1] - yr[0]) / h)) + 1
    nz = int(round((0. - zbot) / h)) + 1
    xs = np.linspace(xr[0], xr[1], nx)
    ys = np.linspace(yr[0], yr[1], ny)
    zs = np.linspace(zbot, 0., nz)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing='ij')
    pts = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    def nid(i, j, k):
        return (i * ny + j) * nz + k

    i, j, k = np.meshgrid(np.arange(nx - 1), np.arange(ny - 1),
                          np.arange(nz - 1), indexing='ij')
    i, j, k = i.ravel(), j.ravel(), k.ravel()
    # cube corners by bit pattern (dx,dy,dz)
    c = {}
    for b in range(8):
        dx, dy, dz = b & 1, (b >> 1) & 1, (b >> 2) & 1
        c[(dx, dy, dz)] = nid(i + dx, j + dy, k + dz)
    e = [np.array(v) for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
    tets = []
    # Kuhn split: paths 000 -> e_a -> e_a+e_b -> 111 for all permutations
    for a, b, cc in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
        p0 = (0, 0, 0)
        p1 = tuple(e[a])
        p2 = tuple(e[a] + e[b])
        p3 = (1, 1, 1)
        tets.append(np.column_stack([c[p0], c[p1], c[p2], c[p3]]))
    tets = np.vstack(tets)

    bm = np.zeros(len(pts), dtype=int)
    tol = 1e-6 * h
    side = ((np.abs(pts[:, 0] - xr[0]) < tol) | (np.abs(pts[:, 0] - xr[1]) < tol) |
            (np.abs(pts[:, 1] - yr[0]) < tol) | (np.abs(pts[:, 1] - yr[1]) < tol) |
            (np.abs(pts[:, 2] - zbot) < tol))
    bm[side] = 2
    bm[np.abs(pts[:, 2]) < tol] = 1
    return pts, tets, bm, (xr, yr, zbot, h)


def jitter(pts, bm, box, f, seed=1):
    xr, yr, zbot, h = box
    rng = np.random.default_rng(seed)
    d = rng.uniform(-f * h, f * h, pts.shape)
    tol = 1e-6 * h
    on_x = (np.abs(pts[:, 0] - xr[0]) < tol) | (np.abs(pts[:, 0] - xr[1]) < tol)
    on_y = (np.abs(pts[:, 1] - yr[0]) < tol) | (np.abs(pts[:, 1] - yr[1]) < tol)
    on_z = (np.abs(pts[:, 2] - zbot) < tol) | (np.abs(pts[:, 2]) < tol)
    d[on_x, 0] = 0.
    d[on_y, 1] = 0.
    d[on_z, 2] = 0.
    return pts + d


def topo(pts, box, H, W):
    zbot = box[2]
    t = H * np.exp(-(pts[:, 0] ** 2 + pts[:, 1] ** 2) / W ** 2)
    out = pts.copy()
    out[:, 2] = pts[:, 2] + t * (pts[:, 2] - zbot) / (0. - zbot)
    return out


def volumes(pts, tets):
    p = pts[tets]
    d1, d2, d3 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
    return np.einsum('ij,ij->i', d1, np.cross(d2, d3)) / 6.


def write(name, pts, tets, bm, region):
    with open(name + '.node', 'w') as f:
        f.write(f'{len(pts)} 3 0 1\n')
        np.savetxt(f, np.column_stack([np.arange(1, len(pts) + 1), pts, bm]),
                   fmt='%d %.4f %.4f %.4f %d')
    with open(name + '.ele', 'w') as f:
        f.write(f'{len(tets)} 4 1\n')
        np.savetxt(f, np.column_stack([np.arange(1, len(tets) + 1), tets + 1, region]),
                   fmt='%d')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('name')
    ap.add_argument('--x', nargs=2, type=float, default=[-1200., 1200.])
    ap.add_argument('--y', nargs=2, type=float, default=[-1200., 1200.])
    ap.add_argument('--zbot', type=float, default=-1200.)
    ap.add_argument('--h', type=float, default=20.)
    ap.add_argument('--jitter', type=float, default=0.)
    ap.add_argument('--topo', type=str, default='')
    ap.add_argument('--layer', type=float, default=0.)
    a = ap.parse_args()

    t0 = time.time()
    pts, tets, bm, box = build(a.x, a.y, a.zbot, a.h)
    if a.jitter > 0:
        pts = jitter(pts, bm, box, a.jitter)
    if a.topo:
        H, W = map(float, a.topo.split(','))
        pts = topo(pts, box, H, W)
    v = volumes(pts, tets)
    neg = v < 0
    tets[neg] = tets[neg][:, [0, 1, 3, 2]]       # positive orientation
    v = np.abs(v)
    region = np.ones(len(tets), dtype=int)
    if a.layer > 0:
        zc = pts[tets][:, :, 2].mean(axis=1)
        region[zc < -a.layer] = 2
    print(f'nodes {len(pts)}  tets {len(tets)}  '
          f'min/max volume {v.min():.3g}/{v.max():.3g} (cube/6 = {a.h**3/6:.3g})')
    if v.min() <= 1e-9 * a.h ** 3:
        raise SystemExit('degenerate tetrahedra -- reduce jitter')
    write(a.name, pts, tets, bm, region)
    print(f'written {a.name}.node/.ele in {time.time()-t0:.1f} s')


if __name__ == '__main__':
    main()
