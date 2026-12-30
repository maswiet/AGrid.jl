#!/usr/bin/env python3
"""Gaussian-hill test mesh for agrid (same conventions as make_merapi_mesh.py).
Model 4000 m wide, base at z = 0, flat surface at 2000 m with a Gaussian hill
h(x) = 500 exp(-((x-2000)/400)^2) m. Units = dx metres (dx = 10 m).
Nodes 1..n: base (attr 10); n+1..2n: surface from right to left (attr 99, receivers)."""
import subprocess
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
TRI = HERE.parents[2] / "topography" / "merapi_demnas" / "triangle"
DX, L, H0, A, S = 10.0, 4000.0, 2000.0, 500.0, 400.0
n = int(L / DX)
xm = np.arange(1, n + 1) * DX
h = (H0 + A * np.exp(-((xm - L / 2) / S) ** 2)) / DX
xs = np.concatenate([np.arange(1, n + 1), np.arange(n, 0, -1)]).astype(float)
zs = np.concatenate([np.zeros(n), h[::-1]])
attr = np.concatenate([np.full(n, 10), np.full(n, 99)])
npt = 2 * n
with open(HERE / "hill.node", "w") as f:
    f.write(f"{npt:6d} {2:6d} {0:6d} {1:6d}\n")
    for i in range(npt):
        f.write(f"{i + 1:6d} {xs[i]:10.4f} {zs[i]:10.4f} {attr[i]:6d}\n")
with open(HERE / "hill.poly", "w") as f:
    f.write(f"{npt:6d} {2:6d} {0:6d} {0:6d}\n")
    for i in range(npt):
        f.write(f"{i + 1:6d} {xs[i]:10.4f} {zs[i]:10.4f}\n")
    f.write(f"{npt:6d} {0:6d}\n{1:6d} {npt:6d} {1:6d}\n")
    for i in range(1, npt):
        f.write(f"{i + 1:6d} {i:6d} {i + 1:6d}\n")
    f.write(f"{0:6d} {0:6d}\n")
subprocess.run([str(TRI), "-pqa0.6", "-Q", str(HERE / "hill")], check=True)
print(open(HERE / "hill.1.node").readline().split()[0], "nodes,",
      open(HERE / "hill.1.ele").readline().split()[0], "triangles")
