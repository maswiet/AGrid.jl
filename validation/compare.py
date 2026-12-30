#!/usr/bin/env python3
"""
compare.py -- AGrid.jl (Julia) versus the Fortran programs agrid and agrid3d.

For every case three runs are compared:
  J  : AGrid.jl (Julia)
  FN : Fortran, gfortran -O3 -march=native -ffp-contract=off  (no fused multiply-add)
  F  : Fortran, gfortran -O3 -march=native                    (default, FMA contraction)

Metrics, for every output array a (test) against b (reference):
  bitwise  fraction of samples that are bit-identical
  maxrel   max|a - b| / max|b|
  nrms     median over traces of ||a - b|| / ||b||

Writes validation/results/compare_summary.md and the figures used in paper/.
usage: python3 compare.py
"""
import os
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H = Path(__file__).resolve().parent
sys.path.insert(0, str(H))
OUT = H / "results"
OUT.mkdir(exist_ok=True)
PAPER = H.parent / "paper"
rows = []


def metrics(a, b, traces=None):
    a = np.asarray(a, np.float64); b = np.asarray(b, np.float64)
    bit = np.mean(a == b)
    maxrel = np.abs(a - b).max() / np.abs(b).max()
    if traces is not None:
        A = a.reshape(traces); B = b.reshape(traces)
        nr = np.sqrt(((A - B) ** 2).sum(1) / np.maximum((B ** 2).sum(1), 1e-300))
        nrms = np.median(nr[(B ** 2).sum(1) > 0])
    else:
        nrms = np.nan
    return bit, maxrel, nrms


def add(case, what, pair, m):
    rows.append((case, what, pair) + m)


# ---------------------------------------------------------------- 2D (Gaussian hill)
def seis2d(d, c):
    # values are Float32 printed in decimal (Fortran: 9 digits, Julia: shortest round-trip form)
    a = np.fromfile(d / f"ev_{c}", sep=" ").astype(np.float32)
    nr, nt = int(a[0]), int(a[1])
    return a[3:3 + nr * nt].reshape(nr, nt), a[2]


W2 = H / "work2d"
if (W2 / "A_F" / "ev_x").exists() and (W2 / "A_J" / "ev_x").exists():
    for case in "AB":
        for c in "xz":
            J, _ = seis2d(W2 / f"{case}_J", c)
            for ref in ("FN", "F"):
                R, _ = seis2d(W2 / f"{case}_{ref}", c)
                add(f"2D hill {case}", f"seismograms {c}", f"J vs {ref}", metrics(J, R, J.shape))
            R, _ = seis2d(W2 / f"{case}_F", c)
            Fn, _ = seis2d(W2 / f"{case}_FN", c)
            add(f"2D hill {case}", f"seismograms {c}", "FN vs F", metrics(Fn, R, R.shape))
        sj = np.fromfile(W2 / f"{case}_J" / "ev_x_snp.f32", "<f4")
        for ref in ("FN", "F"):
            sr = np.fromfile(W2 / f"{case}_{ref}" / "ev_x_snp.f32", "<f4")
            add(f"2D hill {case}", "snapshots vx", f"J vs {ref}", metrics(sj, sr))
else:
    print("skipping 2D comparison (work2d Fortran/Julia runs not found)")


# ---------------------------------------------------------------- 3D
def seis3d(d, name):
    a = np.loadtxt(d / f"{name}_seis.txt").astype(np.float32)
    return a[:, 0], a[:, 1:].reshape(len(a), -1, 3)


def grid3d(d, name):
    raw = np.fromfile(d / f"{name}_grid.f32", "<f4")
    ng, ns = raw[:2].view("<i4")
    return raw[2 + 1 + 3 * ng:].reshape(ns, ng, 9)


W3 = H / "work3d"
for case, name in (("lamb", "L"), ("hill", "H")):
    D = W3 / case
    if not (D / "J" / f"{name}_seis.txt").exists():
        print("missing", D); continue
    tJ, sJ = seis3d(D / "J", name)
    for ref in ("FN", "F"):
        _, sR = seis3d(D / ref, name)
        tr = (sJ.shape[1] * 3, sJ.shape[0])
        add(f"3D {case}", "seismograms (text, 6 digits)", f"J vs {ref}",
            metrics(sJ.transpose(1, 2, 0).reshape(tr), sR.transpose(1, 2, 0).reshape(tr), tr))
        vJ = np.fromfile(D / "J" / f"{name}_surf_vz.f32", "<f4")
        vR = np.fromfile(D / ref / f"{name}_surf_vz.f32", "<f4")
        add(f"3D {case}", "surface vz snapshots (binary)", f"J vs {ref}", metrics(vJ, vR))
        if (D / "J" / f"{name}_grid.f32").exists():
            gJ = grid3d(D / "J", name); gR = grid3d(D / ref, name)
            add(f"3D {case}", "grid stress+velocity (binary)", f"J vs {ref}", metrics(gJ, gR))


# ---------------------------------------------------------------- timings
def loop_time(log, key):
    for l in open(log):
        if key in l:
            return l
    return ""


# ---------------------------------------------------------------- write summary
with open(OUT / "compare_summary.md", "w") as f:
    f.write("| case | output | pair | bitwise equal | max abs diff / max | median trace NRMS |\n")
    f.write("|---|---|---|---|---|---|\n")
    for c, w, p, bit, mr, nr in rows:
        nrs = "–" if np.isnan(nr) else f"{nr:.1e}"
        f.write(f"| {c} | {w} | {p} | {100*bit:.1f} % | {mr:.1e} | {nrs} |\n")
print(open(OUT / "compare_summary.md").read())


# ---------------------------------------------------------------- Lamb figure (3D)
def panel_label(ax, k, right=False):
    """(a), (b), ... inside the upper-left (or upper-right) corner of the frame."""
    ax.text(0.98 if right else 0.02, 0.95, f"({'abcdefgh'[k]})", transform=ax.transAxes,
            ha="right" if right else "left", va="top", fontsize=10, fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5, alpha=0.8))


def lamb_figure():
    from lamb_ref import lamb_uz, ricker
    D = W3 / "lamb"
    if not (D / "J" / "L_seis.txt").exists():
        return
    rec = np.atleast_2d(np.loadtxt(D / "J" / "L_rec.txt", comments="#"))[:, 2:5]
    r = np.hypot(rec[:, 0], rec[:, 1])
    runs = {}
    for v in ("J", "F"):
        t, s = seis3d(D / v, "L")
        dt = t[1] - t[0]
        runs[v] = (t + 0.5 * dt, -np.cumsum(s[:, :, 2], 0) * dt)    # displacement along the force
    tref = np.arange(0, 2.7, 1e-3)
    uref = lamb_uz(r, tref, ricker(tref, 3.0, 0.4), 3000., 1732.05, 2000., F=1e10)
    tmax = 1.4
    sel = [0, 2, 5]
    fig, ax = plt.subplots(len(sel), 1, figsize=(6.4, 5.2), sharex=True)
    lines = []
    for k, i in enumerate(sel):
        tu, uJ = runs["J"]; _, uF = runs["F"]
        ref = np.interp(tu, tref, uref[i]); amp = np.abs(ref).max()
        m = tu <= tmax
        eJ = np.sqrt(((uJ[m, i] - ref[m]) ** 2).sum() / (ref[m] ** 2).sum())
        eF = np.sqrt(((uF[m, i] - ref[m]) ** 2).sum() / (ref[m] ** 2).sum())
        dJF = np.abs(uJ[:, i] - uF[:, i]).max() / np.abs(uF[:, i]).max()
        lines.append((r[i], np.degrees(np.arctan2(rec[i, 1], rec[i, 0])), eF, eJ, dJF))
        ax[k].plot(tref, uref[i] / amp, color="0.6", lw=3, label="analytical (f–k)")
        ax[k].plot(tu, uF[:, i] / amp, "k", lw=1.3, label="Fortran agrid3d")
        ax[k].plot(tu, uJ[:, i] / amp, "--", color="C3", lw=1.3, label="AGrid.jl")
        ax[k].plot(tu, (uJ[:, i] - uF[:, i]) / amp * 1e5 - 0.9, color="C0", lw=0.8,
                   label="(AGrid.jl − Fortran FMA build) × 10$^5$")
        panel_label(ax[k], k)
        ax[k].set_ylabel("$u_z$ (norm.)"); ax[k].grid(alpha=0.3)
    ax[1].legend(fontsize=7, loc="upper left", bbox_to_anchor=(0.08, 0.98), framealpha=0.9)   # quiet part of panel (b)
    ax[-1].set_xlabel("time (s)"); ax[-1].set_xlim(0, tmax)
    fig.tight_layout()
    fig.savefig(PAPER / "fig_lamb3d.png", dpi=200)
    with open(OUT / "lamb_misfit.md", "w") as f:
        f.write("| r (m) | azimuth | rms misfit Fortran | rms misfit Julia | max|J−F|/max|F| |\n|---|---|---|---|---|\n")
        for rr, az, eF, eJ, d in lines:
            f.write(f"| {rr:.0f} | {az:.0f}° | {100*eF:.2f} % | {100*eJ:.2f} % | {d:.1e} |\n")
    print(open(OUT / "lamb_misfit.md").read())


def hill2d_figure():
    if not ((W2 / "A_F" / "ev_xp").exists() and (W2 / "A_J" / "ev_x_snp.f32").exists()):
        return
    xp = np.fromfile(W2 / "A_F" / "ev_xp", sep=" "); zp = np.fromfile(W2 / "A_F" / "ev_zp", sep=" ")
    nop = xp.size
    sJ = np.fromfile(W2 / "A_J" / "ev_x_snp.f32", "<f4").reshape(-1, nop)
    fig = plt.figure(figsize=(7.2, 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.3], hspace=0.35)
    ax = fig.add_subplot(gs[0, :])
    s = sJ[1]; v = np.abs(s).max() * 0.4
    ax.tripcolor(xp, zp, s, cmap="RdBu_r", vmin=-v, vmax=v, shading="gouraud", rasterized=True)
    ax.plot(2000, 1500, "k*", ms=9)
    ax.set_aspect("equal"); ax.set_xlim(0, 4000); ax.set_ylim(0, 2550)
    ax.set_xlabel("x (m)"); ax.set_ylabel("z (m)")
    panel_label(ax, 0)
    for k, (case, c) in enumerate((("A", "x"), ("B", "z"))):
        ax = fig.add_subplot(gs[1, k])
        J, dt = seis2d(W2 / f"{case}_J", c); F, _ = seis2d(W2 / f"{case}_F", c)
        t = np.arange(J.shape[1]) * dt; sc = np.abs(F).max()
        for q, i in enumerate((200, 150, 100, 50)):
            y0 = -q * 1.3
            ax.plot(t, F[i] / sc * 2.5 + y0, "k", lw=1.3, label="Fortran" if q == 0 else None)
            ax.plot(t, J[i] / sc * 2.5 + y0, "--", color="C3", lw=1.0, label="AGrid.jl" if q == 0 else None)
            ax.plot(t, (J[i] - F[i]) / sc * 2.5e5 + y0 - 0.55, color="C0", lw=0.7,
                    label="(AGrid.jl − Fortran FMA) × 10$^5$" if q == 0 else None)
        ax.set_xlabel("time (s)"); ax.set_yticks([])
        ax.set_ylim(top=3.4)                       # room for the panel label and legend
        panel_label(ax, k + 1)
        ax.legend(fontsize=6.5, loc="upper right", framealpha=0.9)   # empty space, upper right
    fig.savefig(PAPER / "fig_hill2d.png", dpi=200, bbox_inches="tight")


hill2d_figure()
lamb_figure()
