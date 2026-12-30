#!/usr/bin/env python3
"""
lamb_ref.py -- reference solution for Lamb's problem (3D): vertical surface
displacement at distance r from a vertical point force F*s(t) on the surface
of a homogeneous half-space.

Method: frequency-wavenumber integration (independent of the FD/FE code)

  u_load(r, w) = F/(2 pi mu) * Int_0^inf h(k,w) J0(k r) k dk
  h = - kb^2 nu_a / R(k),   R = (2k^2 - kb^2)^2 - 4 k^2 nu_a nu_b
  nu = sqrt(k^2 - (w/c)^2),  Re(nu) > 0

u_load is positive IN THE DIRECTION OF THE FORCE.  The static part
h0 = a^2 / (2k(a^2-b^2)) is subtracted and added back analytically
(Boussinesq: u = F(1-nu)/(2 pi mu r)), complex frequency w - i*eta removes
the Rayleigh pole from the real k axis.
"""
import numpy as np
from scipy.special import j0


def ricker(t, f0, t0):
    a = (np.pi * f0 * (t - t0)) ** 2
    return (1 - 2 * a) * np.exp(-a)


def lamb_uz(r_list, t, stf, vp, vs, rho, F=1.0, kmax=None, dk=None):
    """vertical displacement (along the force) for source time function stf(t)."""
    mu = rho * vs ** 2
    nt = len(t)
    dt = t[1] - t[0]
    T = nt * dt
    eta = 1.0 * np.pi / T                      # damping of complex frequency
    npad = 1
    while npad < 2 * nt:
        npad *= 2
    S = np.fft.rfft(stf * np.exp(-eta * t), npad)
    w = 2 * np.pi * np.fft.rfftfreq(npad, dt)
    keep = np.abs(S) > 1e-6 * np.abs(S).max()
    wc = w - 1j * eta
    if kmax is None:
        kmax = 3.0 * w[keep].max() / vs
    if dk is None:
        dk = 0.1 * eta / vs                    # resolves the damped Rayleigh pole
    k = np.arange(0.5 * dk, kmax, dk)
    taper = np.ones_like(k)
    nk = len(k)
    m = int(0.2 * nk)
    taper[-m:] = 0.5 * (1 + np.cos(np.linspace(0, np.pi, m)))
    h0 = vp ** 2 / (2 * k * (vp ** 2 - vs ** 2))
    r_arr = np.asarray(r_list, dtype=float)
    J = j0(np.outer(k, r_arr)) * (k * taper * dk)[:, None]       # (nk, nr)
    U = np.zeros((len(S), len(r_arr)), dtype=complex)
    for iw in np.where(keep)[0]:
        ka2 = (wc[iw] / vp) ** 2
        kb2 = (wc[iw] / vs) ** 2
        na = np.sqrt(k ** 2 - ka2)
        nb = np.sqrt(k ** 2 - kb2)
        na = np.where(na.real < 0, -na, na)
        nb = np.where(nb.real < 0, -nb, nb)
        R = (2 * k ** 2 - kb2) ** 2 - 4 * k ** 2 * na * nb
        U[iw] = (-kb2 * na / R - h0) @ J + vp ** 2 / (2 * (vp ** 2 - vs ** 2) * r_arr)
    u = np.fft.irfft(U * S[:, None], npad, axis=0)[:nt] * np.exp(eta * t)[:, None]
    out = (F / (2 * np.pi * mu) * u).T
    return np.array(out)


if __name__ == '__main__':
    # self-check: late-time static limit with a smoothed step
    vp, vs, rho = 3000., 3000. / np.sqrt(3.), 2000.
    t = np.arange(0, 3.0, 1e-3)
    step = 0.5 * (1 + np.tanh((t - 0.3) / 0.03))
    r = 600.
    u = lamb_uz([r], t, step, vp, vs, rho)[0]
    print('u(t=2.9 s) =', u[-100], '  Boussinesq =', 0.75 / (2 * np.pi * rho * vs ** 2 * r))
    print('arrivals: P %.3f  S %.3f  R %.3f s (+0.3 s)' % (r / vp, r / vs, r / (0.9194 * vs)))
    i = np.argmax(np.abs(u))
    print('peak at t = %.3f s' % t[i])
