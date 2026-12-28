#!/usr/bin/env python3
"""Density of the protons relative to the centre of mass with Woods-Saxon functions, without correlations (manual, Sec. "Center-of-mass motion" of the Woods-Saxon chapter
and the appendix "Density relative to the c.o.m."). numpy, scipy, sympy; the wave functions come from woods_saxon_cm_checks.py, nothing from the code of this repository.

The form factor <sum exp(i q.(r_i - R))> is a determinant of matrix elements of exp(i q.r) exp(i a.p), here in Cartesian oscillator functions (the code uses the angular momentum basis):
a = 0 gives the average over the momentum P_A of the nucleus, the integral over a the projection on P_A = 0. Checked are the oscillator (Gaussian factor for both), the radii of
woods_saxon_cm_checks.py, the Fourier transform of the Wigner distribution (exp(i a.p) with a along another direction than q), and the numbers of the table "Density of the protons", which are printed. About 45 s with two processes. Exits with status 1 if a check fails.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from math import pi, sqrt

import numpy as np

from woods_saxon_cm_checks import HBARC, QUANTA_DEFAULT, gauss, harmonic, mean_square, radial, woods_saxon

SIZE = 13                                                 # number of Cartesian functions for every direction
RADII = np.array([0., 1., 2., 3., 4.])                    # [fm]
# average over P_A and projection [fm^-3], and with the motion, divided by the projection
TABLE = {4: ((1.09, 1.06, 0.95, 0.82, 0.71), (0.75, 0.83, 1.10, 1.68, 3.12)), 12: ((1.00, 1.01, 1.01, 0.99, 0.95), (1.06, 0.97, 0.96, 1.04, 1.17))}
PHASE_SPACE = ((1.1, 0.8, 0.3), (2.5, 1.4, 0.7), (3., 0.5, -0.9))  # x [fm], y [fm^-1], cosine of the angle; values for protons and neutrons in test/test_wigner_at_rest.cpp
WIGNER = {4: ((0.6881662946, 0.6888814743), (0.2527543447, 0.2532296943), (0.4234065317, 0.4218619383)),
          12: ((0.4599796607, 0.4652034819), (0.0262832404, 0.0278886967), (0.2198158739, 0.2140612888))}
RADIUS = {4: (1.5994, 1.6520), 12: (2.3622, 2.3763)}


def oscillator(x):
    out = [np.exp(-x * x / 2) * pi**-0.25]
    for k in range(SIZE - 1):
        out.append(sqrt(2 / (k + 1)) * x * out[k] - (sqrt(k / (k + 1)) * out[k - 1] if k else 0))
    return np.array(out)


def cartesian(c, l, two_j):
    """The states of a shell with j = l + 1/2, [m_j][spin][nx, ny, nz]."""
    x, w = np.polynomial.hermite.hermgauss(40)
    f = oscillator(x) * w * np.exp(x * x)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    r = np.sqrt(X * X + Y * Y + Z * Z)
    wave, cosine, phi = sum(v * radial(n, l, r) for n, v in enumerate(c)), Z / r, np.arctan2(Y, X)
    states = []
    for two_m in range(-two_j, two_j + 1, 2):
        v = np.zeros((2, SIZE, SIZE, SIZE), complex)
        for spin, s in enumerate((1, -1)):
            m = (two_m - s) // 2
            if abs(m) <= l:
                v[spin] = np.einsum("xyz,ax,by,cz->abc", wave * harmonic(l, m, cosine, phi), f, f, f, optimize=True) * sqrt((l + 0.5 + s * two_m / 2) / (2 * l + 1))
        states.append(v)
    return states


def displaced(q, a):
    """<n|exp(iqx) exp(iap)|m> in one direction; exp(iap) shifts f(x) to f(x+a)."""
    x, w = gauss(80, -9 - a / 2, 9 - a / 2)
    return (oscillator(x) * w * np.exp(1j * q * x)) @ oscillator(x + a).T


def between(states, qx, qz, a):
    """<alpha|exp(iq.r) exp(i a p_z)|beta>, q in the xz plane."""
    t = np.einsum("bsxyz,ax->bsayz", states, displaced(qx, 0.), optimize=True)
    t = np.einsum("bsayz,cz->bsayc", t, displaced(qz, a), optimize=True)
    return np.einsum("asxyz,bsxyz->ab", np.conj(states), t, optimize=True)


def form_factor(occupied, A, q, shifts, cosines):
    """<sum over the protons of exp(iq.(r_i - R))> per proton."""
    total, norm = 0., 0.
    for a, wa in shifts:
        norm += wa * np.prod([np.linalg.det(between(s, 0., 0., a)) for s in occupied])
        for c, wc in cosines:
            qx, qz = q * sqrt(1 - c * c), q * c
            B = [between(s, -qx / A, -qz / A, a) for s in occupied]
            M = between(occupied[0], qx * (1 - 1 / A), qz * (1 - 1 / A), a)
            total += wa * wc * np.linalg.det(B[0]) * np.linalg.det(B[1]) * np.trace(np.linalg.solve(B[0], M)) / len(occupied[0])
    return np.real(total / norm)


def phase_space(occupied, A, x, y, c):
    """<sum over the nucleons of a species of exp(i(x.(p_i - P/A) + y.(r_i - R)))> per nucleon, protons and neutrons; c: cosine of the angle between x and y."""
    def weyl(states, f):                                  # exp(i(x.p + y.r)) = exp(iy.r) exp(ix.p) exp(ix.y/2), x along z
        return between(states, f * y * sqrt(1 - c * c), f * y * c, f * x) * np.exp(0.5j * f * f * x * y * c)
    B, M = [weyl(s, -1 / A) for s in occupied], [weyl(s, 1 - 1 / A) for s in occupied]
    det = np.linalg.det(B[0]) * np.linalg.det(B[1])
    return [np.real(det * np.trace(np.linalg.solve(b, m))) / len(b) for b, m in zip(B, M)]


def calculate(A):
    nu = 938 * (45 * A**(-1 / 3) - 25 * A**(-2 / 3)) / HBARC**2
    shells = [(0, 1, 2)] + ([(1, 3, 4)] if A == 12 else [])
    x, w = np.polynomial.legendre.leggauss(12)
    cosines = list(zip(x[6:], w[6:]))                     # even in the angle between q and a
    shifts = [(a, v * a * a) for a, v in zip(*gauss(16, 0, 8.5))]
    average, projection = ([(0., 1.)], [(1., 1.)]), (shifts, cosines)
    lines = []

    states = np.concatenate([cartesian([1.], l, tj) for l, tj, _ in shells])
    ok = True
    for q in (0.7, 2.1):
        exact = sum(N * (1 - q * q / 6 * l) for l, _, N in shells) / (A / 2) * np.exp(-q * q / 4 * (1 - 1 / A))
        ok = ok and all(abs(form_factor([states, states], A, q, *kind) - exact) < 1e-8 for kind in (average, projection))
    lines.append(("A = %d, oscillator: average and projection have the Gaussian factor" % A, ok))

    x, y = 1.7, 1.1                                       # Wigner distribution: Gaussian factor for every angle
    moving = [np.trace(between(states, y * sqrt(1 - c * c), y * c, x)) * np.exp(0.5j * x * y * c) / len(states) for c in (0.3, -0.8)]
    ok = all(abs(phase_space([states, states], A, x, y, c)[0] - m.real * np.exp((x * x + y * y) / (4 * A))) < 1e-9 for c, m in zip((0.3, -0.8), moving))
    lines.append(("A = %d, oscillator: Gaussian factor for the Wigner distribution" % A, ok))

    saxon = [[(woods_saxon(A, A // 2, proton, l, tj, nu, QUANTA_DEFAULT[A]), l, tj, N) for l, tj, N in shells] for proton in (True, False)]
    occupied = [np.concatenate([cartesian(c, l, tj) for c, l, tj, _ in s]) for s in saxon]
    q, wq = gauss(26, 0, 7.5)
    F = [np.array([form_factor(occupied, A, v, *kind) for v in q]) for kind in (average, projection)]
    r = RADII * sqrt(nu)
    rho = [np.sinc(np.outer(r, q) / pi) @ (wq * q * q * f) / (2 * pi**2) * nu**1.5 for f in F]
    moving = sum(N * sum(v * radial(n, l, r) for n, v in enumerate(c))**2 for c, l, _, N in saxon[0]) / (A / 2) / (4 * pi) * nu**1.5
    small = q[:5]**2
    radii = [sqrt(-6 * np.polyfit(small, f[:5], 4)[-2] / nu) for f in F]
    lines.append(("A = %d, Woods-Saxon: radii %.4f (average), %.4f fm (projection)" % ((A,) + tuple(radii)), max(abs(x - y) for x, y in zip(radii, RADIUS[A])) < 5e-4))
    row = lambda text, v, form: "  %-34s" % text + "".join(form % x for x in v)
    lines.append((row("r [fm]", RADII, "%9.1f"), None))
    lines.append((row("average over P_A [fm^-3]", rho[0], "%9.6f"), None))
    lines.append((row("average / projection", rho[0] / rho[1], "%9.3f"), None))
    lines.append((row("with the c.o.m. motion / projection", moving / rho[1], "%9.3f"), None))
    values = [phase_space(occupied, A, a * sqrt(nu), b / sqrt(nu), c) for a, b, c in PHASE_SPACE]
    lines.append(("A = %d, Woods-Saxon: Fourier transform of the Wigner distribution as in test_wigner_at_rest" % A, abs(np.array(values) - WIGNER[A]).max() < 1e-8))
    lines.append(("A = %d: as in the table of the manual" % A, abs(rho[0] / rho[1] - TABLE[A][0]).max() < 6e-3 and abs(moving / rho[1] - TABLE[A][1]).max() < 6e-3))
    return lines


if __name__ == "__main__":
    failed = 0
    with ProcessPoolExecutor(2) as pool:
        for lines in pool.map(calculate, (4, 12)):
            for text, ok in lines:
                print(text if ok is None else "%-80s %s" % (text, "ok" if ok else "FAILED"))
                failed += ok is not None and not ok
    print("%d checks failed" % failed)
    sys.exit(failed > 0)
