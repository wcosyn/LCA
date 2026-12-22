#!/usr/bin/env python3
"""Checks for the section 'One-body momentum distribution of closed-shell nuclei' (manual_reorg.tex, parts/new_onebody_closed.tex).

Needs numpy and scipy. Run: python3 onebody_checks.py   (exit status 1 if a check fails)
The correlation functions are test functions, not the fits of the code.
 1. w0 ... w3 = explicit sum over the Cartesian pair states, the relative part transformed numerically in three dimensions, the tensor operator
    as a 3 x 3 matrix in the spin states of S = 1 (random directions of kappa and K).
 2. mean field: folding of the pair distribution = closed form, 16O.
 3. 4He: folding formula with sinh(z)/z = angular integral.
"""
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.special import spherical_jn

nu = 0.35
failed = 0
I3 = np.eye(3)


def check(name, deviation, tolerance):
    global failed
    failed += not deviation < tolerance
    print("%s%s: %.1e" % ("ok      " if deviation < tolerance else "FAILED  ", name, deviation))


r = np.linspace(0, 14, 2801)
phi = (nu / np.pi)**.75 * np.exp(-nu * r * r / 2)
zeta = 2 * nu * r * r
scalar_f = 1 - .8 * np.exp(-1.5 * r * r) + .1 * r * r * np.exp(-r * r)
tensor_f = -.3 * r * r * np.exp(-1.1 * r * r)


def H(l, g, kappa):
    return np.sqrt(2 / np.pi) * simpson(r * r * g * spherical_jn(l, kappa * r), x=r)


def coefficients(kappa, even, f=scalar_f, tensor=False):
    if not tensor:
        if not even:
            s1 = H(1, np.sqrt(zeta) * f * phi, kappa)
            return s1**2, s1**2 / 2, 0, -s1**2 / 2
        s0, j0, j2 = H(0, f * phi, kappa), H(0, (zeta / 3 - 1) * f * phi, kappa), H(2, zeta * f * phi, kappa)
        return s0**2 + .75 * (s0 - j0)**2 + j2**2 / 6, s0 * (s0 / 2 + j0 / 2 + j2 / 6), s0**2 / 4, -s0 * j2 / 2
    g = tensor_f * phi
    if not even:
        h1, h3 = H(1, np.sqrt(zeta) * g, kappa), H(3, np.sqrt(zeta) * g, kappa)
        Y, X = 2 / 3 * (2 / 5 * h1**2 + 3 / 5 * h3**2), 2 / 3 * (2 / 5 * h1 - 3 / 5 * h3)**2
        return 36 * Y, 9 * (Y + X), 0, 9 * (Y - 3 * X)
    U, V = H(2, g, kappa), H(2, (zeta / 3 - 1) * g, kappa)
    G = {l: H(l, zeta * g, kappa) for l in (0, 2, 4)}
    B = G[0] / 5 - 2 / 7 * G[2] + 18 / 35 * G[4]
    return (36 * (2 / 3 * U**2 + (U - V)**2 / 2 + (G[0]**2 / 5 + 2 / 7 * G[2]**2 + 18 / 35 * G[4]**2) / 9), 36 * U * (U / 3 + V / 3 + B / 9),
            6 * U**2, -12 * U * B)


def bracket(w, t, cos2):
    return w[0] + w[1] * t + w[2] * t * t + w[3] * t * cos2


# 1: three-dimensional grid (the integrand is a Gaussian times smooth functions: the rectangle rule converges fast)
n, box = 104, 12.5
axis = (np.arange(n) - (n - 1) / 2) * 2 * box / n
x = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), -1).reshape(-1, 3)
x = x[(x**2).sum(1) < box**2]
rad = np.sqrt((x**2).sum(1))
volume = (2 * box / n)**3 / (2 * np.pi)**1.5
phi3 = (nu / np.pi)**.75 * np.exp(-nu * rad**2 / 2)
Sx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / np.sqrt(2)
Sy = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / np.sqrt(2)
spin = np.array([Sx, Sy, np.diag([1, 0, -1])])
Sr = np.einsum("pa,aij->pij", x / rad[:, None], spin)
S12 = 6 * Sr @ Sr - 4 * np.eye(3)                 # 2 [3 (S.r)^2 - S^2] for S = 1
scalar = 1 - .8 * np.exp(-1.5 * rad**2) + .1 * rad**2 * np.exp(-rad**2)  # -> 1 at large r: phi alone must be negligible at the edge of the box
operators = {False: scalar[:, None, None], True: (-.3 * rad**2 * np.exp(-1.1 * rad**2))[:, None, None] * S12}
rng = np.random.default_rng(3)
worst = {}
for _ in range(4):
    kappa, K = rng.normal(0, .9, 3), rng.normal(0, .6, 3)
    wave = np.exp(-1j * x @ kappa) * volume * phi3
    P1 = -1j * np.sqrt(2 / nu) * K                # A_i |0>, without the Gaussian
    P2 = -(2 * np.outer(K, K) / nu - I3)          # A_i A_j |0>
    size, t = np.linalg.norm(kappa), 2 * K @ K / nu
    cos2 = (K @ kappa)**2 / (K @ K) / (kappa @ kappa)
    for tensor in (False, True):
        O = operators[tensor]
        R0 = np.einsum("p,pst->st", wave, O)      # transforms of operator x |0>, a_i |0>, a_i a_j |0>
        R1 = np.sqrt(2 * nu) * np.einsum("p,pi,pst->ist", wave, x, O)
        R2 = 2 * nu * np.einsum("p,pi,pj,pst->ijst", wave, x, x, O) - np.einsum("ij,st->ijst", I3, R0)
        square = lambda a: (abs(a)**2).sum()
        even = square(R0) + square(np.einsum("i,st->ist", P1, R0)) + square((np.einsum("ij,st->ijst", P2, R0) - R2) / 2)
        odd = square(R1) + square((np.einsum("ist,j->ijst", R1, P1) - np.einsum("i,jst->ijst", P1, R1)) / 2)
        for name, value, parity in (("even", even, True), ("odd", odd, False)):
            formula = bracket(coefficients(size, parity, tensor=tensor), t, cos2)
            key = ("tensor, " if tensor else "scalar, ") + name + " l"
            worst[key] = max(worst.get(key, 0), abs(value / formula - 1))
for key, value in worst.items():
    check("coefficients w, " + key, value, 1e-9)

# 2 and 3
kap = np.linspace(0, 9, 361)
u, wu = np.polynomial.legendre.leggauss(40)


def fold(w, p):
    k = kap[:, None]
    K2 = 2 * p * p + k**2 - 2 * np.sqrt(2) * p * k * u
    tcos2 = 2 * (np.sqrt(2) * p * u - k)**2 / nu
    t = 2 * K2 / nu
    a = [np.broadcast_to(v, kap.shape)[:, None] for v in w]
    inner = (np.exp(-K2 / nu) * (a[0] + a[1] * t + a[2] * t * t + a[3] * tcos2)) @ wu
    return 4 * np.pi * 2 * 2**1.5 * (np.pi * nu)**-1.5 * simpson(2 * np.pi * kap**2 * inner, x=kap)


one = np.ones_like(r)
W = {even: np.array([coefficients(k, even, one) for k in kap]).T for even in (True, False)}
closed = lambda p: 16 / np.sqrt(np.pi) / nu**1.5 * np.exp(-p * p / nu) * (1 + 2 * p * p / nu)
check("mean field of 16O", max(abs((6 * fold(W[True], p) + 10 * fold(W[False], p)) / 15 / closed(p) - 1) for p in (0., .4, .9, 1.5)), 1e-6)

delta = np.array([6 * (H(0, scalar_f * phi, k)**2 - H(0, phi, k)**2) + 9 * 24 * H(2, tensor_f * phi, k)**2 for k in kap])
var = nu / 4


def folding_formula(p):
    z = p * kap / np.sqrt(2) / var
    ratio = np.where(z > 1e-9, np.sinh(np.minimum(z, 600)) / np.maximum(z, 1e-9), 1)
    return 2 * simpson(kap**2 * 4 * np.pi * delta * 4 * np.pi * (2 * np.pi * var)**-1.5 * np.exp(-(p * p + kap**2 / 2) / 2 / var) * ratio, x=kap)


check("folding formula of 4He", max(abs(folding_formula(p) / fold((delta, 0, 0, 0), p) - 1) for p in (.01, .5, 1.2, 2.5)), 1e-6)
sys.exit(failed > 0)
