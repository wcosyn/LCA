#!/usr/bin/env python3
"""Shells of a nucleus with Woods-Saxon functions without the motion of the centre of mass (manual, appendix "Woods-Saxon functions at rest"). numpy, scipy and sympy, nothing from the code of this repository.

The momentum kappa = p - P/A of a nucleon and its distance rho = r - R(A-1) from the centre of mass of the others are conjugate. The expectation value of the sum over the protons of
exp(i (x.kappa + y.rho)) is one of products of one-body operators, a determinant, and determines the complete density matrix <kappa'|rho|kappa>. It is projected on oscillator functions with angular
momentum l. Checked are
(1) the oscillator: numbers of protons in the shells N_0p A/(A-1) and N_0s - N_0p/(A-1), the only non-zero eigenvalues;
(2) Woods-Saxon functions: the eigenvalues, and the momentum distributions of l = 0 and 1 against the approximation of the code: the Woods-Saxon functions at the momentum p/sqrt(1-1/A) with the numbers of the
    oscillator, times the factor that gives the exact sum. The exact values are printed for test_spectral_parts.
12C by default, `woods_saxon_spectral_checks.py 16` for 16O; half a minute with 6 processes. Exits with status 1 if a check fails.
"""
import os
import sys
from math import pi, sqrt
from multiprocessing import Pool

os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from scipy.special import eval_genlaguerre, eval_hermite, gammaln

from woods_saxon_cm_checks import HBARC, gauss, harmonic, radial, woods_saxon

QUANTA = 11
K = QUANTA + 1
SHELLS = {12: [(0, 1, 2), (1, 3, 4)], 16: [(0, 1, 2), (1, 3, 4), (1, 1, 2)]}      # l, 2j, protons
NUMBER = [(l, (QUANTA - l) // 2 + 1) for l in range(3)]                          # functions per l


def cartesian():
    """The oscillator functions |n l m> as sums over products of functions of x, y and z, [n, l, m] -> [nx, ny, nz]."""
    g, w = np.polynomial.hermite.hermgauss(24)
    one = np.array([eval_hermite(n, g) * np.exp(-0.5 * (n * np.log(2.) + gammaln(n + 1))) / pi**0.25 for n in range(K)])
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    R = np.sqrt(X * X + Y * Y + Z * Z)
    result = {}
    for l, size in NUMBER:
        for m in range(-l, l + 1):
            angle = harmonic(l, m, Z / R, np.arctan2(Y, X)) * w[:, None, None] * w[None, :, None] * w[None, None, :]
            for n in range(size):
                f = np.exp(0.5 * (np.log(2) + gammaln(n + 1) - gammaln(n + l + 1.5))) * R**l * eval_genlaguerre(n, l + 0.5, R * R) * angle
                result[n, l, m] = np.einsum("ijk,ai,bj,ck->abc", f, one, one, one, optimize=True)
    return result


BASIS = cartesian()
VECTORS = {l: np.array([[BASIS[n, l, m] for m in range(-l, l + 1)] for n in range(size)]) for l, size in NUMBER}
_a = np.diag(np.sqrt(np.arange(1, 60)), 1)
EIGENVALUES, _vectors = np.linalg.eigh((_a + _a.T) / sqrt(2))       # of r; more functions than needed
EIGENVECTORS = _vectors[:K]
STEPS = np.arange(K)[:, None] - np.arange(K)[None, :]


def occupied(A, functions):
    """The occupied states [state][spin][nx, ny, nz]."""
    result = []
    for (l, two_j, _), c in zip(SHELLS[A], functions):
        for two_m in range(-two_j, two_j + 1, 2):
            v = np.zeros((2, K, K, K), complex)
            for s, sign in enumerate((1, -1)):
                m = (two_m - sign) // 2
                if abs(m) <= l:
                    x = sqrt((l + 0.5 + sign * two_m / 2) / (2 * l + 1)) if two_j > 2 * l else -sign * sqrt((l + 0.5 - sign * two_m / 2) / (2 * l + 1))
                    v[s] = x * sum(y * BASIS[n, l, m] for n, y in enumerate(c))
            result.append(v)
    return np.array(result)


def displacement(x, y):
    """exp(i(x p + y r)) in one dimension: x p + y r is sqrt(x^2+y^2) r, rotated in phase space."""
    return np.exp(1j * np.arctan2(x, y) * STEPS) * ((EIGENVECTORS * np.exp(1j * np.hypot(x, y) * EIGENVALUES)) @ EIGENVECTORS.T)


def point(argument):
    """Contribution of one (x, y, angle) to the density matrices for l = 0, 1, 2; x along the z axis."""
    A, species, x, y, c = argument
    s = sqrt(1 - c * c)

    def apply(v, fx, fy):
        return np.einsum("...abc,ia,kc->...ibk", v, displacement(0, fy * y * s), displacement(fx * x, fy * y * c), optimize=True)

    def between(o, v):
        return np.einsum("istuv,jstuv->ij", o.conj(), v)

    B = [between(o, apply(o, -1 / A, -1 / (A - 1))) for o in species]
    value = np.linalg.det(B[0]) * np.linalg.det(B[1]) * np.trace(np.linalg.solve(B[0], between(species[0], apply(species[0], 1 - 1 / A, 1.))))
    return [np.conj(np.einsum("nmabc,kmabc->nk", VECTORS[l].conj(), apply(VECTORS[l], 1., 1.), optimize=True)) * value for l, _ in NUMBER]


def density_matrices(A, species, nodes, angles, limit):
    r, w = gauss(nodes, 0, limit)
    c, wc = np.polynomial.legendre.leggauss(angles)
    c, wc = c[c > 0], 2 * wc[c > 0]                      # even in the angle
    points = [(A, species, x, y, z) for x in r for y in r for z in c]
    weights = [wx * x * x * wy * y * y * wz / pi for x, wx in zip(r, w) for y, wy in zip(r, w) for wz in wc]      # 8 pi^2/(2 pi)^3
    with Pool(min(6, os.cpu_count())) as pool:
        parts = pool.map(point, points, chunksize=40)
    return [np.real(sum(a * part[i] for a, part in zip(weights, parts))) for i in range(3)]


def main():
    A, failed = int(sys.argv[1]) if len(sys.argv) > 1 else 12, 0

    def check(text, ok):
        nonlocal failed
        failed += not ok
        print("%-100s %s" % (text, "ok" if ok else "FAILED"))

    nu = 938 * (45 * A**(-1 / 3) - 25 * A**(-2 / 3)) / HBARC**2
    shells = SHELLS[A]
    protons_p = sum(N for l, _, N in shells if l == 1)
    expected = (2 - protons_p / (A - 1), protons_p * A / (A - 1))
    oscillator = [[np.array([1.])] * len(shells)] * 2
    rho = density_matrices(A, [occupied(A, f) for f in oscillator], 14, 8, 9.)
    for l in (0, 1):
        value = np.linalg.eigvalsh(rho[l])[-1]
        check("oscillator, l = %d: %.4f protons, expected %.4f" % (l, value, expected[l]), abs(value - expected[l]) < 1e-3)

    saxon = [[woods_saxon(A, A // 2, proton, l, two_j, nu, QUANTA) for l, two_j, _ in shells] for proton in (True, False)]
    rho = density_matrices(A, [occupied(A, f) for f in saxon], 21, 12, 10.5)
    for l in (0, 1, 2):
        values = np.linalg.eigvalsh(rho[l])[::-1]
        print("Woods-Saxon, l = %d: largest eigenvalues %.4f %.4f %.4f, sum %.4f" % ((l,) + tuple(values[:3]) + (values.sum(),)))
        if l < 2:
            check("    the number of the oscillator, %.4f, to 0.3%%" % expected[l], abs(values[0] / expected[l] - 1) < 3e-3)
    p = np.arange(1, 8) * 0.25
    x, stretch = p / sqrt(nu), 1 / sqrt(1 - 1 / A)

    def functions(l, x, size):
        return np.array([(-1)**n * radial(n, l, x) for n in range(size)])

    exact, code = [], [0., 0.]
    for l, size in NUMBER:
        f = functions(l, x, size)
        exact.append(np.einsum("np,nk,kp->p", f, rho[l], f) / nu**1.5)
    for (l, _, N), c in zip(shells, saxon[0]):
        number = N * A / (A - 1) if l == 1 else expected[0]
        code[l] = code[l] + number * (c @ functions(l, x * stretch, len(c)))**2 * stretch**3 / nu**1.5
    factor = sum(exact) / sum(code)
    print("p [fm^-1]            " + "".join("%10.2f" % v for v in p))
    print("scaling factor       " + "".join("%10.4f" % v for v in factor))
    for l in (0, 1):
        print("n(p) exact, l = %d    " % l + "".join("%10.3e" % v for v in exact[l]))
        ratio = code[l] * factor / exact[l]
        print("code / exact         " + "".join("%10.4f" % v for v in ratio))
        check("    within 6% up to 1.5 fm^-1", abs(ratio[:6] - 1).max() < 0.06)
    print("%d checks failed" % failed)
    sys.exit(failed > 0)


if __name__ == "__main__":
    main()
