#!/usr/bin/env python3
"""Motion of the centre of mass with Woods-Saxon functions: radii, kinetic energy, n(p) and np pairs at rest without correlations (manual, Sec. "Center-of-mass motion" of the Woods-Saxon chapter and the appendix
"Radii and kinetic energy without the c.o.m. motion"). numpy, scipy and sympy (3j symbols), nothing from the code of this repository.

The occupied states of 4He and 12C are vectors in a basis of oscillator functions with spin, the operators are matrices. Checked are
(1) the exchange term with the 3j symbol against the sum over the projections, and the average over partially filled shells,
(2) the value 3/(2A) for the oscillator, for the average over all momenta P_A of the nucleus and for the projection on P_A = 0,
(3) the closed formula against the matrices for Woods-Saxon functions,
(4) the numbers of the table "Root-mean-square radius and kinetic energy per proton", which are printed: with the c.o.m. motion, average over P_A, projection on P_A = 0,
(5) the numbers of the table "IPM distributions with Woods-Saxon functions, divided by the exact projection": n(p) of the protons and np pairs with P = 0, with the c.o.m. motion and
    with the correction by the ratio of the oscillator with the same radius; for n(p) also the average over P_A, which is what `obmd` gives (its values are printed for test_density_at_rest).
A few seconds. Exits with status 1 if a check fails.
"""
import sys
from itertools import combinations
from math import pi, sqrt

import numpy as np
from scipy.special import eval_genlaguerre, gammaln
from sympy.physics.wigner import wigner_3j
from sympy import Rational

HBARC, M_P, M_N, HB2M = 197.327, 938.272, 939.566, 20.7498
QUANTA_DEFAULT = {4: 10, 12: 11}                          # those of the code for these nuclei
failed = 0


def check(text, ok):
    global failed
    failed += not ok
    print("%-100s %s" % (text, "ok" if ok else "FAILED"))


def gauss(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return (b - a) / 2 * x + (a + b) / 2, (b - a) / 2 * w


def radial(n, l, x):
    """Oscillator function for nu = 1, positive at the origin."""
    return np.exp(0.5 * (np.log(2) + gammaln(n + 1) - gammaln(n + l + 1.5)) - x * x / 2) * x**l * eval_genlaguerre(n, l + 0.5, x * x)


# Woods-Saxon functions ---------------------------------------------------------------------------------------------------------------------------------------

def woods_saxon(A, Z, proton, l, two_j, nu, quanta):
    """Lowest eigenvector in the oscillator functions with 2n+l <= quanta (parameters of Schwierz et al., as in the appendix "Woods-Saxon potential")."""
    N = A - Z
    assert N == Z
    size, a = A**(1 / 3), 0.662
    R, Rso = 1.26 * size, 1.16 * size
    mu = 1 / (1 / (M_P if proton else M_N) + 1 / ((A - 1) * 931.494))
    V0, Vso = 52.06 * (1 + 0.639 * 3 / A), 0.5 * 24.1 * 52.06 * (HBARC / mu)**2
    ls = 0.5 * (two_j * (two_j + 2) / 4 - l * (l + 1) - 0.75)
    r, w = (np.concatenate(v) for v in zip(gauss(200, 0, R), gauss(300, R, R + 14 / sqrt(nu))))
    V = -V0 / (1 + np.exp((r - R) / a)) - Vso * ls / (2 + 2 * np.cosh((r - Rso) / a)) / (r * a)
    if proton:
        V = V + (Z - 1) * HBARC / 137.036 * np.where(r > R, 1 / r, (3 * R * R - r * r) / (2 * R**3))
    n = np.arange((quanta - l) // 2 + 1)
    f = np.array([radial(i, l, sqrt(nu) * r) for i in n]) * nu**0.75
    H = (f * w * r * r * V) @ f.T
    kin = np.diag(2 * n + l + 1.5) + sum(np.diag(np.sqrt(n[1:] * (n[1:] + l + 0.5)), k) for k in (-1, 1))
    c = np.linalg.eigh(H + HBARC**2 / (2 * mu) * nu * kin)[1][:, 0]
    return c * np.sign(c[0])


# Closed formula ----------------------------------------------------------------------------------------------------------------------------------------------

def mean_square(c, l, sign):
    """nu <r^2> (sign = -1) or <p^2>/nu (sign = 1)."""
    n = np.arange(len(c))
    return (c * c * (2 * n + l + 1.5)).sum() + 2 * sign * (c[1:] * c[:-1] * np.sqrt(n[1:] * (n[1:] + l + 0.5))).sum()


def dipole(c, l, d, sign):
    """Radial matrix element between l and l+1."""
    return sum(x * (d[n] * sqrt(n + l + 1.5) if n < len(d) else 0) + sign * x * (d[n - 1] * sqrt(n) if 0 < n <= len(d) else 0) for n, x in enumerate(c))


def three_j(two_ja, two_jb):
    return float(wigner_3j(Rational(two_ja, 2), 1, Rational(two_jb, 2), Rational(1, 2), 0, -Rational(1, 2)))


def species(shells, sign):
    """X = <(sum r)^2> of one species; shells: list of (coefficients, l, 2j, number of nucleons)."""
    X = sum(N * mean_square(c, l, sign) for c, l, _, N in shells)
    for a, b in combinations(shells, 2):
        if abs(a[1] - b[1]) == 1:
            lo, hi = sorted((a, b), key=lambda s: s[1])
            X -= 2 * a[3] * b[3] * dipole(lo[0], lo[1], hi[0], sign)**2 * three_j(a[2], b[2])**2
    return X


def average(protons, neutrons, sign):
    """Mean squares relative to the centre of mass for protons and neutrons, averaged over P_A."""
    X = [species(s, sign) for s in (protons, neutrons)]
    number = [sum(s[3] for s in shells) for shells in (protons, neutrons)]
    A = sum(number)
    return np.array([sum(N * mean_square(c, l, sign) for c, l, _, N in shells) / n - 2 * x / n / A + sum(X) / A**2 for shells, n, x in zip((protons, neutrons), number, X)])


# Matrices ----------------------------------------------------------------------------------------------------------------------------------------------------

def harmonic(l, m, c, phi):
    """Y_lm for l <= 2, Condon-Shortley phase."""
    s = np.sqrt(1 - c * c)
    f = {(0, 0): 0 * c + sqrt(1 / (4 * pi)), (1, 0): sqrt(3 / (4 * pi)) * c, (1, 1): -sqrt(3 / (8 * pi)) * s, (2, 0): sqrt(5 / (16 * pi)) * (3 * c * c - 1),
         (2, 1): -sqrt(15 / (8 * pi)) * s * c, (2, 2): sqrt(15 / (32 * pi)) * s * s}[l, abs(m)]
    return (f if m >= 0 else (-1)**m * f) * np.exp(1j * m * phi)


class Matrices:
    """r, p, r^2, p^2 and exp(i a p_z) for nu = 1 between oscillator functions with l <= 2 and n < size."""
    LM = [(l, m) for l in range(3) for m in range(-l, l + 1)]

    def __init__(self, size):
        self.size = size
        self.index = {(n, l, m): i * size + n for i, (l, m) in enumerate(self.LM) for n in range(size)}
        c, wc = np.polynomial.legendre.leggauss(12)
        phi = np.arange(12) * pi / 6
        C, PHI, W = c[:, None] + 0 * phi, 0 * c[:, None] + phi, wc[:, None] * pi / 6
        direction = [np.sqrt(1 - C * C) * np.cos(PHI), np.sqrt(1 - C * C) * np.sin(PHI), C]
        nb = len(self.index)
        self.r = np.zeros((3, nb, nb), complex)
        self.r2, self.p2 = np.zeros((nb, nb)), np.zeros((nb, nb))
        for (n, l, m), i in self.index.items():
            self.r2[i, i] = self.p2[i, i] = 2 * n + l + 1.5
            if n + 1 < size:
                j, v = self.index[n + 1, l, m], sqrt((n + 1) * (n + l + 1.5))
                self.r2[i, j] = self.r2[j, i] = -v
                self.p2[i, j] = self.p2[j, i] = v
            for k, q in self.LM:
                if abs(k - l) != 1:
                    continue
                for d in range(3):
                    angle = (np.conj(harmonic(k, q, C, PHI)) * direction[d] * harmonic(l, m, C, PHI) * W).sum()
                    for nn, v in ([(n, sqrt(n + l + 1.5)), (n - 1, -sqrt(n))] if k > l else [(n, sqrt(n + l + 0.5)), (n + 1, -sqrt(n + 1))]):
                        if 0 <= nn < size:
                            self.r[d][self.index[nn, k, q], i] += angle * v
        self.p = np.array([0.5j * (self.p2 @ x - x @ self.p2) for x in self.r])   # p = i[p^2/2, r]
        self.q, self.wq = gauss(200, 0, 11)
        self.c, self.wc = np.polynomial.legendre.leggauss(80)
        self.f = np.array([[(-1)**n * radial(n, l, self.q) for n in range(size)] for l in range(3)])

    def shift(self, a):
        E = np.zeros(self.r2.shape, complex)
        phase = np.exp(1j * a * np.outer(self.q, self.c))
        for i, (l, m) in enumerate(self.LM):
            for j, (k, q) in enumerate(self.LM):
                if m == q:
                    angle = 2 * pi * (1j)**l * (-1j)**k * phase @ (np.real(harmonic(l, m, self.c, 0.) * harmonic(k, q, self.c, 0.)) * self.wc)
                    E[i * self.size:(i + 1) * self.size, j * self.size:(j + 1) * self.size] = (self.f[l] * (self.wq * self.q**2 * angle)) @ self.f[k].T
        return E

    def states(self, c, l, two_j):
        """The states m_j = -j ... j of a shell with j = l + 1/2, [m_j][spin][orbital]."""
        result = []
        for two_m in range(-two_j, two_j + 1, 2):
            v = np.zeros((2, len(self.index)))
            for spin, s in enumerate((1, -1)):
                m = (two_m - s) // 2
                if abs(m) <= l:
                    for n, x in enumerate(c):
                        v[spin, self.index[n, l, m]] = x * sqrt((l + 0.5 + s * two_m / 2) / (2 * l + 1))
            result.append(v)
        return result


def bracket(states, O):
    return sum(np.conj(states[:, s]) @ O @ states[:, s].T for s in (0, 1))


def kernel(m, occupied, a):
    """Overlap <Phi|exp(i a P_z)|Phi> and the means of (r-R)^2 and (p-P/A)^2 per proton and neutron between the two determinants (Wick's theorem)."""
    E = m.shift(a) if a else np.eye(len(m.index))
    A = sum(map(len, occupied))
    D, one, first, square = 1., [], [], []
    for states in occupied:
        overlap = bracket(states, E)
        inverse = np.linalg.inv(overlap)
        D = D * np.linalg.det(overlap)
        for v, v2 in ((m.r, m.r2), (m.p, m.p2)):
            G = [inverse @ bracket(states, x @ E) for x in v]
            single = np.trace(inverse @ bracket(states, v2 @ E))
            one.append(single)
            first.append(np.array([np.trace(g) for g in G]))
            square.append(single + sum(np.trace(g)**2 - np.trace(g @ g) for g in G))
    result = []
    for o in (0, 1):                                      # r, p
        mixed = first[o] @ first[2 + o]
        total = square[o] + square[2 + o] + 2 * mixed
        result += [one[2 * t + o] / len(occupied[t]) - 2 * (square[2 * t + o] + mixed) / len(occupied[t]) / A + total / A**2 for t in (0, 1)]
    return D, np.array(result)


def projection(m, occupied):
    """The means in the part of the determinant with P_A = 0: integral over the displacement a."""
    norm, total = 0., 0.
    for a, w in zip(*gauss(40, 0, 11)):
        D, x = kernel(m, occupied, a)
        norm, total = norm + w * a * a * D, total + w * a * a * D * x
    return np.real(total / norm)


def momentum_densities(m, occupied, p):
    """Dimensionless n(p) of the protons and np pairs with momenta p and -p, averaged over the direction: with the c.o.m. motion and projected on P_A = 0. [distribution][with, projected][p]"""
    c, w = np.polynomial.legendre.leggauss(40)
    basis = np.zeros((len(m.index), len(p), len(c)), complex)
    for (n, l, mm), i in m.index.items():
        basis[i] = (-1)**n * (-1j)**l * np.outer(radial(n, l, p), np.real(harmonic(l, mm, c, 0.)))
    waves = [np.einsum("asi,ipc->aspc", states, basis) for states in occupied]

    def between(a):
        """The densities of protons and neutrons between the determinant and the one shifted by a, for the momentum p, and the overlap."""
        E = m.shift(a) if a else np.eye(len(m.index))
        overlaps = [bracket(states, E) for states in occupied]
        phase = np.exp(1j * a * np.outer(p, c))
        densities = [np.einsum("aspc,ba,bspc->pc", np.conj(f), np.linalg.inv(o), f) * phase for f, o in zip(waves, overlaps)]
        # the neutron has the opposite momentum: c -> -c, the nodes are symmetric
        return np.array([densities[0] @ w, (densities[0] * densities[1][:, ::-1]) @ w]) / 2, np.prod([np.linalg.det(o) for o in overlaps])

    norm, total = 0., 0.
    for a, wa in zip(*gauss(60, 0, 16)):
        x, D = between(a)
        norm, total = norm + wa * a * a * D, total + wa * a * a * D * x
    moving, projected = np.real(between(0.)[0]), np.real(total / norm)
    return np.stack([moving, projected], axis=1)


def momentum_average(m, occupied, p, A):
    """Dimensionless n(p) of the protons relative to the centre of mass, p - P_A/A, averaged over P_A: Fourier transform of <sum over the protons of exp(i x.(p_i - P_A/A))>."""
    x, w = gauss(160, 0, 24)
    F = []
    for a in x:
        E = m.shift(-a / A)
        overlaps = [bracket(states, E) for states in occupied]
        F.append(np.real(np.prod([np.linalg.det(o) for o in overlaps]) * np.trace(np.linalg.inv(overlaps[0]) @ bracket(occupied[0], m.shift(a * (1 - 1 / A))))))
    return np.array([(w * x * x * np.sinc(q * x / pi) * F).sum() / (2 * pi * pi) for q in p])


def main():
    # (1) ---------------------------------------------------------------------------------------------------------------------------------------------------------
    m = Matrices(4)
    one = [np.array([1.]), np.array([0., 1.]), np.array([0.6, 0.8])]
    for la, lb in ((0, 1), (1, 2)):
        for ca, cb in ((one[0], one[1]), (one[2], one[0]), (one[1], one[2])):
            a, b = (m.states(c, l, 2 * l + 1) for c, l in ((ca, la), (cb, lb)))
            both = np.array(a + b)
            ok = True
            for v, sign in ((m.r, -1), (m.p, 1)):
                total = sum((abs(bracket(both, x)[:len(a), len(a):])**2).sum() for x in v)
                ok = ok and abs(total - len(a) * len(b) * three_j(2 * la + 1, 2 * lb + 1)**2 * dipole(ca, la, cb, sign)**2) < 1e-12
            check("exchange term, l = %d and %d, %d and %d functions" % (la, lb, len(ca), len(cb)), ok)
    # 0s1/2 full, 2 of the 4 states of 0p3/2: average over the 6 choices
    s, p = m.states(one[0], 0, 1), m.states(one[0], 1, 3)
    values = []
    for choice in combinations(p, 2):
        states = np.array(s + list(choice))
        G = [bracket(states, x) for x in m.r]
        values.append(np.real(np.trace(bracket(states, m.r2)) + sum(np.trace(g)**2 - np.trace(g @ g) for g in G)))
    check("partially filled 0p3/2 shell, average over the occupied projections", abs(np.mean(values) - species([(one[0], 0, 1, 2), (one[0], 1, 3, 2)], -1)) < 1e-12)

    # (2) - (5) ---------------------------------------------------------------------------------------------------------------------------------------------------
    TABLE = {4: ((1.848, 14.00), (1.599, 10.51), (1.652, 9.76)), 12: ((2.436, 16.61), (2.362, 15.68), (2.376, 15.47))}
    AVERAGE = {4: (0.88, 1.30), 12: (0.97, 1.04)}         # n(p) averaged over P_A, divided by the projection
    # smallest and largest ratio to the projection: n(p) for p <= 1.5 fm^-1, np pairs for k <= 2 fm^-1
    RATIOS = {4: (((0.64, 3.7), (0.33, 0.33)), ((0.98, 1.05), (0.94, 0.94))), 12: (((0.93, 1.33), (0.77, 1.14)), ((0.98, 1.00), (0.97, 1.01)))}
    for A, name in ((4, "4He"), (12, "12C")):
        nu = 938 * (45 * A**(-1 / 3) - 25 * A**(-2 / 3)) / HBARC**2
        shells = [(0, 1, 2)] + ([(1, 3, 4)] if A == 12 else [])
        unit = np.array([1 / nu, 1 / nu, HB2M * nu, HB2M * nu])
        oscillator = [[(np.array([1.]), l, tj, N) for l, tj, N in shells]] * 2
        saxon = [[(woods_saxon(A, A // 2, proton, l, tj, nu, QUANTA_DEFAULT[A]), l, tj, N) for l, tj, N in shells] for proton in (True, False)]
        for text, mean_field in (("oscillator", oscillator), ("Woods-Saxon", saxon)):
            m = Matrices(max(len(s[0]) for s in mean_field[0]) + 1)
            occupied = [np.array(sum((m.states(c, l, tj) for c, l, tj, _ in s), [])) for s in mean_field]
            moving = np.array([sum(N * mean_square(c, l, sign) for c, l, _, N in s) / (A / 2) for sign in (-1, 1) for s in mean_field])
            formula = np.concatenate([average(*mean_field, sign) for sign in (-1, 1)])
            projected = projection(m, occupied)
            check("%s, %s: formula and matrices agree" % (name, text), abs(kernel(m, occupied, 0.)[1] - formula).max() < 1e-10)
            if text == "oscillator":
                check("%s, oscillator: the c.o.m. motion is 3/(2A) for the average and for the projection" % name, max(abs(moving - x - 1.5 / A).max() for x in (formula, projected)) < 1e-9)
                continue
            print("\n%s, IPM with Woods-Saxon functions    r_p [fm]   r_n [fm]  T_p [MeV]  T_n [MeV]" % name)
            for row, x, reference in zip(("c.o.m. motion included", "c.o.m. removed, average over P", "c.o.m. removed, projection P = 0"), (moving, formula, projected), TABLE[A]):
                v = x * unit
                v[:2] = np.sqrt(v[:2])
                print("  %-34s %9.4f  %9.4f  %9.3f  %9.3f" % ((row,) + tuple(v)))
                check("  protons as in the table of the manual", abs(v[0] - reference[0]) < 6e-4 and abs(v[2] - reference[1]) < 6e-3)
            # nu of the reference from the mean square radius of all nucleons
        reference = nu * sum(N * (l + 1.5) for l, _, N in shells) / (A / 2) / moving[:2].mean()
        p = np.arange(9) * 0.25                               # [fm^-1]
        m = Matrices(max(len(s[0]) for s in saxon[0]) + 1)
        occupied = [np.array(sum((m.states(c, l, tj) for c, l, tj, _ in s), [])) for s in saxon]
        x = momentum_densities(m, occupied, p / sqrt(nu))
        average_ws = momentum_average(m, occupied, p / sqrt(nu), A)
        m = Matrices(2)
        occupied = [np.array(sum((m.states(c, l, tj) for c, l, tj, _ in s), [])) for s in oscillator]
        h = momentum_densities(m, occupied, p / sqrt(reference))
        check("  oscillator: n(p) averaged over P_A and projected agree", abs(momentum_average(m, occupied, p / sqrt(reference), A) / h[0, 1] - 1).max() < 1e-5)
        if A == 4:                                            # only the 0s shell
            check("  oscillator: projected n(p) is the Gaussian with nu (1-1/A)", abs(h[0, 1] / (h[0, 0] * np.exp(-p * p / reference / (A - 1)) * (1 - 1 / A)**-1.5) - 1).max() < 1e-9)
        print("  divided by the projection:         %s fm^-1" % "".join("%7.2f" % v for v in p))
        ratio = average_ws / x[0, 1]
        print("  %-24s %-8s  %s" % ("average over P_A", "n(p)", "".join("%7.3f" % v for v in ratio)))
        check("  range as in the table of the manual", abs(ratio[:7].min() - AVERAGE[A][0]) < 6e-3 and abs(ratio[:7].max() - AVERAGE[A][1]) < 6e-3)
        print("  n(p) per proton averaged over P_A, int p^2 n dp = 1, p = 0, 1, 2 fm^-1: " + " ".join("%.8f" % v for v in average_ws[::4] / nu**1.5 * 4 * pi / (A / 2)))
        for row, reference_row in zip(("with the c.o.m. motion", "ratio of the oscillator"), RATIOS[A]):
            for i, (text, last) in enumerate((("n(p)", 7), ("np, P=0", 9))):
                ratio = x[i, 0] / x[i, 1] * (h[i, 1] / h[i, 0] if row.startswith("ratio") else 1.)
                print("  %-24s %-8s  %s" % (row, text, "".join("%7.3f" % v for v in ratio)))
                low, high = ratio[:last].min(), ratio[:last].max()
                check("  range as in the table of the manual", abs(low - reference_row[i][0]) < 6e-3 and abs(high - reference_row[i][1]) < (6e-3 if high < 2 else 6e-2))
        print()
    print("%d checks failed" % failed)
    sys.exit(failed > 0)


if __name__ == "__main__":
    main()
