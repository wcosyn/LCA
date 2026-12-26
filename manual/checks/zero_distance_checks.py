#!/usr/bin/env python3
"""Pairs at zero distance (manual, Sec. "Pairs at zero distance"). With sympy: weights of the relative s waves, dependence on the total orbital momentum, and the
number of pn pairs of 16O at zero distance from the pairs and from the density. With numpy: the weights W with the range of the correlation functions (hard core;
coefficients read from src/correlation_functions.cpp). Exits with status 1 if a check fails.
"""
import os
import re
import sys

import numpy as np
from scipy.special import gamma, genlaguerre, spherical_jn

from sympy import Rational, assoc_laguerre, exp, factorial, factorial2, integrate, oo, pi, simplify, sqrt, symbols
from sympy.physics.wigner import clebsch_gordan

r, nu = symbols("r nu", positive=True)
failed = 0


def check(text, ok):
    global failed
    failed += not ok
    print("%-88s %s" % (text, "ok" if ok else "FAILED"))


def squared(n, l):
    """R_nl(r)^2, normalised to int r^2 R^2 dr = 1."""
    f = r**(2 * l) * exp(-nu * r**2) * assoc_laguerre(n, l + Rational(1, 2), nu * r**2)**2
    return f / integrate((r**2 * f).expand(), (r, 0, oo))


def weight(n):
    return factorial2(2 * n + 1) / (2**n * factorial(n))


for n in range(4):
    check("|R_n0(0)|^2 = 4/sqrt(pi) nu^(3/2) (2n+1)!!/(2^n n!), n = %d" % n, simplify(squared(n, 0).subs(r, 0) - 4 / sqrt(pi) * nu**Rational(3, 2) * weight(n)) == 0)

for la, lb in ((0, 0), (1, 1), (2, 2), (1, 2), (2, 3), (3, 3)):
    states = (2 * la + 1) * (2 * lb + 1)
    P = {L: states * clebsch_gordan(la, lb, L, 0, 0, 0)**2 / (2 * L + 1) for L in range(abs(la - lb), la + lb + 1)}
    check("l = %d, %d: average over the total orbital momentum is 1" % (la, lb), simplify(sum((2 * L + 1) * p for L, p in P.items()) / states) == 1)
    check("l = %d, %d: largest for the lowest one, %s" % (la, lb, P[abs(la - lb)]), P[abs(la - lb)] == max(P.values()) and (la != lb or P[0] == 2 * la + 1))

# 16O, pn pairs: 4 spin states for every pair of orbitals. s-s: n = 0. s-p: (l, L) = (0, 1) or (1, 0) with equal weight. p-p: total orbital momentum 2 (5 states): (0, 2) or
# (2, 0) with equal weight; 1 (3 states): l = L = 1; 0 (1 state): n = 1 or N = 1, both with l = L = 0, with equal weight
n0 = 4 * (1 + 2 * 3 * Rational(1, 2) + 5 * Rational(1, 2) + Rational(1, 2))
n1 = 4 * Rational(1, 2)
pairs = (n0 * squared(0, 0).subs(r, 0) + n1 * squared(1, 0).subs(r, 0)) / (4 * pi)
rho = (2 * squared(0, 0) + 6 * squared(0, 1)) / (4 * pi)
density = 2 * sqrt(2) * integrate((4 * pi * r**2 * rho**2).expand(), (r, 0, oo))
check("16O: number of pn pairs at zero distance, from the pairs and from the density", simplify(pairs - density) == 0)

# weights with the range of the correlation functions
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "src", "correlation_functions.cpp")) as f:
    source = f.read()
x = np.linspace(0, 8, 1601)
step = np.full(x.size, x[1])
step[0] = step[-1] = x[1] / 2


def fit(name, exponent):
    numbers = re.search(name + r"\[\] =\s*(?://[^\n]*\n)?\s*\{([^}]*)\}", source).group(1).split(",")
    return sum(float(a) * x**i for i, a in enumerate(numbers)) * np.exp(-exponent * x**2)


def tensor(lp, l, j):
    if l == j or lp == j:
        return 2. if l == lp else 0.
    if l == lp:
        return (-2. * (j - 1) if l == j - 1 else -2. * (j + 2)) / (2 * j + 1)
    return 6 * np.sqrt(j * (j + 1.)) / (2 * j + 1)


def W(n, l, S, T, nu_value, kmin=1.9, kmax=3.5):
    R = x**l * np.exp(-nu_value * x**2 / 2) * genlaguerre(n, l + 0.5)(nu_value * x**2)
    R *= np.sqrt(2 * nu_value**(l + 1.5) * gamma(n + 1) / gamma(n + l + 1.5))
    kappa, total = np.sqrt(2) * np.linspace(kmin, kmax, 81), 0.
    for j in range(abs(l - S), l + S + 1):
        for lp in {l, abs(l - 2 * S), l + 2 * S}:
            if not abs(j - S) <= lp <= j + S:
                continue
            F = (4 * T - 3) * tensor(lp, l, j) * ft if S else 0 * x
            if lp == l:
                F = F - gc + (4 * S - 3) * (4 * T - 3) * fs
            phi = np.sqrt(2 / np.pi) * spherical_jn(lp, np.outer(kappa, x)) @ (step * x**2 * F * R)
            total += (2 * j + 1) * np.trapezoid(kappa**2 * phi**2, kappa)
    return total / ((2 * l + 1) * (2 * S + 1))


gc, ft, fs = fit("central_coeff_Hard", 3.871487617), fit("tensor_coeff", 1.918971448), fit("spinisospin_coeff", 4.924525018)
print("\nW(n l S T) in 1.9 < k < 3.5 fm^-1, hard core; s waves divided by |R(0)|^2, relative to n = 0")
for value in (0.36, 0.17, 0.001):
    ratios = {(S, n): W(n, 0, S, 1 - S, value) / (value**1.5 * float(weight(n))) for S in (0, 1) for n in range(4)}
    print("  nu = %.3f fm^-2: S = 1: %s   S = 0: %s   l = 1 (S = 0, 1), n = 0, relative to l = 0, S = 0: %.3f %.3f" % (value, *(" ".join("%.2f" % (ratios[S, n] / ratios[S, 0]) for n in range(4)) for S in (1, 0)),
          *(W(0, 1, S, S, value) / W(0, 0, 0, 1, value) for S in (0, 1))))
check("wide oscillator: the weights W are those of zero distance", all(abs(ratios[S, n] / ratios[S, 0] - 1) < 0.02 for S in (0, 1) for n in range(4)))
sys.exit(failed > 0)
