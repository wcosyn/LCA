#!/usr/bin/env python3
"""Pairs at zero distance (manual, Sec. "Pairs at zero distance"), with sympy: weights of the relative s waves, dependence on the total orbital momentum, and the
number of pn pairs of 16O at zero distance from the pairs and from the density. Exits with status 1 if a check fails.
"""
import sys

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
sys.exit(failed > 0)
