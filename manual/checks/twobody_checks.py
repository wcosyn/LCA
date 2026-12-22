#!/usr/bin/env python3
"""Checks for the section 'Two-body momentum distributions of closed-shell nuclei' (manual_reorg.tex, parts/new_twobody_closed.tex).

Needs sympy, numpy and scipy. Run: python3 twobody_checks.py   (exit status 1 if a check fails)
 1. density matrix F of the filled shells = sum over the orbitals = expansion of Mehler's formula.
 2. n2(k, P) of the mean field: Slater determinant = polynomial in the text = sum over relative and c.m. states; number of pairs.
 3. n2(k) = integral over P.
 4. tensor strengths s_ll': sum over j = 3j formula, sum over l' = 8.
 5. Fourier-Bessel integral of r^m exp(-beta r^2) = Kummer function.
 6. three-body part of 4He: folding kernel against sampled momenta.
"""
import sys

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import gamma, hyp1f1, spherical_jn
from sympy.physics.wigner import wigner_3j

failed = 0


def check(name, ok):
    global failed
    failed += not ok
    print(("ok      " if ok else "FAILED  ") + name)


R = sp.Rational
y, Y = sp.symbols("y Y", positive=True)
y1, y2, u, c = sp.symbols("y1 y2 u c", real=True)


def radial(n, l, z):
    """Oscillator function / (0s function), z = momentum^2 / nu; without the phase (-1)^n, the same for all states of one shell pair"""
    return sp.sqrt(sp.factorial(n) * sp.gamma(R(3, 2)) / sp.gamma(n + l + R(3, 2))) * z**R(l, 2) * sp.assoc_laguerre(n, l + R(1, 2), z)


# 1
shells = {4: [(0, 0)], 16: [(0, 0), (0, 1)], 40: [(0, 0), (0, 1), (0, 2), (1, 0)]}
F = {4: sp.Integer(1), 16: 1 + 2 * c, 40: R(5, 2) + 2 * c - y1 - y2 + 2 * c**2}
p1, p2 = sp.symbols("p1 p2", positive=True)
for A in shells:
    orbitals = sum((2 * l + 1) * radial(n, l, p1**2) * radial(n, l, p2**2) * sp.legendre(l, u) for n, l in shells[A])
    check("F, A = %d" % A, sp.simplify(orbitals - F[A].subs({c: p1 * p2 * u, y1: p1**2, y2: p2**2}) if A > 4 else orbitals - 1) == 0)

t = sp.symbols("t")
series = sp.series((1 - t**2)**R(-3, 2) * sp.exp((2 * t * c - t**2 * (y1 + y2)) / (1 - t**2)), t, 0, 3).removeO().expand()
check("F from Mehler's formula", all(sp.expand(sum(series.coeff(t, Q) for Q in range(n)) - F[A]) == 0 for A, n in ((4, 1), (16, 2), (40, 3))))

# 2
s, d = (y + Y) / 2, y * Y
text = {4: sp.Integer(6),
        16: 6 + 20 * y + 12 * Y + 6 * y**2 + 6 * Y**2 + R(28, 3) * y * Y,
        40: 8 * (R(25, 4) + 10 * s**2 + R(10, 3) * d + 4 * s**4 - R(8, 3) * s**2 * d + R(4, 5) * d**2) - 2 * (R(5, 2) - 2 * y + (Y - y)**2 / 2)**2}


def moment(poly, *variables):
    """int 2/sqrt(pi) sqrt(z) exp(-z) dz for each variable (weight normalised to 1)"""
    for z in variables:
        poly = sum(a * sp.gamma(k[0] + R(3, 2)) / sp.gamma(R(3, 2)) * z**0 for k, a in sp.Poly(poly, z).terms())
    return sp.simplify(poly)


for A in shells:
    diagonal = lambda z: F[A].subs({c: z, y1: z, y2: z})
    direct = sp.expand(diagonal(s + sp.sqrt(d) * u) * diagonal(s - sp.sqrt(d) * u))
    direct = sp.integrate(direct, (u, -1, 1)) / 2
    exchange = F[A].subs({c: (Y - y) / 2}).subs(y1, 2 * s - y2)
    check("n2(k,P) Slater determinant = text, A = %d" % A, sp.simplify(sp.expand(8 * direct - 2 * exchange**2 - text[A])) == 0)
    check("number of pairs, A = %d" % A, moment(sp.expand(text[A]), y, Y) == A * (A - 1) // 2)

h = sp.sqrt(R(1, 2))
states = {4: [(1, [(1, 0, 0, 0, 0)])]}
states[16] = states[4] + [(3, [(1, 0, 0, 0, 1)]), (3, [(1, 0, 1, 0, 0)]), (3, [(1, 0, 1, 0, 1)]), (R(5, 2), [(1, 0, 0, 0, 2)]),
                          (R(5, 2), [(1, 0, 2, 0, 0)]), (1, [(h, 0, 0, 1, 0), (-h, 1, 0, 0, 0)])]
for A in states:
    total = 0
    for w, parts in states[A]:
        spin = sum((2 * S + 1) * (2 * T + 1) for S in (0, 1) for T in (0, 1) if (parts[0][2] + S + T) % 2)
        total += w * spin * sum(a * radial(n, l, y) * radial(N, L, Y) for a, n, l, N, L in parts)**2
    check("n2(k,P) by relative state = text, A = %d" % A, sp.simplify(sp.expand(total - text[A])) == 0)

# 3
check("n2(k), 16O", sp.expand(moment(sp.expand(text[16]), Y) - (R(93, 2) + 34 * y + 6 * y**2)) == 0)
# prefactors: 16/(pi nu^3) int P^2 dP exp(-P^2/(2 nu)) = 8 sqrt(2)/(sqrt(pi) nu^(3/2)); int k^2 dk exp(-2 k^2/nu) of that = 1
P, k, nu = sp.symbols("P k nu", positive=True)
pre = sp.integrate(16 / (sp.pi * nu**3) * P**2 * sp.exp(-P**2 / (2 * nu)), (P, 0, sp.oo))
check("prefactors", sp.simplify(pre - 8 * sp.sqrt(2) / (sp.sqrt(sp.pi) * nu**R(3, 2))) == 0
      and sp.simplify(sp.integrate(pre * k**2 * sp.exp(-2 * k**2 / nu), (k, 0, sp.oo)) - 1) == 0)


# 4
def s12(l, lp, j):
    """<lp 1 j|S12|l 1 j>"""
    if l == lp:
        return {l: sp.Integer(2) if l else 0, l + 1: R(-2 * l, 2 * l + 3), l - 1: R(-2 * (l + 1), 2 * l - 1)}[j]
    return 6 * sp.sqrt(j * (j + 1)) / (2 * j + 1) if 2 * j == l + lp else 0


values = {(0, 2): 8, (1, 1): R(16, 5), (1, 3): R(24, 5), (2, 0): R(8, 5), (2, 2): R(16, 7), (2, 4): R(144, 35)}
ok = True
for l in range(3):
    row = 0
    for lp in range(l % 2, l + 3, 2):
        js = [j for j in range(abs(l - 1), l + 2)]
        summed = sum(R(2 * j + 1, 3 * (2 * l + 1)) * s12(l, lp, j)**2 for j in js)
        formula = 8 * (2 * lp + 1) * wigner_3j(l, 2, lp, 0, 0, 0)**2
        ok &= sp.simplify(summed - formula) == 0 and sp.simplify(formula - values.get((l, lp), 0)) == 0
        row += formula
    ok &= sp.simplify(row - 8) == 0
check("tensor strengths", bool(ok))

# 5
worst = 0.
for lp in range(5):
    for m in range(0, 13, 3):
        for beta in (0.6, 3.):
            for kappa in (0.3, 2., 6.):
                a = (m + lp + 3) / 2
                kummer = np.sqrt(np.pi) / 2**(lp + 2) * gamma(a) / gamma(lp + 1.5) * kappa**lp / beta**a * hyp1f1(a, lp + 1.5, -kappa**2 / (4 * beta))
                f = lambda r: r**(m + 2) * np.exp(-beta * r * r) * spherical_jn(lp, kappa * r)
                scale = gamma((m + 3) / 2) / (2 * beta**((m + 3) / 2))  # integral without the Bessel function
                worst = max(worst, abs(kummer - quad(f, 0, 12, limit=400, epsabs=1e-13 * scale, epsrel=1e-12)[0]) / scale)
check("Kummer form, largest deviation %.1e" % worst, worst < 1e-10)

# 6: relative momentum of 23 fixed to kappa, p1 and the c.m. momentum of 23 Gaussian; moments of q = |p1 - p2|/sqrt(2)
v, kappa = 0.55, 2.3
rng = np.random.default_rng(1)
n = 1000000
g1, K = rng.normal(0, np.sqrt(v / 2), (2, n, 3))
direction = rng.normal(size=(n, 3))
rel = kappa * direction / np.linalg.norm(direction, axis=1)[:, None]
q = np.linalg.norm(g1 - (K + rel) / np.sqrt(2), axis=1) / np.sqrt(2)  # p2 = (K + rel)/sqrt(2)
var = 3 * v / 8
kernel = lambda x: 4 * np.pi * (2 * np.pi * var)**-1.5 * np.exp(-(x * x + kappa**2 / 4) / (2 * var)) * np.sinh(x * kappa / (2 * var)) / (x * kappa / (2 * var))
ok = True
for power in (0, 1, 2, 4):
    exact = quad(lambda x: x**(2 + power) * kernel(x), 1e-12, 12, limit=200)[0]
    ok &= abs((q**power).mean() - exact) < 5 * (q**power).std() / np.sqrt(n) + 1e-9
check("folding kernel (sampled moments)", bool(ok))

sys.exit(failed > 0)
