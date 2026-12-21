#!/usr/bin/env python3
"""Radial checks for the kinetic energy section of the manual (manual_reorg.tex, parts/new_kinetic.tex).

Needs sympy. Run: python3 kinetic_checks.py
 1. ho_kinetic (kinenergy_iso_ob.cpp): <n l| -Laplace |n' l> in the oscillator functions R_nl(x) = N x^l exp(-x^2/2) L_n^{l+1/2}(x^2)
    (the functions of the code: ho_norm and laguerre_coeff) is (2n+l+3/2) for n'=n and sqrt((n+1)(n+l+3/2)) for n'=n+1, with
    the sign +  (x = sqrt(nu) r, the kinetic energy is nu times this in units hbar^2/2m).
 2. fint of get_me_corr_both / one_sided_radial: int x^2 u1 (-Laplace_k) u2 dx with u1 = x^Ni exp(-ea x^2), u2 = x^Nj exp(-e x^2)
    (Laplace_k: angular momentum k) equals (1/2) Gamma((Ni+Nj+1)/2) fint, fint = [ea^2 (k(k+1)-Nj(Nj+1)) + e^2 (k(k+1)-Ni(Ni+1))
    + ea e (3 + 2k(k+1) + 3 Ni + 3 Nj + 2 Ni Nj)] / (ea+e)^((5+Ni+Nj)/2).
 3. the cm / overlap integral of the same functions: int x^2 u1 u2 dx = (1/2) Gamma((Ni+Nj+3)/2) / (ea+e)^((Ni+Nj+3)/2).
 4. cross_cm_radial / cross_me: the radial gradient (d/dx - k/x) (k -> k+1) and (d/dx + (k+1)/x) (k -> k-1) acting on x^N exp(-c x^2)
    gives (N-k) x^(N-1) - 2 c x^(N+1) and (N+k+1) x^(N-1) - 2 c x^(N+1), the "d" and the "-c2" (c2 = 2c) of the code.
All checks print the largest deviation; they must be zero (exact rational arithmetic where possible).
"""
import random
from sympy import symbols, Rational, integrate, exp, sqrt, gamma, assoc_laguerre, diff, simplify, oo, factorial, S, Symbol

x = symbols('x', positive=True)

def radial(n, l):
    """R_nl(x) as in the code: ho_norm(n,l) * x^l exp(-x^2/2) L_n^{l+1/2}(x^2), int x^2 R^2 = 1"""
    norm = sqrt(2 * gamma(n + 1) / gamma(n + l + Rational(3, 2)))
    return norm * x**l * exp(-x**2 / 2) * assoc_laguerre(n, l + Rational(1, 2), x**2)

def lap(f, k):
    return -(diff(x**2 * diff(f, x), x) / x**2) + k * (k + 1) * f / x**2

worst = 0
# 1. HO kinetic energy matrix elements
for l in range(0, 3):
    for n in range(0, 3):
        for n2 in (n, n + 1, n + 2):
            val = integrate(simplify(x**2 * radial(n, l) * lap(radial(n2, l), l)), (x, 0, oo))
            if n2 == n: exp_ = 2 * n + l + Rational(3, 2)
            elif n2 == n + 1: exp_ = sqrt((n + 1) * (n + l + Rational(3, 2)))
            else: exp_ = 0
            dev = abs(float(simplify(val - exp_)))
            worst = max(worst, dev)
print("1. ho_kinetic: largest deviation", worst)

# 2., 3. Gaussian-power integrals
random.seed(7)
w2 = w3 = 0
for _ in range(12):
    Ni, Nj, k = random.randint(0, 6), random.randint(0, 6), random.randint(0, 3)
    ea, e = Rational(random.randint(1, 9), 4), Rational(random.randint(1, 9), 4)
    u1, u2 = x**Ni * exp(-ea * x**2), x**Nj * exp(-e * x**2)
    lhs = integrate(simplify(x**2 * u1 * lap(u2, k)), (x, 0, oo))
    fint = (ea**2 * (k * (k + 1) - Nj * (Nj + 1)) + e**2 * (k * (k + 1) - Ni * (Ni + 1))
            + ea * e * (3 + 2 * k * (k + 1) + 3 * Ni + 3 * Nj + 2 * Ni * Nj)) / (ea + e)**(Rational(5 + Ni + Nj, 2))
    rhs = Rational(1, 2) * gamma(Rational(Ni + Nj + 1, 2)) * fint
    w2 = max(w2, abs(float(simplify(lhs - rhs))))
    lhs3 = integrate(x**(2 + Ni + Nj) * exp(-(ea + e) * x**2), (x, 0, oo))
    rhs3 = Rational(1, 2) * gamma(Rational(Ni + Nj + 3, 2)) / (ea + e)**Rational(Ni + Nj + 3, 2)
    w3 = max(w3, abs(float(simplify(lhs3 - rhs3))))
print("2. fint: largest deviation", w2)
print("3. overlap integral: largest deviation", w3)

# 4. radial gradient
w4 = 0
for N in range(0, 6):
    for k in range(0, 4):
        c = Rational(3, 4)
        f = x**N * exp(-c * x**2)
        up = diff(f, x) - k * f / x
        down = diff(f, x) + (k + 1) * f / x
        e_up = ((N - k) * x**(N - 1) - 2 * c * x**(N + 1)) * exp(-c * x**2)
        e_dn = ((N + k + 1) * x**(N - 1) - 2 * c * x**(N + 1)) * exp(-c * x**2)
        w4 = max(w4, abs(float(simplify(up - e_up).subs(x, Rational(7, 5)))), abs(float(simplify(down - e_dn).subs(x, Rational(7, 5)))))
print("4. gradient radial factors: largest deviation", w4)
