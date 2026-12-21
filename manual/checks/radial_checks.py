#!/usr/bin/env python3
"""Radial checks for the section 'Radial parts of the correlated terms' (manual_reorg.tex, parts/new_radial.tex).

Needs numpy and scipy. Run: python3 radial_checks.py   (a few seconds; each check prints its largest deviation)
 1. R_nl, laguerre_coeff, ho_norm of correlation_functions.cpp: int r^2 R_nl^2 dr = 1 and
    L_n^{l+1/2}(y) = sum_i laguerre_coeff(n,l,i) y^i.
 2. chi of density_ob_integrand_cf::get_value, N_nl nu^(-3/4) sum_i a_i I_{l+2i}(P) with the dimensionless integrals
    I_i = int dx x^{i+2} j_l(xP/sqrt nu) j_k(x q sqrt2/sqrt nu) f(x/sqrt nu) exp(-x^2/2) on the composite Gauss-Legendre rule of
    integration::cf_fixed {upper 12, panel 0.25, order 12}, against the direct integral of Eq. (chi) with adaptive quadrature.
 3. the rule of check 2 against a finer one (upper 16, panel 0.125, order 20) for P up to 8 fm^-1.
 4. P integral: the per-cell coefficients A0, A1, A2 of ObmdCoefficients (order 4, pmax 8) reproduce the integral of the product of
    two linearly interpolated grid functions times X^(index+2) exp(-X^2) (reference: dense Simpson on the interpolants).
 5. the power expansion of density_iso_ob_integrand3::add: sum_ij (-1)^(NA+NB) c_i c_j X^(LA+LB+2i+2j) with c = norm_laguerre equals
    (-1)^(NA+NB) N_NA,LA N_NB,LB X^(LA+LB) L_NA^(LA+1/2)(X^2) L_NB^(LB+1/2)(X^2).
"""
import numpy as np
from math import gamma, factorial, sqrt, pi, floor
from scipy.special import spherical_jn, eval_genlaguerre, binom, gamma as G
from scipy.integrate import quad

def ho_norm(n, l):                       # ho_norm(n,l): sqrt(2 n! / Gamma(n+l+3/2))
    return sqrt(2 * factorial(n) / G(n + l + 1.5))

def lag_coeff(n, l, i):                  # laguerre_coeff(n,l,i) = (-1)^i binom(n+l+1/2, n-i) / i!
    return (-1)**i * binom(n + l + 0.5, n - i) / factorial(i)

def radial_x(n, l, x):                   # R_nl in x = sqrt(nu) r, divided by nu^(3/4)
    return ho_norm(n, l) * x**l * np.exp(-x * x / 2) * eval_genlaguerre(n, l + 0.5, x * x)

# 1
worst1 = worst1b = 0
for n in range(4):
    for l in range(5):
        norm = quad(lambda x: x * x * radial_x(n, l, x)**2, 0, 20)[0]
        worst1 = max(worst1, abs(norm - 1))
        y = np.linspace(0, 6, 13)
        ser = sum(lag_coeff(n, l, i) * y**i for i in range(n + 1))
        worst1b = max(worst1b, np.max(np.abs(ser - eval_genlaguerre(n, l + 0.5, y))))
print("1. normalisation / Laguerre coefficients: %.2e %.2e" % (worst1, worst1b))

# correlation function used for the tests: the hard-core central one (h_c = -sum c_i r^i exp(-a r^2))
cH = [1, 0.242591985, -5.659767100, 125.462069938, -791.088106337, 2320.032495246, -3916.60734015, 4029.447497350,
      -2493.546793079, 847.209859791, -121.830895978]
f = lambda r: -sum(c * r**i for i, c in enumerate(cH)) * np.exp(-3.871487617 * r * r)

def rule(upper, panel, order):
    npanel = int(np.ceil(upper / panel - 1e-12)); h = upper / npanel
    t, w = np.polynomial.legendre.leggauss(order)
    nodes = np.concatenate([(ip + 0.5 + 0.5 * t) * h for ip in range(npanel)])
    wts = np.concatenate([0.5 * h * w for ip in range(npanel)])
    return nodes, wts

def chi_code(n, l, k, K, q, P, nu, nodes, wts):
    sn = sqrt(nu)
    base = wts * nodes**2 * f(nodes / sn) * np.exp(-0.5 * nodes**2) * spherical_jn(k, nodes * q * sqrt(2) / sn)
    jl = spherical_jn(K, nodes * P / sn)
    s = sum(lag_coeff(n, l, i) * np.dot(base * nodes**(l + 2 * i), jl) for i in range(n + 1))
    return ho_norm(n, l) / nu**0.75 * s

def chi_direct(n, l, k, K, q, P, nu):
    sn = sqrt(nu)
    g = lambda r: r * r * f(r) * nu**0.75 * radial_x(n, l, r * sn) * spherical_jn(k, sqrt(2) * q * r) * spherical_jn(K, P * r)
    return quad(g, 0, 12 / sn, limit=800, epsabs=1e-13, epsrel=1e-12)[0]

# 2 and 3
nu = 0.35
r12 = rule(12, 0.25, 12); r16 = rule(16, 0.125, 20)
worst2 = worst3 = 0
for (n, l) in [(0, 0), (1, 0), (0, 1), (1, 2), (2, 1)]:
    for (k, K) in [(0, 0), (1, 2), (2, 1), (3, 3)]:
        for q, P in [(0.0, 0.3), (1.7, 2.9), (3.1, 0.0), (4.5, 7.9)]:
            a = chi_code(n, l, k, K, q, P, nu, *r12)
            b = chi_direct(n, l, k, K, q, P, nu)
            c = chi_code(n, l, k, K, q, P, nu, *r16)
            ref = max(abs(b), abs(c), 1e-3)
            worst2 = max(worst2, abs(a - b) / ref)
            worst3 = max(worst3, abs(a - c) / ref)
print("2. chi (code form) vs direct integral, relative to max(|chi|, 1e-3): %.2e" % worst2)
print("3. cf_fixed rule vs finer rule: %.2e" % worst3)

# 4
rng = np.random.default_rng(1)
pstep, pmax, order, nu = 0.1, 8.0, 4, 0.35
sn = sqrt(nu)
t4, w4 = np.polynomial.legendre.leggauss(order)
ncell = int(floor(pmax / pstep + 1e-9))
def coeffs(index):
    c = np.zeros((ncell, 3))
    for i in range(ncell):
        X0, X1 = i * pstep / sn, (i + 1) * pstep / sn
        X = X0 + 0.5 * (t4 + 1) * (X1 - X0); w = 0.5 * (X1 - X0) * w4
        tt = (X - X0) / (X1 - X0); fw = w * X**(index + 2) * np.exp(-X * X)
        c[i] = [np.sum((1 - tt)**2 * fw), np.sum(tt * (1 - tt) * fw), np.sum(tt * tt * fw)]
    return c
worst4 = 0
for index in (0, 1, 4, 7):
    y = rng.normal(size=ncell + 1); z = rng.normal(size=ncell + 1)
    c = coeffs(index)
    code = sum(c[i, 0] * y[i] * z[i] + c[i, 1] * (y[i] * z[i + 1] + y[i + 1] * z[i]) + c[i, 2] * y[i + 1] * z[i + 1] for i in range(ncell))
    Xs = np.linspace(0, pmax / sn, 400001)
    P = Xs * sn
    yi = np.interp(P, np.arange(ncell + 1) * pstep, y); zi = np.interp(P, np.arange(ncell + 1) * pstep, z)
    ref = np.trapezoid(Xs**(index + 2) * np.exp(-Xs**2) * yi * zi, Xs)
    worst4 = max(worst4, abs(code - ref) / (abs(ref) + 1e-12))
print("4. per-cell Gauss-Legendre coefficients vs dense integral of the interpolants: %.2e (trapezoid reference)" % worst4)

# 5
worst5 = 0
for NA, LA, NB, LB in [(0, 0, 0, 0), (1, 1, 2, 0), (2, 1, 1, 2), (3, 2, 2, 2)]:
    X = np.linspace(0.1, 3, 9)
    cA = [ho_norm(NA, LA) * lag_coeff(NA, LA, i) for i in range(NA + 1)]
    cB = [ho_norm(NB, LB) * lag_coeff(NB, LB, i) for i in range(NB + 1)]
    ph = -1 if (NA + NB) & 1 else 1      # as in add(): ((NA+NB) & 1) ? -1 : 1
    ser = sum(ph * cA[i] * cB[j] * X**(LA + LB + 2 * i + 2 * j) for i in range(NA + 1) for j in range(NB + 1))
    ref = (-1)**(NA + NB) * ho_norm(NA, LA) * ho_norm(NB, LB) * X**(LA + LB) * eval_genlaguerre(NA, LA + 0.5, X * X) * eval_genlaguerre(NB, LB + 0.5, X * X)
    worst5 = max(worst5, np.max(np.abs(ser - ref) / (np.abs(ref) + 1e-12)))
print("5. power expansion of the c.m. wave functions: %.2e" % worst5)
