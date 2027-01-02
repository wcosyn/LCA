"""Checks of the appendices of the manual (lca_manual.pdf), independent of the C++ code.

usage: python3 appendix_checks.py          (needs numpy, scipy and sympy, about half a minute)

1. app:shifted, eq:app_Dshift: the integral D^u in momentum space equals the integral with shifted functions
   in coordinate space.
2. eq:angular, eq:app_scalarproduct: angular factor of n(p) against the sum over all magnetic quantum numbers.
3. app:wigner, eq:wfinal: averaged expectation value F(x, y) for relative and c.o.m. p waves against
   the direct integral over the directions.
4. eq:app_vector, eq:app_C1, eq:app_horadial, eq:app_gradient: vector operators.
5. eq:app_koltun: energy sum rule with the recoil term for two particles bound by an oscillator force.
6. app:overlap, app:projection, app:isospin: overlaps of the antisymmetrized pairs of nucleons with the relative and c.o.m. states, written out
   with creation operators of the oscillator, against eq:RJ with eq:app_uncoupled; norms, strengths eq:sJ, and eq:app_charges:
   interchange of the charges, no products with different T for proton and neutron in the same shell.
7. eq:S12, eq:app_S12me: matrix elements of the tensor operator, table in ssec:operators, integral over the angles.
8. app:sf_cm: nucleons and pairs without the c.o.m. motion, for fermions in the lowest levels of a one-dimensional oscillator.
9. eq:norms, eq:neglected, app:neglected: norms and the terms with the operator outside the correlated pair, for a Slater determinant written out.
10. app:products: products of oscillator functions as finite sums (eq:app_product), examples, closed form of the coefficients, Hankel transform, factor r^2.
11. eq:app_Gamma, eq:app_cmme, eq:app_relme: matrix element of exp(i x p2_z) between pairs of nucleons, relative times c.o.m. part against the orbitals;
    eq:app_GammaJ: the multipoles of the two parts coupled to lambda.
12. eq:exchange, eq:app_3jsum: angular part of the exchange term (two nucleons between the same two orbitals) against the orbitals at two momenta.
"""
import itertools
import math
import sys

import numpy as np
from scipy.special import eval_genlaguerre, gammaln, spherical_jn, sph_harm_y
from sympy import S as Sym
from sympy.physics.wigner import clebsch_gordan, wigner_3j, wigner_6j, wigner_9j

fails = 0


def check(name, value, expected, tol):
    global fails
    value, expected = np.asarray(value), np.asarray(expected)
    dev = np.max(np.abs(value - expected)) / max(np.max(np.abs(expected)), 1e-300)
    ok = dev < tol
    fails += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name}: deviation {dev:.1e}")


_cache = {}


def cached(f):
    def g(*a):
        key = (f.__name__,) + a
        if key not in _cache:
            _cache[key] = float(f(*[Sym(int(round(2 * x))) / 2 for x in a]))
        return _cache[key]
    return g


@cached
def threej(a, b, c, d, e, f):
    return wigner_3j(a, b, c, d, e, f)


@cached
def sixj(a, b, c, d, e, f):
    return wigner_6j(a, b, c, d, e, f)


@cached
def cg(a, ma, b, mb, c, mc):
    return clebsch_gordan(a, b, c, ma, mb, mc)


@cached
def ninej(*a):
    return wigner_9j(*a)


def R(n, l, nu, r):
    """HO radial function of eq:ho."""
    norm = math.sqrt(2 * nu ** (l + 1.5)) * math.exp(0.5 * (gammaln(n + 1) - gammaln(n + l + 1.5)))
    return norm * r ** l * np.exp(-nu * r * r / 2) * eval_genlaguerre(n, l + 0.5, nu * r * r)


def Pi(n, l, nu, p):
    return (-1) ** n * R(n, l, 1 / nu, p)


def redC(l, u, lp):
    return (-1) ** l * math.sqrt((2 * l + 1) * (2 * lp + 1)) * threej(l, u, lp, 0, 0, 0)


def leg(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return (b - a) / 2 * x + (a + b) / 2, (b - a) / 2 * w


def angles(v):
    r = np.sqrt((v * v).sum(-1))
    return r, np.arccos(np.clip(v[..., 2] / np.where(r > 0, r, 1), -1, 1)), np.arctan2(v[..., 1], v[..., 0])


def rank(lA, lB, K, m, thm, thp):
    """[Y*_lA Y_lB]_Km of eq:app_rank at phi = 0 (phase exp(-i m phi) left out)."""
    out = 0
    for mA in range(-lA, lA + 1):
        mB = mA - m
        if abs(mB) <= lB:
            out = out + (2 * K + 1) * (-1) ** (lA - mA) * threej(lA, K, lB, -mA, m, mB) \
                * sph_harm_y(lA, mA, thm, 0).real * sph_harm_y(lB, mB, thp, 0).real
    return out


def test_products():
    nu = 0.4
    r, w = leg(120, 0, 16)
    val, ref, coefficient, closed = [], [], [], []

    def powers(n, l, v):  # coefficients a_i of r^(l+2i) exp(-v r^2/2)
        norm = math.sqrt(2 * v ** (l + 1.5) * math.factorial(n) / math.gamma(n + l + 1.5))
        return [norm * (-v) ** i / math.factorial(i) * math.gamma(n + l + 1.5) / (math.factorial(n - i) * math.gamma(l + i + 1.5)) for i in range(n + 1)]

    for (n, l, m, lp) in [(0, 0, 0, 0), (1, 0, 0, 2), (0, 1, 2, 3), (2, 2, 1, 1), (1, 3, 1, 3)]:
        product = R(n, l, nu, r) * R(m, lp, nu, r)
        for lam in range(abs(l - lp), l + lp + 1, 2):
            c = [(w * r * r * R(t, lam, 2 * nu, r) * product).sum() for t in range(n + m + (l + lp - lam) // 2 + 1)]
            val += list(sum(ct * R(t, lam, 2 * nu, r) for t, ct in enumerate(c)))
            ref += list(product)
            coefficient += c
            s0 = (l + lp + lam + 3) / 2
            closed += [sum(a * b * d * math.gamma(s0 + i + j + k) / (2 * (2 * nu) ** (s0 + i + j + k)) for i, a in enumerate(powers(n, l, nu))
                           for j, b in enumerate(powers(m, lp, nu)) for k, d in enumerate(powers(t, lam, 2 * nu))) for t in range(len(c))]
    check("products: finite sum of functions with 2 nu", val, ref, 1e-12)
    check("products: closed form of the coefficients", closed, coefficient, 1e-11)
    c = (2 * nu ** 3 / math.pi) ** 0.25
    R2 = lambda n, l: R(n, l, 2 * nu, r)
    check("products: examples", [R(0, 0, nu, r) ** 2, R(0, 1, nu, r) ** 2, R(0, 1, nu, r) ** 2],
          [c * R2(0, 0), c / 2 * (R2(0, 0) - math.sqrt(2 / 3) * R2(1, 0)), c * math.sqrt(5 / 12) * R2(0, 2)], 1e-12)
    k = np.array([0.3, 1.1, 2.4])
    check("products: Hankel transform", [[(w * r * r * spherical_jn(lam, kk * r) * R2(t, lam)).sum() for kk in k] for t, lam in ((0, 0), (1, 2), (3, 1))],
          [math.sqrt(math.pi / 2) * (-1) ** t * R(t, lam, 1 / (2 * nu), k) for t, lam in ((0, 0), (1, 2), (3, 1))], 1e-11)
    check("products: factor r^2", [nu * r * r * R(n, l, nu, r) for n, l in ((0, 0), (1, 2), (3, 1))],
          [(2 * n + l + 1.5) * R(n, l, nu, r) - (math.sqrt(n * (n + l + 0.5)) * R(n - 1, l, nu, r) if n else 0) - math.sqrt((n + 1) * (n + l + 1.5)) * R(n + 1, l, nu, r)
           for n, l in ((0, 0), (1, 2), (3, 1))], 1e-12)


def test_shift():
    nu = 0.4
    r, wr = leg(80, 0, 14)
    c, wc = leg(80, -1, 1)
    rr, cc = np.meshgrid(r, c, indexing="ij")
    w = 2 * np.pi * np.outer(wr * r * r, wc)
    k, wk = leg(120, 0, 8)
    for (nA, lA, nB, lB) in [(0, 0, 0, 2), (1, 1, 0, 1), (0, 2, 1, 2), (0, 3, 1, 1), (0, 1, 0, 2)]:
        for u in range(abs(lA - lB), lA + lB + 1, 2):
            res, ref = [], []
            for x in (0.7, 2.5):
                xi = x / math.sqrt(2)
                rho = np.stack([rr * np.sqrt(1 - cc ** 2), 0 * rr, rr * cc], -1)
                rm, tm, _ = angles(rho - [0, 0, xi / 2])
                rp, tp, _ = angles(rho + [0, 0, xi / 2])
                f = R(nA, lA, nu, rm) * R(nB, lB, nu, rp) * rank(lA, lB, u, 0, tm, tp)
                res.append((-1) ** ((lA - lB + u) // 2) / ((2 * u + 1) * redC(lA, u, lB)) * (w * f).sum())
                ref.append((wk * k * k * spherical_jn(u, k * xi) * Pi(nA, lA, nu, k) * Pi(nB, lB, nu, k)).sum())
            check(f"D^{u} from shifted functions, {nA}{lA} {nB}{lB}", res, ref, 1e-10)


def coupled(j, L, l, S, J, M):
    """components (ml, MS, ML) of |[(l S) j, L] J M>"""
    out = {}
    for ml in range(-l, l + 1):
        for MS in range(-S, S + 1):
            ML = M - ml - MS
            if abs(ML) <= L and abs(ml + MS) <= j:
                a = cg(l, ml, S, MS, j, ml + MS) * cg(j, ml + MS, L, ML, J, M)
                if a:
                    out[(ml, MS, ML)] = a
    return out


def elementC(l, m, u, mu, lp, mp):
    return (-1) ** (l - m) * threej(l, u, lp, -m, mu, mp) * redC(l, u, lp)


def test_angular():
    val, ref = [], []
    for (lA, jA, LA, lB, jB, LB, S, J, u) in [(1, 2, 1, 1, 1, 1, 1, 1, 2), (2, 1, 1, 0, 1, 1, 1, 2, 2), (2, 3, 2, 2, 2, 2, 1, 2, 2),
                                              (1, 1, 2, 2, 2, 1, 1, 1, 1), (1, 1, 1, 1, 1, 1, 0, 2, 2), (2, 2, 3, 3, 2, 2, 1, 3, 3)]:
        A, B = coupled(jA, LA, lA, S, J, J), coupled(jB, LB, lB, S, J, J)
        ref.append(sum(a * b * sum((-1) ** mu * elementC(lA, ka[0], u, mu, lB, kb[0]) * elementC(LA, ka[2], u, -mu, LB, kb[2])
                                   for mu in range(-u, u + 1))
                       for (ka, a), (kb, b) in itertools.product(A.items(), B.items()) if ka[1] == kb[1]))
        s = 0
        for Lam in range(0, 8):
            XA = (-1) ** (jA + Lam + S + LA) * math.sqrt((2 * Lam + 1) * (2 * jA + 1)) * safe6(jA, LA, J, Lam, S, lA)
            XB = (-1) ** (jB + Lam + S + LB) * math.sqrt((2 * Lam + 1) * (2 * jB + 1)) * safe6(jB, LB, J, Lam, S, lB)
            if XA * XB:
                s += XA * XB * (-1) ** (lB + LA + Lam) * safe6(Lam, LA, lA, u, lB, LB)
        val.append(s * redC(lA, u, lB) * redC(LA, u, LB))
    check("angular factor of n(p)", val, ref, 1e-12)


def safe6(a, b, c, d, e, f):
    def tri(x, y, z):
        return abs(x - y) <= z <= x + y
    return sixj(a, b, c, d, e, f) if tri(a, b, c) and tri(a, e, f) and tri(d, b, f) and tri(d, e, c) else 0.0


def test_wigner():
    """relative and c.o.m. functions l = L = 1 (S = 0) and a function f(rho) on one side"""
    nu, J = 0.5, 1
    lA = lB = LA = LB = 1
    f = lambda r: np.exp(-0.3 * r * r) * (1 + r * r)
    x, y = 1.3, 0.9
    xi, eta = x / math.sqrt(2), y / math.sqrt(2)
    r, wr = leg(40, 0, 11)
    c, wc = leg(36, -1, 1)
    nph = 12
    ph = 2 * np.pi * np.arange(nph) / nph
    rg, cg_, pg = np.meshgrid(r, c, ph, indexing="ij")
    w3 = (np.einsum("i,j->ij", wr * r * r, wc)[..., None] * np.ones(nph) * 2 * np.pi / nph).ravel()
    st = np.sqrt(1 - cg_ ** 2)
    rho = np.stack([rg * st * np.cos(pg), rg * st * np.sin(pg), rg * cg_], -1).reshape(-1, 3)
    rm, tm, pm = angles(rho - [0, 0, xi / 2])
    rp, tp, pp = angles(rho + [0, 0, xi / 2])

    # direct: average over the direction of y (polar angle; the azimuth from rotational invariance about z after the average over M)
    ce, we = leg(14, -1, 1)
    direct = 0
    states = [coupled(1, 1, 1, 0, J, M) for M in range(-J, J + 1)]
    for t, wt in zip(ce, we):
        phase = np.exp(1j * eta * (rho @ np.array([math.sqrt(1 - t * t), 0, t])))
        rel, cm = {}, {}
        for a, b in itertools.product((-1, 0, 1), repeat=2):
            ang = np.conj(sph_harm_y(1, a, tm, pm)) * sph_harm_y(1, b, tp, pp) * R(0, 1, nu, rm) * R(0, 1, nu, rp) * phase * w3
            cm[a, b] = ang.sum()
            rel[a, b] = (ang * f(rm)).sum()
        for A in states:
            for (ka, a), (kb, b) in itertools.product(A.items(), A.items()):
                direct += wt / 2 / (2 * J + 1) * a * b * rel[ka[0], kb[0]] * cm[ka[2], kb[2]]

    # eq:Q and eq:wfinal
    wm = 2 * np.pi * np.outer(wr * r * r, wc)
    rr, cc = np.meshgrid(r, c, indexing="ij")
    v = np.stack([rr * np.sqrt(1 - cc ** 2), 0 * rr, rr * cc], -1)
    qm, um, _ = angles(v - [0, 0, xi / 2])
    qp, up, _ = angles(v + [0, 0, xi / 2])
    th = np.arccos(cc)
    prod = R(0, 1, nu, qm) * R(0, 1, nu, qp)
    funcs = [(t, q) for q in range(3) for t in range((2 - q) // 2 + 1)]
    total = 0
    for m in range(0, 3):
        for K in range(m, 3):
            SK = (-1) ** (1 + 1 + J) * sixj(J, 1, 1, K, 1, 1) / (2 * K + 1)
            g = prod * rank(1, 1, K, m, um, up)
            e = {(t, q): (wm * g * R(t, q, 2 * nu, rr) * sph_harm_y(q, m, th, 0).real).sum() for t, q in funcs if q >= m}
            for (t, q), (k, b) in itertools.product(e, e):
                chi = (wr * r * r * R(k, b, 2 * nu, r) * spherical_jn(b, eta * r)).sum()
                integral = (wm * f(qm) * R(t, q, 2 * nu, rr) * sph_harm_y(q, m, th, 0).real * sph_harm_y(b, m, th, 0).real
                            * spherical_jn(b, eta * rr)).sum()
                total += 4 * np.pi * (2 - (m == 0)) * (-1) ** b * chi * SK * (-1) ** (LA + LB + K) * e[t, q] * e[k, b] * integral
    check("Wigner distribution, F(x,y) for p waves", [total, 0], [direct.real, direct.imag], 1e-8)


def test_vector():
    nu = 0.7
    r, wr = leg(200, 0, 16)
    h = 1e-4
    val, ref = [], []
    for n, l in itertools.product(range(4), range(4)):
        for npr in range(4):
            val.append(math.sqrt(nu) * (wr * r ** 3 * R(npr, l + 1, nu, r) * R(n, l, nu, r)).sum())
            ref.append(math.sqrt(n + l + 1.5) if npr == n else -math.sqrt(n) if npr == n - 1 else 0)
    check("radial matrix elements of r", val, ref, 1e-11)
    check("reduced elements of C_1", [redC(l + 1, 1, l) for l in range(5)] + [redC(l - 1, 1, l) for l in range(1, 5)],
          [math.sqrt(l + 1) for l in range(5)] + [-math.sqrt(l) for l in range(1, 5)], 1e-13)
    # gradient: d/dz of R_l Y_l0 on a three-dimensional grid
    c, wc = leg(20, -1, 1)
    rr, cc = np.meshgrid(r, c, indexing="ij")
    w = 2 * np.pi * np.outer(wr * r * r, wc)
    s = rr * np.sqrt(1 - cc ** 2)

    def psi(n, l, z):
        q = np.sqrt(s * s + z * z)
        return R(n, l, nu, q) * sph_harm_y(l, 0, np.arccos(z / q), 0).real
    val, ref = [], []
    for n, l, npr, lp in [(0, 0, 1, 1), (1, 1, 0, 2), (1, 1, 1, 0), (2, 2, 1, 1), (0, 2, 0, 3)]:
        z = rr * cc
        dz = (8 * (psi(n, l, z + h) - psi(n, l, z - h)) - psi(n, l, z + 2 * h) + psi(n, l, z - 2 * h)) / (12 * h)
        ref.append((w * psi(npr, lp, z) * dz).sum())
        du = (8 * (R(n, l, nu, r + h) - R(n, l, nu, r - h)) - R(n, l, nu, r + 2 * h) + R(n, l, nu, r - 2 * h)) / (12 * h)
        u, up = R(n, l, nu, r), R(npr, lp, nu, r)
        red = math.sqrt(l + 1) * (wr * r * r * up * (du - l / r * u)).sum() if lp == l + 1 \
            else -math.sqrt(l) * (wr * r * r * up * (du + (l + 1) / r * u)).sum()
        val.append((-1) ** lp * threej(lp, 1, l, 0, 0, 0) * red)
    check("gradient formula", val, ref, 1e-8)
    # coupling of the vector on the relative motion with the spin
    val, ref = [], []
    for lA, jA, lB, jB, S in [(1, 1, 0, 1, 1), (1, 2, 2, 3, 1), (2, 2, 1, 1, 1), (1, 1, 2, 2, 0)]:
        ref.append(sum(cg(lA, 0 - MS, S, MS, jA, 0) * cg(lB, 0 - MS, S, MS, jB, 0) * elementC(lA, -MS, 1, 0, lB, -MS)
                       for MS in range(-S, S + 1) if abs(MS) <= min(lA, lB)))
        ref.append(sum(cg(lA, 1 - MS, S, MS, jA, 1) * cg(lB, 1 - MS, S, MS, jB, 1) * elementC(lA, 1 - MS, 1, 0, lB, 1 - MS)
                       for MS in range(-S, S + 1) if abs(1 - MS) <= min(lA, lB)))
        red = (-1) ** (lA + S + jB + 1) * math.sqrt((2 * jA + 1) * (2 * jB + 1)) * sixj(lA, jA, S, jB, lB, 1) * redC(lA, 1, lB)
        val += [(-1) ** (jA - m) * threej(jA, 1, jB, -m, 0, m) * red for m in (0, 1)]
    check("coupling of a vector with the spin", val, ref, 1e-12)


def test_twobody():
    """Appendix on the two-body distributions: sum over the external states, integral over P, spin of nucleon 2."""
    val, ref = [], []       # 3j symbols take half-integers here: doubled j as odd numbers
    for ja, jc in [(1, 1), (1, 3), (3, 3), (3, 5)]:
        a, c = Sym(ja) / 2, Sym(jc) / 2
        for u, up, mu in [(1, 1, 0), (1, 1, 1), (2, 2, 1), (1, 2, 1)]:
            tot = 0
            for ma2 in range(-ja, ja + 1, 2):
                ma = Sym(ma2) / 2
                mc = ma - mu
                if abs(mc) > c:
                    continue
                tot += ((-1) ** int(a - ma + c - mc) * float(wigner_3j(a, u, c, -ma, mu, mc))
                        * float(wigner_3j(c, up, a, -mc, -mu, ma)))
            triangle = abs(ja - jc) <= 2 * u <= ja + jc
            val.append(tot)
            ref.append(-(-1) ** (int(a + c) + mu) / (2 * u + 1) if u == up and triangle else 0.)
    check("exchange term: sum over m_alpha, m_gamma", val, ref, 1e-12)

    nu, k, x = 0.4, 0.8, 1.3
    p, w = leg(120, 0., 7.)
    c, wc = leg(60, -1., 1.)
    P, C = np.meshgrid(p, c, indexing="ij")
    val, ref = [], []       # integral over p3 at fixed k, p2 = p3 + 2k
    for n, lam in [(0, 0), (1, 0), (0, 1), (0, 2), (1, 2)]:
        rad = R(n, lam, 2. / nu, p)     # momentum-space function with parameter nu/2
        p2 = np.sqrt(P ** 2 + 4 * k * k + 4 * P * k * C)
        leg_l = np.polynomial.legendre.legval((P + 2 * k * C) / p2, [0] * lam + [1])
        val.append(2 * math.pi * np.einsum("i,j,ij->", w * p ** 2 * rad, wc, spherical_jn(lam, p2 * x) * leg_l))
        ref.append(4 * math.pi * spherical_jn(0, 2 * k * x) * np.sum(w * p ** 2 * rad * spherical_jn(lam, p * x)))
    check("integral over P", val, ref, 1e-10)

    h = Sym(1) / 2
    val, ref = [], []       # <S||sigma(2)||S'> from <S m|sigma_z(2)|S' m>
    for S in (0, 1):
        for Sp in (0, 1):
            red = (-1) ** S * math.sqrt(6 * (2 * S + 1) * (2 * Sp + 1)) * float(wigner_6j(h, S, h, Sp, h, 1))
            for m in range(-min(S, Sp), min(S, Sp) + 1):
                direct = sum(float(clebsch_gordan(h, h, S, m - s, s, m) * clebsch_gordan(h, h, Sp, m - s, s, m)) * float(2 * s)
                             for s in (h, -h) if abs(m - s) <= h)
                val.append((-1) ** (S - m) * threej(S, 1, Sp, -m, 0, m) * red)
                ref.append(direct)
    check("reduced element of sigma(2)", val, ref, 1e-12)


def test_spin_element():
    """C_u0 sigma_q(2) between coupled relative states: coupling to rank k and Wigner-Eckart (eq:app_Cusigma, eq:app_relmespin)"""
    h = Sym(1) / 2

    def spin(S, m, q, Sp, mp):          # <S m|sigma_q(2)|S' mp>, spherical components, from single spins
        total = 0.
        for m1 in (h, -h):
            a, b = m - m1, mp - m1
            if abs(a) != h or abs(b) != h or a - b != q:
                continue
            one = float(2 * a) if q == 0 else -q * math.sqrt(2)
            total += cg(h, m1, h, a, S, m) * cg(h, m1, h, b, Sp, mp) * one
        return total

    val, ref = [], []
    for l, S, lp, Sp, u in [(0, 1, 0, 0, 0), (1, 1, 1, 1, 0), (1, 1, 0, 0, 1), (2, 1, 1, 1, 1), (1, 1, 1, 0, 2), (2, 0, 2, 1, 2), (1, 1, 2, 1, 3)]:
        sig = (-1) ** S * math.sqrt(6 * (2 * S + 1) * (2 * Sp + 1)) * float(wigner_6j(h, S, h, Sp, h, 1))
        for j, jp in itertools.product(range(abs(l - S), l + S + 1), range(abs(lp - Sp), lp + Sp + 1)):
            for q, mA in itertools.product((-1, 0, 1), range(-j, j + 1)):
                mB = mA - q
                if abs(mB) > jp:
                    continue
                direct = 0.
                for ml in range(-min(l, lp), min(l, lp) + 1):
                    if abs(mA - ml) <= S and abs(mB - ml) <= Sp:
                        direct += (cg(l, ml, S, mA - ml, j, mA) * cg(lp, ml, Sp, mB - ml, jp, mB)
                                   * (-1) ** (l - ml) * threej(l, u, lp, -ml, 0, ml) * redC(l, u, lp) * spin(S, mA - ml, q, Sp, mB - ml))
                ref.append(direct)
                val.append(sum(cg(u, 0, 1, q, k, q) * (-1) ** (j - mA) * threej(j, k, jp, -mA, q, mB)
                               * math.sqrt((2 * j + 1) * (2 * jp + 1) * (2 * k + 1)) * float(ninej(l, lp, u, S, Sp, 1, j, jp, k))
                               * redC(l, u, lp) * sig
                               for k in range(max(abs(u - 1), abs(j - jp), abs(q)), min(u + 1, j + jp) + 1)))
    check("C_u0 sigma_q(2) coupled to rank k", val, ref, 1e-12)


def test_centre_of_mass():
    """Removal of the c.o.m. motion from n2 (eq:app_square, eq:app_Fint)."""
    rng = np.random.default_rng(3)
    nu, A = 0.4, 5
    nup = nu * (1 - 1 / A)
    val, ref = [], []
    for x, y, p2, p3 in rng.normal(size=(5, 4, 3)):
        r = y - x / (A - 1)
        val += [-nu / 4 * y @ y + nu / (4 * A) * (x + y) @ (x + y), p2 @ x + p3 @ y]
        ref += [-nup / 4 * r @ r + nu * x @ x / (4 * (A - 1)), (p2 + p3 / (A - 1)) @ x + p3 @ r]
    check("c.o.m. motion: completed square and phase", val, ref, 1e-13)

    # the shifted function is a finite sum of HO functions with nu'/2 and Legendre polynomials
    legval = np.polynomial.legendre.legval
    x = 1.7
    rr, wr = leg(120, 0., 16.)
    c, wc = leg(20, -1., 1.)
    val, ref = [], []
    for n, lam in [(0, 0), (1, 1), (0, 2), (1, 2)]:
        def g(r, c):
            along = r * c + x / (A - 1)
            y = np.sqrt(r * r + 2 * r * c * x / (A - 1) + (x / (A - 1)) ** 2)
            return legval(along / y, [0] * lam + [1]) * R(n, lam, nu / 2, y) * np.exp(nu * (x * x + 2 * x * along + y * y) / (4 * A))
        grid = g(rr[:, None], c[None, :])
        r0, c0 = 1.3, 0.35
        total = 0.
        for mu in range(2 * n + lam + 1):
            for m in range((2 * n + lam - mu) // 2 + 1):
                coefficient = np.einsum("i,j,ij->", wr * rr ** 2 * R(m, mu, nup / 2, rr), wc * legval(c, [0] * mu + [1]) * (mu + 0.5), grid)
                total += coefficient * R(m, mu, nup / 2, r0) * legval(c0, [0] * mu + [1])
        val.append(total)
        ref.append(g(r0, c0))
    check("c.o.m. motion: finite expansion of the shifted function", val, ref, 1e-11)


def test_koltun():
    """Two distinguishable particles, M = hbar = 1, H = P^2/4 + p^2 + w0^2 r^2/4 (r = r1 - r2). At rest the residual
    nucleus is one particle with energy p^2/2: E = S = |E_0| (no potential energy left), recoil p^2/2."""
    w0 = 1.3
    E0 = 1.5 * w0           # relative oscillator: reduced mass 1/2, frequency w0
    T = E0 / 2              # virial theorem: kinetic energy, sum over both particles
    A = 2
    removal = -E0           # E of eq:app_koltun: energy of the residual nucleus at rest minus E0, for each particle
    check("energy sum rule, two particles", 0.5 * ((A - 2) / (A - 1) * T - A * removal), E0, 1e-14)


def solid(n, l, m):
    """The oscillator state |n l m> as a polynomial in the creation operators (x, y, z): {(i, j, k): coefficient}; the radial function is positive at small r."""
    out = {}
    for p in range(l + 1):  # solid harmonic: sum over p, q, s with p - q = m, p + q + s = l
        q = p - m
        s = l - p - q
        if q < 0 or s < 0:
            continue
        c = math.sqrt(math.factorial(l + m) * math.factorial(l - m)) / (math.factorial(p) * math.factorial(q) * math.factorial(s))
        for i, j in itertools.product(range(p + 1), range(q + 1)):  # (-(x+iy)/2)^p ((x-iy)/2)^q z^s
            f = c * (-0.5) ** p * 0.5 ** q * math.comb(p, i) * math.comb(q, j) * 1j ** i * (-1j) ** j
            key = (p + q - i - j, i + j, s)
            out[key] = out.get(key, 0) + f
    for _ in range(n):  # -(a+.a+)
        new = {}
        for (i, j, k), c in out.items():
            for key in ((i + 2, j, k), (i, j + 2, k), (i, j, k + 2)):
                new[key] = new.get(key, 0) - c
        out = new
    norm = math.sqrt(sum(abs(c) ** 2 * math.prod(map(math.factorial, k)) for k, c in out.items()))
    return {k: c / norm for k, c in out.items()}


def relative(f, g):
    """The product f(nucleon 1) g(nucleon 2) as a polynomial in the operators of the relative and the c.o.m. motion."""
    out = {}
    for (k1, c1), (k2, c2) in itertools.product(f.items(), g.items()):
        axes = []
        for a, b in zip(k1, k2):  # ((R+r)/sqrt2)^a ((R-r)/sqrt2)^b
            axis = {}
            for i, j in itertools.product(range(a + 1), range(b + 1)):
                axis[i + j] = axis.get(i + j, 0) + math.comb(a, i) * math.comb(b, j) * (-1) ** j * 0.5 ** ((a + b) / 2)
            axes.append([(r, a + b - r, c) for r, c in axis.items()])
        for x, y, z in itertools.product(*axes):
            key = (x[0], y[0], z[0], x[1], y[1], z[1])
            out[key] = out.get(key, 0) + c1 * c2 * x[2] * y[2] * z[2]
    return out


def test_norms():
    """Norms of the LCA and the terms with the operator outside the correlated pair: a Slater determinant of 4 nucleons in 5 orbitals written out."""
    A, size = 4, 5
    rng = np.random.default_rng(1)
    omega = rng.normal(size=(size, size))
    omega += omega.T
    L = rng.normal(size=(size,) * 4)          # <ab|L|cd>, symmetric in the nucleons and hermitian
    L = L + L.transpose(1, 0, 3, 2)
    L = L + L.transpose(2, 3, 0, 1)
    phi = np.zeros((size,) * A)
    for p in itertools.permutations(range(A)):
        phi[p] = np.linalg.det(np.eye(A)[list(p)]) / math.sqrt(math.factorial(A))

    def one(k, f):
        return np.moveaxis(np.tensordot(omega, f, axes=(1, k)), 0, k)

    def two(i, j, f):
        return np.moveaxis(np.tensordot(L, f, axes=((2, 3), (i, j))), (0, 1), (i, j))
    pairs = list(itertools.combinations(range(A), 2))
    correlated = {p: two(*p, phi) for p in pairs}
    outside = sum((phi * one(k, correlated[p])).sum() for p in pairs for k in range(A) if k not in p)
    norm = sum((phi * f).sum() for f in correlated.values())

    occ = L[:A, :A, :A, :A]
    C = 0.5 * (np.einsum("ijij", occ) - np.einsum("ijji", occ))
    Chh = np.einsum("ajbj->ab", occ) - np.einsum("ajjb->ab", occ)
    check("norms: C from pairs of orbitals", norm, C, 1e-12)
    check("norms: operator outside the correlated pair", outside, (np.diag(omega)[:A] * (C - np.diag(Chh))).sum()
          - sum(omega[h, i] * Chh[i, h] for h in range(A) for i in range(A) if i != h), 1e-12)
    check("norms: C - C_hh from the pairs without h", C - np.diag(Chh), [sum(occ[i, j, i, j] - occ[i, j, j, i] for i, j in pairs if h not in (i, j)) for h in range(A)], 1e-12)
    check("norms: sum of C_hh", np.trace(Chh), 2 * C, 1e-12)
    # unit operator: measured nucleons in the pair; measured pairs that share one or two nucleons with it
    check("norms: one-body", sum(len(p) * (phi * correlated[p]).sum() for p in pairs), 2 * C, 1e-12)
    check("norms: two-body", sum((phi * correlated[p]).sum() for p in pairs for q in pairs if set(p) & set(q)), (2 * A - 3) * C, 1e-12)


def test_pair_states():
    h = 0.5
    solids = {}

    def orbital(n, l, m):
        if (n, l, m) not in solids:
            solids[n, l, m] = solid(n, l, m)
        return solids[n, l, m]

    brackets = {}

    def bracket(r, c, o1, o2):
        """<n l ml, N L ML | n1 l1 m1, n2 l2 m2>"""
        key = (r, c, o1, o2)
        if key not in brackets:
            pair = relative(orbital(*o1), orbital(*o2))
            total = 0
            for (k1, c1), (k2, c2) in itertools.product(orbital(*r).items(), orbital(*c).items()):
                total += np.conj(c1 * c2) * pair.get(k1 + k2, 0) * math.prod(map(math.factorial, k1 + k2))
            brackets[key] = total.real
        return brackets[key]

    def moshinsky(n, l, N, L, o1, o2, Lam):
        return sum(cg(l, m, L, Lam - m, Lam, Lam) * cg(o1[1], m1, o2[1], Lam - m1, Lam, Lam)
                   * bracket((n, l, m), (N, L, Lam - m), (*o1, m1), (*o2, Lam - m1))
                   for m in range(-l, l + 1) if abs(Lam - m) <= L for m1 in range(-o1[1], o1[1] + 1) if abs(Lam - m1) <= o2[1])

    def states(E):
        for S, n, l in itertools.product((0, 1), range(E // 2 + 1), range(E + 1)):
            for N in range((E - 2 * n - l) // 2 + 1 if 2 * n + l <= E else 0):
                for j in range(abs(l - S), l + S + 1):
                    yield n, l, S, j, N, E - 2 * n - l - 2 * N, (l + S + 1) % 2

    def coefficient(a, s1, t1, s2, t2, J):
        """eq:RJ"""
        n, l, S, j, N, L, T = a
        (n1, l1, j1), (n2, l2, j2) = s1, s2
        total = 0
        for Lam in range(max(abs(l - L), abs(l1 - l2), abs(J - S)), min(l + L, l1 + l2, J + S) + 1):
            total += ((-1) ** (j + Lam + S + L) * math.sqrt((2 * j1 + 1) * (2 * j2 + 1) * (2 * S + 1) * (2 * Lam + 1) * (2 * Lam + 1) * (2 * j + 1))
                      * ninej(l1, h, j1, l2, h, j2, Lam, S, J) * safe6(j, L, J, Lam, S, l) * moshinsky(n, l, N, L, (n1, l1), (n2, l2), Lam))
        return math.sqrt(2) * cg(h, t1, h, t2, T, t1 + t2) * total

    def product(a, mA, MA, s1, m1, t1, s2, m2, t2):
        """<a; mA MA | (s1 m1 t1)(s2 m2 t2)>, product of two orbitals without antisymmetrization"""
        n, l, S, j, N, L, T = a
        (n1, l1, j1), (n2, l2, j2) = s1, s2
        total = 0
        for v1, v2 in itertools.product((h, -h), (h, -h)):
            MS, k1, k2 = v1 + v2, m1 - v1, m2 - v2
            if abs(MS) <= S and abs(k1) <= l1 and abs(k2) <= l2 and abs(mA - MS) <= l and mA - MS + MA == k1 + k2:
                total += (cg(l, mA - MS, S, MS, j, mA) * cg(h, v1, h, v2, S, MS) * cg(l1, k1, h, v1, j1, m1) * cg(l2, k2, h, v2, j2, m2)
                          * bracket((n, l, int(mA - MS)), (N, L, MA), (n1, l1, int(k1)), (n2, l2, int(k2))))
        return total * cg(h, t1, h, t2, T, t1 + t2)

    val, ref, norm, one, plus, minus, summed, strength, mixed = ([] for _ in range(9))
    shells = [((0, 0, h), (0, 1, 1 + h)), ((0, 1, h), (0, 1, 1 + h)), ((0, 1, 1 + h), (0, 1, 1 + h)), ((0, 0, h), (1, 0, h))]
    for s1, s2 in shells:
        E = 2 * s1[0] + s1[1] + 2 * s2[0] + s2[1]
        Js = range(int(abs(s1[2] - s2[2])), int(s1[2] + s2[2]) + 1)
        for t1, t2 in ((h, -h), (-h, h), (h, h)):
            basis = [a for a in states(E) if a[6] or t1 != t2]
            R = {(a, J): coefficient(a, s1, t1, s2, t2, J) if abs(a[3] - a[5]) <= J <= a[3] + a[5] else 0. for a in basis for J in Js}
            for J in Js:  # norm of the coupled state: 1; two like nucleons in one shell: 2 or 0
                norm.append(sum(R[a, J] ** 2 for a in basis))
                one.append(1. if s1 != s2 or t1 != t2 else 1. + (-1) ** J)
            for a in basis:  # interchange of the charges: the same coefficients times (-)^(T+1)
                for J in Js:
                    if R[a, J] and t1 != t2:
                        plus.append(coefficient(a, s1, t2, s2, t1, J))
                        minus.append((-1) ** (a[6] + 1) * R[a, J])
            if s1 == s2:
                mixed += [R[a, J] * R[b, J] for a, b, J in itertools.product(basis, basis, Js) if a[6] != b[6]]
            C = {}
            for a in basis:
                for m1, m2 in itertools.product(np.arange(-s1[2], s1[2] + 1), np.arange(-s2[2], s2[2] + 1)):
                    M = m1 + m2
                    for MA in range(-a[5], a[5] + 1):
                        if abs(M - MA) <= a[3]:
                            direct = (product(a, M - MA, MA, s1, m1, t1, s2, m2, t2) - product(a, M - MA, MA, s2, m2, t2, s1, m1, t1)) / math.sqrt(2)
                            C[a, M - MA, MA, m1, m2] = direct
                            val.append(sum(cg(s1[2], m1, s2[2], m2, J, M) * cg(a[3], M - MA, a[5], MA, J, M) * R[a, J] for J in Js if abs(M) <= J and R[a, J]))
                            ref.append(direct)
            if s1[1] + s2[1] <= 1:  # eq:app_sdef against eq:sJ, weight 1
                for a, b, J in itertools.product(basis, basis, Js):
                    if R[a, J] and R[b, J]:
                        total = 0
                        for M, MA, MB in itertools.product(range(-J, J + 1), range(-a[5], a[5] + 1), range(-b[5], b[5] + 1)):
                            if abs(M - MA) <= a[3] and abs(M - MB) <= b[3]:
                                V = sum(C.get((a, M - MA, MA, m1, M - m1), 0) * C.get((b, M - MB, MB, m1, M - m1), 0) for m1 in np.arange(-s1[2], s1[2] + 1))
                                total += V * cg(a[3], M - MA, a[5], MA, J, M) * cg(b[3], M - MB, b[5], MB, J, M)
                        summed.append(total)
                        strength.append((2 * J + 1) * R[a, J] * R[b, J])
    check("pair states: coefficients R_J against the orbitals written out", val, ref, 1e-12)
    check("pair states: norm 1, for like nucleons in one shell 2 or 0", norm, one, 1e-12)
    check("pair states: interchange of the charges gives (-)^(T+1)", plus, minus, 1e-12)
    check("pair states: 1 + products with different T, proton and neutron in one shell", 1 + np.array(mixed), np.ones(len(mixed)), 1e-12)
    check("pair states: strengths from the sums over all projections", summed, strength, 1e-12)

    # eq:app_Gamma without correlation functions (D^u without the subtraction), against the matrix elements of the two orbitals
    nu = 0.4
    p, wp = leg(60, 0, 6)
    c, wc = leg(40, -1, 1)
    theta = np.arccos(c)

    def one(s1, m1, s2, m2, x):
        """<s1 m1|exp(i x p_z)|s2 m2>"""
        if m1 != m2:
            return 0.
        (n1, l1, j1), (n2, l2, j2) = s1, s2
        angular = sum(cg(l1, m1 - v, h, v, j1, m1) * cg(l2, m1 - v, h, v, j2, m1) * sph_harm_y(l1, int(m1 - v), theta, 0).real * sph_harm_y(l2, int(m1 - v), theta, 0).real
                      for v in (h, -h) if abs(m1 - v) <= min(l1, l2))
        return 1j ** (l1 - l2) * 2 * np.pi * ((wp * p * p * Pi(n1, l1, nu, p) * Pi(n2, l2, nu, p)) @ np.exp(1j * x * np.outer(p, c)) @ (wc * angular))

    def radial(u, x, n1, l1, n2, l2):
        return (wp * p * p * spherical_jn(u, p * x / math.sqrt(2)) * Pi(n1, l1, nu, p) * Pi(n2, l2, nu, p)).sum()

    def centre(NA, LA, NB, LB, MA, x):
        return sum(1j ** (LA - LB + v) * (2 * v + 1) * (-1) ** (LA - MA) * threej(LA, v, LB, -MA, 0, MA) * redC(LA, v, LB) * radial(v, x, NA, LA, NB, LB)
                   for v in range(abs(LA - LB), LA + LB + 1, 2))

    def relative_part(a, b, mA, x):
        (nA, lA, S, jA), (nB, lB, _, jB) = a[:4], b[:4]
        return sum((-1) ** (jA - mA) * threej(jA, u, jB, -mA, 0, mA) * 1j ** (lA - lB - u) * (2 * u + 1) * (-1) ** (lA + S + jB + u)
                   * math.sqrt((2 * jA + 1) * (2 * jB + 1)) * safe6(lA, jA, S, jB, lB, u) * redC(lA, u, lB) * radial(u, x, nA, lA, nB, lB)
                   for u in range(abs(lA - lB), lA + lB + 1, 2) if abs(jA - jB) <= u <= jA + jB)

    val, ref = [], []
    x = 1.3
    for al, ga, be in [((0, 1, 1 + h), (0, 1, h), (0, 0, h)), ((0, 1, 1 + h), (0, 0, h), (0, 1, h)), ((0, 1, h), (0, 1, h), (0, 1, 1 + h))]:
        quanta = [2 * s[0] + s[1] + 2 * be[0] + be[1] for s in (al, ga)]
        for ta, tb, t2 in ((h, h, h), (h, -h, h), (h, -h, -h)):
            coefficients = []
            for s, E in zip((al, ga), quanta):
                found = {}
                for a in states(E):
                    if a[6] or ta != tb:
                        for J in range(max(abs(a[3] - a[5]), int(abs(s[2] - be[2]))), min(a[3] + a[5], int(s[2] + be[2])) + 1):
                            found[a, J] = coefficient(a, s, ta, be, tb, J)
                coefficients.append(found)
            for m in (h,):
                total = expected = 0
                for mb in np.arange(-be[2], be[2] + 1):
                    uncoupled = []
                    for s, found in zip((al, ga), coefficients):
                        C = {}
                        for (a, J), RJ in found.items():
                            for MA in range(-a[5], a[5] + 1):
                                mA = int(m + mb) - MA
                                if RJ and abs(mA) <= a[3] and abs(m + mb) <= J:
                                    C[a, mA, MA] = C.get((a, mA, MA), 0) + cg(s[2], m, be[2], mb, J, m + mb) * cg(a[3], mA, a[5], MA, J, m + mb) * RJ
                        uncoupled.append(C)
                    for ((a, mA, MA), CA), ((b, mB, MB), CB) in itertools.product(uncoupled[0].items(), uncoupled[1].items()):
                        if a[2] == b[2] and mA == mB and MA == MB and abs(CA * CB) > 1e-14:
                            isospin = 1. if ta == tb else 0.5 if a[6] == b[6] else -t2
                            total += CA * CB * isospin * relative_part(a, b, mA, x) * centre(a[4], a[5], b[4], b[5], MA, x)
                    A, G, B = (al, m, ta), (ga, m, ta), (be, mb, tb)
                    same = lambda u, v: float(u == v)
                    act = lambda u, v: one(u[0], u[1], v[0], v[1], x) if u[2] == v[2] == t2 else 0.
                    expected += 0.5 * (same(A, G) * act(B, B) - same(A, B) * act(B, G) - same(B, G) * act(A, B) + same(B, B) * act(A, G))
                val += [total.real, total.imag] if total else [0., 0.]
                ref += [complex(expected).real, complex(expected).imag]
    check("three-body part: relative times c.o.m. matrix elements against the orbitals", val, ref, 1e-10)

    # eq:app_GammaJ: the same with the multipoles u and v coupled to lambda, projected on every lambda
    def rel_reduced(a, b, u):
        (nA, lA, S, jA), (nB, lB, _, jB) = a[:4], b[:4]
        if (lA + u + lB) % 2 or not abs(jA - jB) <= u <= jA + jB:
            return 0.
        return (1j ** (lA - lB - u) * (2 * u + 1) * (-1) ** (lA + S + jB + u) * math.sqrt((2 * jA + 1) * (2 * jB + 1)) * safe6(lA, jA, S, jB, lB, u)
                * redC(lA, u, lB) * radial(u, x, nA, lA, nB, lB))

    def cm_reduced(a, b, v):
        return 1j ** (a[5] - b[5] + v) * (2 * v + 1) * redC(a[5], v, b[5]) * radial(v, x, a[4], a[5], b[4], b[5]) if (a[5] + v + b[5]) % 2 == 0 else 0.

    val, ref = [], []
    for al, ga, be in [((0, 1, 1 + h), (0, 1, h), (0, 0, h)), ((0, 1, 1 + h), (0, 1, 1 + h), (0, 1, h)), ((0, 1, 1 + h), (0, 0, h), (0, 1, h))]:
        quanta = [2 * s[0] + s[1] + 2 * be[0] + be[1] for s in (al, ga)]
        for ta, tb, t2 in ((h, h, h), (h, -h, h)):
            found = []
            for s, E in zip((al, ga), quanta):
                found.append({(a, J): RJ for a in states(E) if a[6] or ta != tb
                              for J in range(max(abs(a[3] - a[5]), int(abs(s[2] - be[2]))), min(a[3] + a[5], int(s[2] + be[2])) + 1)
                              for RJ in [coefficient(a, s, ta, be, tb, J)] if abs(RJ) > 1e-14})
            for lam in range(int(abs(al[2] - ga[2])), int(al[2] + ga[2]) + 1):
                direct = 0
                for m in np.arange(-min(al[2], ga[2]), min(al[2], ga[2]) + 1):
                    for mb in np.arange(-be[2], be[2] + 1):
                        A, G, B = (al, m, ta), (ga, m, ta), (be, mb, tb)
                        direct += (-1) ** int(al[2] - m) * threej(al[2], lam, ga[2], -m, 0, m) * 0.5 * (
                            same(A, G) * act(B, B) - same(A, B) * act(B, G) - same(B, G) * act(A, B) + same(B, B) * act(A, G))
                total = 0
                for ((a, J), RA), ((b, K), RB) in itertools.product(found[0].items(), found[1].items()):
                    if a[2] != b[2] or not abs(J - K) <= lam <= J + K:
                        continue
                    isospin = 1. if ta == tb else 0.5 if a[6] == b[6] else -t2
                    inner = sum(cg(u, 0, v, 0, lam, 0) * ninej(a[3], b[3], u, a[5], b[5], v, J, K, lam) * rel_reduced(a, b, u) * cm_reduced(a, b, v)
                                for u in range(abs(a[3] - b[3]), a[3] + b[3] + 1) for v in range(abs(a[5] - b[5]), a[5] + b[5] + 1)
                                if abs(u - v) <= lam <= u + v and (u + v + lam) % 2 == 0)
                    total += ((-1) ** int(al[2] + be[2] + K + lam) * (2 * J + 1) * (2 * K + 1) / math.sqrt(2 * lam + 1)
                              * safe6(al[2], J, be[2], K, ga[2], lam) * RA * RB * isospin * inner)
                val += [complex(total).real, complex(total).imag]
                ref += [complex(direct).real, complex(direct).imag]
    check("three-body part: multipoles u and v coupled to lambda", val, ref, 1e-10)


def test_tensor():
    pauli = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1])]
    spin = {1: np.array([1, 0, 0, 0]), 0: np.array([0, 1, 1, 0]) / math.sqrt(2), -1: np.array([0, 0, 0, 1])}  # S = 1
    x, wx = np.polynomial.legendre.leggauss(12)
    phi = np.arange(24) * 2 * np.pi / 24
    points = [(math.acos(c), f, w * 2 * np.pi / 24) for c, w in zip(x, wx) for f in phi]

    def state(l, j, m, th, f):
        return sum(cg(l, m - s, 1, s, j, m) * sph_harm_y(l, m - s, th, f) * spin[s] for s in spin if abs(m - s) <= l)

    direct, formula, table = [], [], []
    for j in range(1, 5):
        beta = {l: math.sqrt((2 * l + 1) / (2 * j + 1)) * cg(l, 0, 1, 0, j, 0) for l in (j - 1, j, j + 1)}
        off = 6 * math.sqrt(j * (j + 1)) / (2 * j + 1)
        values = {(j - 1, j - 1): -2 * (j - 1) / (2 * j + 1), (j, j): 2, (j + 1, j + 1): -2 * (j + 2) / (2 * j + 1), (j - 1, j + 1): off, (j + 1, j - 1): off}
        for lp, l in itertools.product((j - 1, j, j + 1), repeat=2):
            total = 0
            for th, f, w in points:
                n = (math.sin(th) * math.cos(f), math.sin(th) * math.sin(f), math.cos(th))
                along = sum(a * s for a, s in zip(n, pauli))
                S12 = 3 * np.kron(along, along) - sum(np.kron(s, s) for s in pauli)
                total += w * np.vdot(state(lp, j, 1, th, f), S12 @ state(l, j, 1, th, f))
            direct.append(total)
            formula.append(2 * (l == lp) - 6 * beta[l] * beta[lp])
            table.append(values.get((lp, l), 0))
    check("tensor operator: formula against the integral over the angles", formula, direct, 1e-12)
    check("tensor operator: table against the integral over the angles", table, direct, 1e-12)


def test_spectral_cm():
    """eq:app_channel, eq:app_occupation and eq:app_modes in one dimension, where the c.o.m. of A fermions in the levels 0 ... A-1 is in the state 0 as well."""
    nu, A = 0.7, 5
    fact = math.factorial

    def phi(n, nu, p):   # normalised oscillator function in momentum space, real
        y = np.asarray(p) / np.sqrt(nu)
        return np.polynomial.hermite.hermval(y, [0] * n + [1]) * np.exp(-y * y / 2) / np.sqrt(np.sqrt(np.pi * nu) * 2. ** n * fact(n))

    x, w = np.polynomial.hermite.hermgauss(40)
    motion, wm = x * np.sqrt(A * nu) / A, w / np.sqrt(np.pi)   # P_A/A

    # one nucleon: numbers in the levels, and folding with the motion of the nucleus
    t, lam = (A - 1) / A, 1 / (A - 1)
    number = [t ** -n * sum((-lam) ** k / fact(k) * fact(n + k) / fact(n) for k in range(A - n)) for n in range(A)]
    p = np.array([0., 0.4, 1.1, 2.3])
    folded = sum(c * (wm * phi(n, nu * t, p[:, None] - motion) ** 2).sum(axis=1) for n, c in enumerate(number))
    check("c.o.m. motion: nucleons in the levels", folded, sum(phi(n, nu, p) ** 2 for n in range(A)), 1e-12)
    check("c.o.m. motion: number of nucleons", sum(number), A, 1e-12)
    check("c.o.m. motion: 16O, 0s and 0p", [4 - 12 / 15 + 12 * 16 / 15], [16], 1e-14)

    # pairs: density matrix in the products |a b> of the levels
    t, lam = (A - 2) / A, 2 / (A - 2)
    size = A * A
    rho = np.zeros((size, size))
    for a in range(A):
        for b in range(A):
            rho[a * A + b, a * A + b] += 1.
            rho[a * A + b, b * A + a] -= 1.
    lower = np.diag(np.sqrt(np.arange(1., A)), 1)
    b = (np.kron(lower, np.eye(A)) + np.kron(np.eye(A), lower)) / np.sqrt(2)
    W, power = np.zeros_like(rho), rho
    for k in range(2 * A):
        W += (-lam) ** k / fact(k) * power
        power = b @ power @ b.T
    check("c.o.m. motion: density matrix of the pairs is positive", 1 + min(0., np.linalg.eigvalsh(W)[0]), 1., 1e-12)

    y = np.linspace(-9., 9., 181) * np.sqrt(nu)
    p1, p2 = np.meshgrid(y, y, indexing="ij")

    def brackets(a, b):   # <n N|a b>, n relative, N centre of mass
        f = phi(a, nu, p1) * phi(b, nu, p2) * (y[1] - y[0]) ** 2
        return [(f * phi(a + b - N, nu, (p1 - p2) / np.sqrt(2)) * phi(N, nu, (p1 + p2) / np.sqrt(2))).sum() for N in range(a + b + 1)]
    table = {(a, b): brackets(a, b) for a in range(A) for b in range(A)}

    def at_rest(a, b, p1, p2):   # |a b> with t^(-N/2) and nu t for the c.o.m.
        return sum(c * t ** (-N / 2) * phi(a + b - N, nu, (p1 - p2) / np.sqrt(2)) * phi(N, nu * t, (p1 + p2) / np.sqrt(2)) for N, c in enumerate(table[a, b]))

    def density(p1, p2):
        f = np.array([at_rest(a, b, p1, p2) for a in range(A) for b in range(A)])
        return np.einsum("i...,ij,j...->...", f, W, f)
    q1, q2 = np.array([0.1, 0.5, -1.2, 1.6]), np.array([-0.4, 0.5, 0.3, 2.])
    before = sum(phi(a, nu, q1) ** 2 * phi(b, nu, q2) ** 2 - phi(a, nu, q1) * phi(b, nu, q1) * phi(a, nu, q2) * phi(b, nu, q2) for a in range(A) for b in range(A))
    check("c.o.m. motion: pairs", (wm * density(q1[:, None] - motion, q2[:, None] - motion)).sum(axis=1), before, 1e-10)

    # integral over the second nucleon at fixed p: A-1 times the density of one nucleon
    q = np.linspace(-9., 9., 361) * np.sqrt(nu)
    marginal = density(p[:, None], q - p[:, None] / (A - 1)).sum(axis=1) * (q[1] - q[0])
    check("c.o.m. motion: pairs and nucleons", marginal, (A - 1) * sum(c * phi(n, nu * (A - 1) / A, p) ** 2 for n, c in enumerate(number)), 1e-10)

    # |a b> as a sum of products of functions of p and q: a^+ = alpha x^+ + beta y^+ for the first nucleon, b^+ = delta y^+ for the second one
    alpha, beta, delta = np.sqrt(A / (A - 1)), 1 / np.sqrt((A - 1) * (A - 2)), np.sqrt((A - 1) / (A - 2))
    val, ref = [], []
    for a, c in ((1, 0), (2, 1), (3, 3)):
        for u, v in ((0.3, 0.8), (1.4, -0.6)):
            val.append(at_rest(a, c, u, v - u / (A - 1)))
            ref.append(sum(fact(a) / (fact(m) * fact(a - m)) * alpha ** m * beta ** (a - m) * delta ** c * np.sqrt(fact(m) * fact(a - m + c) / (fact(a) * fact(c)))
                           * phi(m, nu * (A - 1) / A, u) * phi(a - m + c, nu * (A - 2) / (A - 1), v) for m in range(a + 1)))
    check("c.o.m. motion: pair as products of functions of p and q", val, ref, 1e-10)


def test_exchange():
    """eq:exchange with the matrix element of a single nucleon in place of the pair, G = i^(l_alpha - l_gamma) R R <alpha||C||gamma>."""
    h, nu = 0.5, 0.4
    points = [(0.7, 0.4, 1.1), (1.2, 1.9, -0.6)]  # p, theta, phi of the two nucleons

    def orbital(n, l, j, m, point):
        p, theta, phi = point
        return (-1j) ** l * Pi(n, l, nu, p) * np.array([cg(l, m - v, h, v, j, m) * sph_harm_y(l, int(m - v), theta, phi) if abs(m - v) <= l else 0. for v in (h, -h)])

    def reduced(l, j, u, lp, jp):
        return (-1) ** int(l + h + jp + u) * math.sqrt((2 * j + 1) * (2 * jp + 1)) * safe6(l, j, h, jp, lp, u) * redC(l, u, lp)

    (p2, t2, f2), (p3, t3, f3) = points
    cosine = math.cos(t2) * math.cos(t3) + math.sin(t2) * math.sin(t3) * math.cos(f2 - f3)
    val, ref = [], []
    for (n, l, j), (k, lp, jp) in itertools.product([(0, 0, h), (0, 1, h), (1, 1, 1 + h), (0, 2, 2 + h), (0, 3, 3 + h)], repeat=2):
        ms = itertools.product(np.arange(-j, j + 1), np.arange(-jp, jp + 1))
        terms = 0
        for m, mp in ms:
            a2, c2, a3, c3 = (orbital(*o, point) for point in points for o in ((n, l, j, m), (k, lp, jp, mp)))
            terms += (a2.conj() @ c2) * (c3.conj() @ a3)
        ref += [complex(terms).real, complex(terms).imag]
        total = 0
        for u in range(int(abs(j - jp)), int(j + jp) + 1):
            if (l + lp + u) % 2 == 0:
                G = 1j ** (l - lp) * Pi(n, l, nu, p2) * Pi(k, lp, nu, p2) * reduced(l, j, u, lp, jp)
                total += (2 * u + 1) * np.polynomial.legendre.legval(cosine, [0] * u + [1]) * 1j ** (lp - l) * reduced(l, j, u, lp, jp) * Pi(n, l, nu, p3) * Pi(k, lp, nu, p3) * G
        total /= (4 * np.pi) ** 2
        val += [complex(total).real, complex(total).imag]
    check("exchange term: sum over the magnetic quantum numbers", val, ref, 1e-12)


if __name__ == "__main__":
    test_exchange()
    test_products()
    test_shift()
    test_angular()
    test_wigner()
    test_vector()
    test_twobody()
    test_spin_element()
    test_centre_of_mass()
    test_koltun()
    test_norms()
    test_pair_states()
    test_tensor()
    test_spectral_cm()
    print("all checks passed" if not fails else f"{fails} checks FAILED")
    sys.exit(bool(fails))
