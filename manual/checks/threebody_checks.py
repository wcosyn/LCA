#!/usr/bin/env python3
"""Checks for the section 'Three-body part: correlated pair and spectator' (manual_reorg.tex, parts/new_twobody_spectator.tex).

Needs numpy and scipy. Run: python3 threebody_checks.py [A Z file]   (exit status 1 if a check fails)
The formulas of the section are programmed as they stand there (coupled states, no triplets):
 1. without correlation operators the three-body sum is 2(A-2) times the mean field, for every k, P and angle (16O, polynomial of the
    section on closed shells);
 2. 7Li: the integrals per type of the measured pair are the numbers of the norm table.
With arguments: n2(k), hard core, a = 45, b = 25, is compared with the column '3b corr' of an output file of tbmd_rel_triplets (made with pairs=all).
"""
import sys
from functools import lru_cache
from itertools import product
from math import factorial, pi, sqrt

import numpy as np
from scipy.special import eval_genlaguerre, eval_legendre, gammaln, sph_harm_y, spherical_jn

failed = 0


def check(name, ok):
    global failed
    failed += not ok
    print(("ok      " if ok else "FAILED  ") + name, flush=True)


# ---------------------------------------------------------------- angular momentum; all arguments are the momenta themselves (halves allowed)
def fac(x):
    return factorial(int(round(x)))


def triangle(a, b, c):
    return abs(a - b) <= c <= a + b and (a + b + c) % 1 == 0


def steps(a, b):
    """a, a+1, ..., b"""
    return [a + i for i in range(int(round(b - a)) + 1)]


@lru_cache(None)
def three_j(a, b, c, d, e, f):
    if d + e + f != 0 or not triangle(a, b, c) or abs(d) > a or abs(e) > b or abs(f) > c:
        return 0.
    delta = fac(a + b - c) * fac(a - b + c) * fac(-a + b + c) / fac(a + b + c + 1)
    pre = sqrt(delta * fac(a + d) * fac(a - d) * fac(b + e) * fac(b - e) * fac(c + f) * fac(c - f))
    total = 0.
    for k in range(int(a + b - c) + 1):
        rest = [a + b - c - k, a - d - k, b + e - k, c - b + d + k, c - a - e + k]
        if min(rest) >= 0:
            total += (-1)**k / (fac(k) * np.prod([float(fac(x)) for x in rest]))
    return (-1)**int(a - b - f) * pre * total


def clebsch(a, d, b, e, c, f):
    return (-1)**int(a - b + f) * sqrt(2 * c + 1) * three_j(a, b, c, d, e, -f)


@lru_cache(None)
def six_j(a, b, c, d, e, f):
    triads = [(a, b, c), (a, e, f), (d, b, f), (d, e, c)]
    if not all(triangle(*t) for t in triads):
        return 0.
    pre = 1.
    for x, y, z in triads:
        pre *= fac(x + y - z) * fac(x - y + z) * fac(-x + y + z) / fac(x + y + z + 1)
    total = 0.
    for t in steps(max(sum(t) for t in triads), min(a + b + d + e, b + c + e + f, a + c + d + f)):
        down = [t - sum(x) for x in triads] + [a + b + d + e - t, b + c + e + f - t, a + c + d + f - t]
        total += (-1)**int(t) * fac(t + 1) / np.prod([float(fac(x)) for x in down])
    return sqrt(pre) * total


@lru_cache(None)
def nine_j(a, b, c, d, e, f, g, h, i):
    low, high = max(abs(a - i), abs(d - h), abs(b - f)), min(a + i, d + h, b + f)
    return sum((-1)**int(round(2 * x)) * (2 * x + 1) * six_j(a, b, c, f, i, x) * six_j(d, e, f, b, x, h) * six_j(g, h, i, x, a, d)
               for x in steps(low, high)) if low <= high else 0.


def reduced(l, k, m):
    """<l||C_k||m>"""
    return (-1)**l * sqrt((2 * l + 1) * (2 * m + 1)) * three_j(l, k, m, 0, 0, 0)


@lru_cache(None)
def reduced_j(l, j, k, m, i):
    """<(l 1/2)j||C_k||(m 1/2)i>"""
    return (-1)**int(l + .5 + i + k) * sqrt((2 * j + 1) * (2 * i + 1)) * six_j(l, j, .5, i, m, k) * reduced(l, k, m)


def recoupling(l, S, j, L, Lam, J):
    """<[(l S)j L]J|[(l L)Lam S]J>"""
    return (-1)**int(S + L + j + Lam) * sqrt((2 * j + 1) * (2 * Lam + 1)) * six_j(S, l, j, L, J, Lam)


def s12(l, m, S, j):
    """<(l S)j|S12|(m S)j>"""
    if S == 0 or not triangle(l, 1, j) or not triangle(m, 1, j):
        return 0.
    if l == m:
        return 2. if l == j else -2. * (j - 1) / (2 * j + 1) if l == j - 1 else -2. * (j + 2) / (2 * j + 1)
    return 6 * sqrt(j * (j + 1)) / (2 * j + 1) if abs(l - m) == 2 else 0.


# ---------------------------------------------------------------- radial functions
def gauss(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return (b - a) / 2 * x + (a + b) / 2, (b - a) / 2 * w


def radial(n, l, r, nu):
    norm = np.exp(.5 * (np.log(2.) + (l + 1.5) * np.log(nu) + gammaln(n + 1) - gammaln(n + l + 1.5)))
    return norm * r**l * np.exp(-nu * r * r / 2) * eval_genlaguerre(n, l + .5, nu * r * r)


FITS = {  # hard-core central, tensor and spin-isospin function (src/correlation_functions.cpp)
    "c": (3.871487617, -1., [1, 0.242591985, -5.659767100, 125.462069938, -791.088106337, 2320.032495246, -3916.60734015, 4029.447497350,
                             -2493.546793079, 847.209859791, -121.830895978]),
    "t": (1.918971448, 1., [0, -0.014792249, -0.128305207, -0.510569507, 0.227251464, 1.708273026, -2.564631204, 1.029697645, 0.128780795,
                            -0.135688620]),
    "s": (4.924525018, 1., [0.010367640, -0.015011793, 0.402817522, -6.267727260, 38.913658454, -147.138160991, 309.698004401,
                            -370.982120960, 236.624583559, -64.172341186])}


def fit(x, r):
    if x == "1":
        return np.ones_like(r)
    b, sign, c = FITS[x]
    return sign * np.polynomial.polynomial.polyval(r, c) * np.exp(-b * r * r)  # "c" is -g_c


SHELLS = [(0, 0, .5), (0, 1, 1.5), (0, 1, .5), (0, 2, 2.5), (1, 0, .5), (0, 2, 1.5)]


@lru_cache(None)
def brackets(n1, l1, n2, l2, Lam):
    """{(n, l, N, L): <n l, N L; Lam|n1 l1, n2 l2; Lam>}, r = (r1-r2)/sqrt2, R = (r1+r2)/sqrt2; from the functions at random points"""
    quanta = 2 * (n1 + n2) + l1 + l2
    states = [(n, l, N, quanta - 2 * n - 2 * N - l) for n in range(quanta // 2 + 1) for N in range(quanta // 2 + 1 - n)
              for l in range(quanta - 2 * n - 2 * N + 1) if triangle(l, quanta - 2 * n - 2 * N - l, Lam)]
    points = np.random.default_rng(1).normal(size=(60, 2, 3))

    def coupled(n, l, x, N, L, X):
        def angle(v):
            r = np.linalg.norm(v, axis=1)
            return r, np.arccos(v[:, 2] / r), np.arctan2(v[:, 1], v[:, 0])
        (r, t, f), (R, T, F) = angle(x), angle(X)
        return radial(n, l, r, 1.) * radial(N, L, R, 1.) * sum(clebsch(l, m, L, Lam - m, Lam, Lam) * sph_harm_y(l, m, t, f) *
                                                             sph_harm_y(L, Lam - m, T, F) for m in range(-l, l + 1) if abs(Lam - m) <= L)
    r1, r2 = points[:, 0], points[:, 1]
    matrix = np.array([coupled(n, l, (r1 - r2) / sqrt(2), N, L, (r1 + r2) / sqrt(2)) for n, l, N, L in states]).T
    right = coupled(n1, l1, r1, n2, l2, r2)
    scale = np.abs(right).max()
    c, *_ = np.linalg.lstsq(matrix / scale, right / scale, rcond=None)
    assert abs(sum(abs(c)**2) - 1) < 1e-9
    return {s: v.real for s, v in zip(states, c) if abs(v) > 1e-10}


@lru_cache(None)
def pair(i1, i2, J, MT, t1):
    """|i1 i2; J} = (1 - P12)/sqrt2 |i1 i2; J> with charges t1 and MT - t1: {(n, l, S, j, N, L, T): coefficient}"""
    (n1, l1, j1), (n2, l2, j2) = SHELLS[i1], SHELLS[i2]
    out = {}
    for S, Lam in product((0, 1), range(abs(l1 - l2), l1 + l2 + 1)):
        ls = sqrt((2 * j1 + 1) * (2 * j2 + 1) * (2 * S + 1) * (2 * Lam + 1)) * nine_j(l1, .5, j1, l2, .5, j2, Lam, S, J)
        if abs(ls) < 1e-12:
            continue
        for (n, l, N, L), b in brackets(n1, l1, n2, l2, Lam).items():
            for T in (0, 1):
                iso = clebsch(.5, t1, .5, MT - t1, T, MT)
                if (l + S + T) % 2 == 0 or iso == 0:
                    continue
                for j in steps(abs(l - S), l + S):
                    c = sqrt(2) * iso * ls * b * recoupling(l, S, j, L, Lam, J)
                    if abs(c) > 1e-12:
                        out[n, l, S, j, N, L, T] = out.get((n, l, S, j, N, L, T), 0.) + c
    return {k: v for k, v in out.items() if abs(v) > 1e-11}


def charge2(T, U, MT, t):
    """<T MT|projector on charge t of nucleon 2|U MT>"""
    if MT != 0:
        return float(MT == 2 * t)
    return .5 if T == U else -t


class ThreeBody:
    """n(p2, p3) of the section; correlations = subset of "cts"; mean_field: the operator without correlations instead of the difference"""

    def __init__(self, A, Z, correlations="cts", mean_field=False):
        self.nu = 938. * (45. * A**(-1. / 3) - 25. * A**(-2. / 3)) / 197.327**2
        self.correlations, self.mean_field = correlations, mean_field
        self.r, wr = gauss(240, 0., 14.)
        self.wr = wr * self.r**2 * sqrt(2 / pi)
        self.kap, w = gauss(500, 0., 22.)
        self.wkap = w * self.kap**2
        self.x, w = gauss(300, 0., 26.)
        self.x, w = np.append(self.x, 0.), np.append(w, 0.)  # the value at x = 0 is the integral over p2
        self.wx = w * self.x**2 * 2 / pi
        self.jr = {l: spherical_jn(l, np.outer(self.kap, self.r)) for l in range(7)}
        self.jx = {k: spherical_jn(k, np.outer(self.x, self.kap) / sqrt(2)) for k in range(13)}
        self.fill = {.5: self.occupation(Z), -.5: self.occupation(A - Z)}
        self.phi_cache, self.d_cache, self.e_cache = {}, {}, {}
        self.collect()

    @staticmethod
    def occupation(n):
        out = []
        for _, _, j in SHELLS:
            out.append(min(n, int(2 * j + 1)))
            n -= out[-1]
        return [x for x in out if x]

    def weight(self, *states):
        """probability that different states of these (charge, shell) are filled together"""
        w = 1.
        for s in set(states):
            if states.count(s) > min(2 * SHELLS[s[1]][2] + 1, self.fill[s[0]][s[1]]):
                return 0.  # (for a full shell any number would do: the direct and exchange terms cancel)
            for i in range(states.count(s)):
                w *= (self.fill[s[0]][s[1]] - i) / (2 * SHELLS[s[1]][2] + 1 - i)
        return w

    def chi(self, x, n, l, m):
        key = (x, n, l, m)
        if key not in self.phi_cache:
            self.phi_cache[key] = self.jr[m] @ (self.wr * fit(x, self.r) * radial(n, l, self.r, self.nu))
        return self.phi_cache[key]

    def phi(self, n, l, S, j, T, m):
        key = (n, l, S, j, T, m)
        if key not in self.phi_cache:
            f, c = np.zeros_like(self.kap), self.correlations
            if l == m:
                f = self.chi("1", n, l, l) + (self.chi("c", n, l, l) if "c" in c else 0.)
                f = f + ((4 * S - 3) * (4 * T - 3) * self.chi("s", n, l, l) if "s" in c else 0.)
            if "t" in c and s12(m, l, S, j):
                f = f + s12(m, l, S, j) * (4 * T - 3) * self.chi("t", n, l, m)
            self.phi_cache[key] = f
        return self.phi_cache[key]

    def d(self, a, la, b, lb, k):
        """relative form factor D(x), a = (n, l, S, j, T); the mean field is subtracted"""
        key = (a, la, b, lb, k)
        if key not in self.d_cache:
            f = np.zeros_like(self.kap)
            if a[1] == la and b[1] == lb:
                f = self.chi("1", a[0], la, la) * self.chi("1", b[0], lb, lb)
            if not self.mean_field:
                f = self.phi(*a, la) * self.phi(*b, lb) - f
            self.d_cache[key] = self.jx[k] @ (self.wkap * f) if np.any(f) else None
        return self.d_cache[key]

    def e(self, N, L, M, K, k):
        """c.m. form factor E(x)"""
        key = (N, L, M, K, k)
        if key not in self.e_cache:
            self.e_cache[key] = self.jx[k] @ (self.wkap * self.chi("1", N, L, L) * self.chi("1", M, K, K))
        return self.e_cache[key]

    def pair_element(self, A, B, J, I, lam):
        """<A J||X^lam(x)||B I>, before the integral over x, with the phase i^(l'a + La - l'b - Lb) * i^(shift): returned as complex"""
        (n, l, S, j, N, L, T), (m, k, R, i, M, K, U) = A, B
        total = 0.
        for la, lb in product(range(l - 2, l + 3, 2), range(k - 2, k + 3, 2)):
            if min(la, lb) < 0 or not triangle(la, S, j) or not triangle(lb, S, i):
                continue
            for k1, k2 in product(range(abs(la - lb), la + lb + 1, 2), range(abs(L - K), L + K + 1, 2)):
                if not three_j(k1, k2, lam, 0, 0, 0):
                    continue
                angular = 0.
                for Lam, Mu in product(range(abs(la - L), la + L + 1), range(abs(lb - K), lb + K + 1)):
                    if triangle(Lam, S, J) and triangle(Mu, S, I) and triangle(Lam, Mu, lam):
                        angular += (recoupling(la, S, j, L, Lam, J) * recoupling(lb, S, i, K, Mu, I) * (-1)**int(Lam + S + I + lam) *
                                    six_j(Lam, J, S, I, Mu, lam) * (2 * Lam + 1)**.5 * (2 * Mu + 1)**.5 *
                                    nine_j(la, lb, k1, L, K, k2, Lam, Mu, lam))
                if abs(angular) < 1e-13:
                    continue
                D = self.d((n, l, S, j, T), la, (m, k, S, i, U), lb, k1)
                if D is None:
                    continue
                angular *= sqrt((2 * J + 1) * (2 * I + 1)) * reduced(la, k1, lb) * reduced(L, k2, K)
                angular *= (2 * k1 + 1) * (2 * k2 + 1) * three_j(k1, k2, lam, 0, 0, 0) * (-1)**(k1 - k2)
                total = total + 1j**((la + L - lb - K + k2 - k1 - lam) % 4) * angular * D * self.e(N, L, M, K, k2)
        return total

    def g(self, al, be, ga, ta, tb, t2, lam):
        """G^lam_(al ga, be) before the integral over x"""
        ja, jb, jc = (SHELLS[i][2] for i in (al, be, ga))
        total, MT = 0., int(ta + tb)
        for J, I in product(steps(abs(ja - jb), ja + jb), steps(abs(jc - jb), jc + jb)):
            c = (-1)**int(ja + jb + I + lam) * sqrt((2 * J + 1) * (2 * I + 1)) * six_j(ja, J, jb, I, jc, lam)
            if abs(c) < 1e-13:
                continue
            for (A, a), (B, b) in product(pair(al, be, J, MT, ta).items(), pair(ga, be, I, MT, ta).items()):
                iso = charge2(A[6], B[6], MT, t2)
                if A[2] == B[2] and iso:
                    total = total + c * a * b * iso * self.pair_element(A, B, J, I, lam)
        return total

    def collect(self):
        """self.terms: (t2, t3, lam) -> {(alpha, gamma): function of x} of the spectator functions R_alpha R_gamma"""
        self.terms = {}
        for ta, tb, t2 in product((.5, -.5), repeat=3):
            if ta + tb - t2 not in (.5, -.5):
                continue
            for al, be in product(range(len(self.fill[ta])), range(len(self.fill[tb]))):
                direct = self.g(al, be, al, ta, tb, t2, 0)
                if not np.isscalar(direct):
                    direct = direct.real * sqrt(2 * SHELLS[al][2] + 1)
                    for t3 in (.5, -.5):
                        for ga in range(len(self.fill[t3])):
                            w = self.weight((ta, al), (tb, be), (t3, ga)) * (2 * SHELLS[ga][2] + 1)
                            self.add(t2, t3, 0, ga, ga, w * direct)
                for ga in range(len(self.fill[ta])):
                    (_, la, ja), (_, lc, jc) = SHELLS[al], SHELLS[ga]
                    w = self.weight((ta, al), (tb, be), (ta, ga))
                    for lam in range(int(abs(ja - jc)), int(ja + jc) + 1):
                        if w and (la + lc + lam) % 2 == 0:
                            f = 1j**((lc - la) % 4) * self.g(al, be, ga, ta, tb, t2, lam)
                            assert np.abs(np.imag(f)).max() < 1e-12
                            self.add(t2, ta, lam, al, ga, -2 * w * (2 * lam + 1) * reduced_j(la, ja, lam, lc, jc) * np.real(f))

    def add(self, t2, t3, lam, al, ga, f):
        bucket = self.terms.setdefault((t2, t3, lam), {})
        bucket[al, ga] = bucket.get((al, ga), 0.) + f

    def norm(self, types):
        """integral over k and P"""
        name = {(.5, .5): "pp", (-.5, -.5): "nn"}
        return sum(f[-1] for (t2, t3, lam), bucket in self.terms.items() if lam == 0 and name.get((t2, t3), "np") in types
                   for (al, ga), f in bucket.items() if al == ga)

    def two_body_norm(self, ta, tb):
        """C_pp, C_nn or C_np: norm of the two-body part for pairs with these charges"""
        total = 0.
        for al, be in product(range(len(self.fill[ta])), range(len(self.fill[tb]))):
            for t2 in {ta, tb}:
                f = self.g(al, be, al, ta, tb, t2, 0)
                total += 0. if np.isscalar(f) else self.weight((ta, al), (tb, be)) * f[-1].real * sqrt(2 * SHELLS[al][2] + 1)
        return total / (2 if ta == tb else 1)

    def density(self, k, P, u, types=("pp", "nn", "np")):
        """n2(k, P, theta) for arrays of the same shape, summed over the types of the measured pair"""
        shape = np.broadcast(k, P, u).shape
        k, P, u = (np.broadcast_to(z, shape).ravel() for z in (k, P, u))
        total = np.zeros(k.size)
        name = {(.5, .5): "pp", (-.5, -.5): "nn"}
        for sign in (1, -1):  # nucleon 2 has momentum P/2 + k or P/2 - k
            p2 = np.sqrt(np.maximum(P * P / 4 + k * k + sign * k * P * u, 0.))
            p3 = np.sqrt(np.maximum(P * P / 4 + k * k - sign * k * P * u, 0.))
            cos = (P * P / 4 - k * k) / np.maximum(p2 * p3, 1e-30)
            spectator = [radial(n, l, p3, 1. / self.nu) * (-1)**n for n, l, _ in SHELLS]
            j = {}
            for (t2, t3, lam), bucket in self.terms.items():
                if name.get((t2, t3), "np") not in types:
                    continue
                if lam not in j:
                    j[lam] = spherical_jn(lam, np.outer(p2, self.x)) * self.wx
                for (al, ga), f in bucket.items():
                    total += .5 * 8 * pi**2 / (4 * pi)**2 * eval_legendre(lam, np.clip(cos, -1, 1)) * (j[lam] @ f) * spectator[al] * spectator[ga]
        return total.reshape(shape)

    def n_k(self, k, types=("pp", "nn", "np")):
        """integral over P and the angle"""
        P, wP = gauss(44, max(0., 2 * k - 5.), 2 * k + 5.)
        u, wu = gauss(24, 0., 1.)
        return 2 * wP * P**2 @ self.density(k, P[:, None], u[None, :], types) @ wu


if len(sys.argv) == 4:
    A, Z = int(sys.argv[1]), int(sys.argv[2])
    table = np.loadtxt(sys.argv[3])
    calculation = ThreeBody(A, Z)
    worst = 0.
    for k in (0., .3, .6, 1., 1.5, 2., 3.):
        row = table[np.argmin(abs(table[:, 0] - k))]
        value = calculation.n_k(k)
        worst = max(worst, abs(value / row[3] - 1))
        print("k = %.1f  %.4e  tbmd_rel %.4e" % (k, value, row[3]))
    check("three-body part of n2(k), A = %d, largest deviation %.1e" % (A, worst), worst < 1e-3)
    sys.exit(failed > 0)

# 1
rng = np.random.default_rng(2)
k, P, u = rng.uniform(0, 1.5, 40), rng.uniform(0, 2.5, 40), rng.uniform(-1, 1, 40)
polynomial = {16: lambda c, y1, y2: 1 + 2 * c, 40: lambda c, y1, y2: 2.5 + 2 * c - y1 - y2 + 2 * c * c}
for A, F in polynomial.items():
    nucleus = ThreeBody(A, A // 2, mean_field=True)
    nu = nucleus.nu
    y, Y = 2 * k**2 / nu, P**2 / 2 / nu
    y1, y2 = (y + Y) / 2 + np.sqrt(y * Y) * u, (y + Y) / 2 - np.sqrt(y * Y) * u
    direct, exchange = F(y1, y1, y1) * F(y2, y2, y2), F((Y - y) / 2, y1, y2)**2
    gaussian = .5 * 16 / pi / nu**3 * np.exp(-y - Y)
    for types, exact in ((("pp",), 2 * direct - exchange), (("np",), 4 * direct), (("pp", "nn", "np"), 8 * direct - 2 * exchange)):
        exact = 2 * (A - 2) * gaussian * exact
        error = np.abs(nucleus.density(k, P, u, types) - exact).max() / exact.max()
        check("A = %d without correlations, %s: 2(A-2) times the mean field at 40 points, %.1e" % (A, " ".join(types), error), error < 1e-9)

# 2
A, Z, N = 7, 3, 4
lithium = ThreeBody(A, Z)
Cpp, Cnn, Cnp = (lithium.two_body_norm(*t) for t in ((.5, .5), (-.5, -.5), (.5, -.5)))
print("        7Li: C_pp = %.6f, C_nn = %.6f, C_np = %.6f" % (Cpp, Cnn, Cnp))
for name, value in (("pp", 2 * (Z - 2) * Cpp + (Z - 1) * Cnp), ("nn", 2 * (N - 2) * Cnn + (N - 1) * Cnp),
                    ("np", 2 * N * Cpp + 2 * Z * Cnn + (A - 2) * Cnp)):
    norm = lithium.norm((name,))
    check("7Li norm of the three-body part, measured pair %s: %.6f, %.1e" % (name, norm, norm / value - 1), abs(norm / value - 1) < 1e-10)

sys.exit(failed > 0)
