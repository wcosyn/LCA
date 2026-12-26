#!/usr/bin/env python3
"""Spin and isospin factors of the correlation operators and of the channels pp, nn, np_p, np_n (manual, Sec. "Isospin channels"), with explicit matrices.

Two nucleons have 4 isospin (or spin) states |m1 m2>, m = +1/2 (proton, spin up) first. Exits with status 1 if a check fails.
"""
import itertools
import sys

import numpy as np

UNIT = np.eye(2)
PAULI = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
R = np.sqrt(0.5)
#          pp nn ... as |m1 m2> = up up, up down, down up, down down
STATES = {(1, 1): [1, 0, 0, 0], (1, 0): [0, R, R, 0], (1, -1): [0, 0, 0, 1], (0, 0): [0, R, -R, 0]}
STATES = {key: np.array(value, float) for key, value in STATES.items()}
failed = 0


def check(text, ok):
    global failed
    failed += not ok
    print("%-88s %s" % (text, "ok" if ok else "FAILED"))


def one(op):
    return np.kron(op, UNIT)


def two(op):
    return np.kron(UNIT, op)


def element(a, op, b):
    return np.vdot(STATES[a], op @ STATES[b])


scalar = sum(one(s) @ two(s) for s in PAULI)
ok = all(np.isclose(element(a, scalar, b), (4 * a[0] - 3) if a == b else 0) and 4 * a[0] - 3 == 2 * a[0] * (a[0] + 1) - 3 for a in STATES for b in STATES)
check("sigma1.sigma2 (tau1.tau2) is diagonal, 4S-3 = 2S(S+1)-3", ok)

rng = np.random.default_rng(1)
n = rng.normal(size=3)
n /= np.linalg.norm(n)
along = sum(x * s for x, s in zip(n, PAULI))
tensor = 3 * one(along) @ two(along) - scalar
total = sum(x * (one(s) + two(s)) / 2 for x, s in zip(n, PAULI))
square = sum(np.linalg.matrix_power((one(s) + two(s)) / 2, 2) for s in PAULI)
check("S12 = 3 (sigma1.n)(sigma2.n) - sigma1.sigma2 = 2 [3 (S.n)^2 - S^2]", np.allclose(tensor, 2 * (3 * total @ total - square)))
check("S12 vanishes for S = 0 and does not change S", all(np.isclose(element((0, 0), tensor, b), 0) for b in STATES))

table = {(1, 0): (-3, -3), (0, 1): (-3, 1), (0, 0): (9, -3), (1, 1): (1, 1)}
check("table: (4S-3)(4T-3) and 4T-3", all((4 * s - 3) * (4 * t - 3) == x and 4 * t - 3 == y for (s, t), (x, y) in table.items()))

charge = {t: (UNIT + 2 * t * PAULI[2].real) / 2 for t in (0.5, -0.5)}
up, down = np.eye(2)
nucleon = {0.5: up, -0.5: down}
for i, place, order in ((1, one, 1), (2, two, -1)):
    ok = True
    for t in (0.5, -0.5):
        pair = np.kron(nucleon[t], nucleon[-t]) if i == 1 else np.kron(nucleon[-t], nucleon[t])
        ok &= np.allclose(place(charge[t]) @ STATES[1, 0], R * pair) and np.allclose(place(charge[t]) @ STATES[0, 0], R * order * 2 * t * pair)
    check("projector on the charge of nucleon %d acting on |1 0> and |0 0>" % i, ok)

# channel factors: <A| O(1) d1 + O(2) d2 |B> = c+ <O(1)+O(2)> + c- <O(1)-O(2)> in space and spin
factors = {"pp": 0.5, "nn": -0.5, "np_p": 0.5, "np_n": -0.5}
for channel, t in factors.items():
    m = {"pp": 1, "nn": -1}.get(channel, 0)
    states = [s for s in STATES if s[1] == m]
    ok = True
    for a, b in itertools.product(states, states):
        x, y = element(a, one(charge[t]), b), element(a, two(charge[t]), b)
        plus, minus = (x + y) / 2, (x - y) / 2
        expected = (1, 0) if m else ((0.5, 0) if a == b else (0, t))
        ok &= np.allclose((plus, minus), expected)
    check("channel %-4s: 1 for like nucleons; 1/2 for equal T, +-1/2 times O(1)-O(2) for T = 0 <-> 1" % channel, ok)

# sums over the second nucleon, Sec. "Isospin projection part"
ok = True
for a, b in itertools.product(STATES, STATES):
    for t in (0.5, -0.5):
        got = element(a, one(charge[t]), b)
        if a[1] != b[1]:
            want = 0
        elif a[1]:
            want = float(2 * t == a[1])
        else:
            want = 0.5 if a == b else t
        ok &= np.isclose(got, want)
check("sum over t2 of the products of Clebsch-Gordan coefficients", ok)

for A in range(2, 60):
    for Z in range(A + 1):
        N = A - Z
        failed += not np.isclose((Z * (Z - 1) + N * Z) / (A - 1), Z)
check("mean field: pp and np_p channels add up to Z nucleons, any N and Z", failed == 0)
sys.exit(1 if failed else 0)
