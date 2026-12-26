#!/usr/bin/env python3
"""Checks for the section 'Sums over the projections' (manual_reorg.tex, parts/new_msum.tex).

Standard library only. Run: python3 msum_checks.py   (exit status 1 if a check fails)
F(mA MA; mB MB) is the angular sum of density_iso_ob3::get_me_corr_both, without the factors that carry no projections.
 1. F = sum_J c_J <jA mA LA MA|J M><jB mB LB MB|J M> for every set of projections (c_J projected at M = J).
 2. c_J projected at M = -J, 0 and J is the same.
 3. sum_m V F = sum_J s_J c_J for random link strengths V (no symmetry assumed).
 4. the sign convention of the first 3j symbol in get_me (mean field) gives the same F.
"""
import random
import sys
from functools import lru_cache
from itertools import product
from math import factorial as f, sqrt


@lru_cache(None)
def tj(a, b, c, d, e, g):                    # 3j symbol (a b c; d e g), integer arguments, Racah formula
    if d + e + g or abs(d) > a or abs(e) > b or abs(g) > c or c < abs(a - b) or c > a + b:
        return 0.
    s = 0
    pref = f(a+b-c) * f(a-b+c) * f(-a+b+c) / f(a+b+c+1) * f(a+d) * f(a-d) * f(b+e) * f(b-e) * f(c+g) * f(c-g)
    for t in range(max(0, b-c-d, a-c+e), min(a+b-c, a-d, b+e) + 1):
        s += (-1)**t / (f(t) * f(c-b+t+d) * f(c-a+t-e) * f(a+b-c-t) * f(a-t-d) * f(b-t+e))
    return (-1)**((a-b-g) % 2) * sqrt(pref) * s


def cg(a, ma, b, mb, J, M):
    return (-1)**((a-b+M) % 2) * sqrt(2*J+1) * tj(a, b, J, ma, mb, -M)


def F(LA, LB, jA, jB, S, q, lb, la, lpA, lpB, k, mA, MA, mB, MB, sign=-1):
    if mA + MA != mB + MB:
        return 0.
    s = 0.
    for MS in range(-S, S+1):
        mlpA, mlpB = mA-MS, mB-MS
        spin = (-1)**((mA+mB+lpA+lpB) % 2) * tj(lpA, S, jA, mlpA, MS, -mA) * tj(lpB, S, jB, mlpB, MS, -mB)
        if spin == 0.:
            continue
        for mq in range(-q, q+1):
            mlb, mla = -mq-MA, -mq-MB
            mk = -mlb-mlpB
            s += spin * tj(LA, lb, q, sign*MA, sign*mlb, sign*mq) * tj(LB, la, q, MB, mla, mq) \
                * tj(lpB, lb, k, mlpB, mlb, mk) * tj(lpA, la, k, -mlpA, -mla, -mk)
    return s


def cases():
    for S, LA, LB, jA, jB in product((0, 1), range(3), range(3), range(3), range(3)):
        for lpA, lpB, q in product(range(abs(jA-S), jA+S+1), range(abs(jB-S), jB+S+1), range(3)):
            for lb, la in product(range(abs(LA-q), LA+q+1, 2), range(abs(LB-q), LB+q+1, 2)):
                for k in range(max(abs(lpB-lb), abs(lpA-la)), min(lpB+lb, lpA+la)+1):
                    if (lpB+lb+k) % 2 == 0 and (lpA+la+k) % 2 == 0:
                        yield LA, LB, jA, jB, S, q, lb, la, lpA, lpB, k


rng = random.Random(1)
sample = rng.sample(list(cases()), 600)
worst = [0.]*4
largest = 0.
for case in sample:
    LA, LB, jA, jB = case[:4]
    ms = [(a, x, b, y) for a, x, b, y in product(range(-jA, jA+1), range(-LA, LA+1), range(-jB, jB+1), range(-LB, LB+1)) if a+x == b+y]
    val = {m: F(*case, *m) for m in ms}

    def proj(J, M):
        return sum(cg(jA, a, LA, x, J, M) * cg(jB, b, LB, y, J, M) * v for (a, x, b, y), v in val.items() if a+x == M)
    Js = range(max(abs(jA-LA), abs(jB-LB)), min(jA+LA, jB+LB)+1)
    c = {J: proj(J, J) for J in Js}
    s = dict.fromkeys(Js, 0.)
    direct = 0.
    for m, v in val.items():
        a, x, b, y = m
        w = {J: cg(jA, a, LA, x, J, a+x) * cg(jB, b, LB, y, J, a+x) for J in Js if abs(a+x) <= J}
        V = rng.uniform(-1, 1)
        direct += V*v
        for J in w:
            s[J] += V*w[J]
        worst[0] = max(worst[0], abs(v - sum(c[J]*w[J] for J in w)))
        worst[3] = max(worst[3], abs(v - F(*case, *m, sign=1)))
        largest = max(largest, abs(v))
    for J in Js:
        worst[1] = max(worst[1], abs(c[J]-proj(J, 0)), abs(c[J]-proj(J, -J)))
    worst[2] = max(worst[2], abs(direct - sum(s[J]*c[J] for J in Js)))

print("%d cases, largest |F| %.2e" % (len(sample), largest))
for name, w in zip(("1. F from c_J", "2. c_J independent of M", "3. pair sum = sum_J s_J c_J", "4. sign convention of get_me"), worst):
    print("%-30s largest deviation %.1e" % (name, w))
sys.exit(max(worst) > 1e-13 or largest < 1e-2)
