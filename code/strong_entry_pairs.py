#!/usr/bin/env python3
"""Sections 7 and 8 of "How Many Partitions Must We Observe?": exact checks of the
matching pairs of Theorems 2 and 3 for n = 5, ..., 8 (player i is label 0).

For each game the program checks, over every cell: binary worths and grand worth one;
strong entry (the largest worth of S over all outsider partitions is at most the smallest
worth of S u {k} over all outsider partitions, for every S and k not in S; chaining gives
strong entry for every pair S strictly inside T); merger superadditivity for every
collection of at least two blocks of every partition; for Theorem 3 the sign condition
(one merger of two outsider blocks at a time). It checks that the two games of each pair
have the same projection, computes the payment difference of player 0 by the Shapley
formula and compares it with the formula in the proof, and checks that the projection
estimator Sh(d) has error at most 2/n (Theorem 2) or 1/n (Theorem 3) for every player
on each game.

Exact rational arithmetic; standard library only; no random numbers.
Run from any folder: python3 -I strong_entry_pairs.py   (about 20 seconds)
Writes ../results/strong_entry_pairs.out (the printed output).
"""
import pathlib
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod

OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "strong_entry_pairs.out"
lines = []


def say(*parts):
    text = " ".join(str(p) for p in parts)
    print(text)
    lines.append(text)


def set_partitions(n):
    if n == 0:
        yield ()
        return
    for p in set_partitions(n - 1):
        yield p + (frozenset([n - 1]),)
        for j, b in enumerate(p):
            yield p[:j] + (b | {n - 1},) + p[j + 1:]


def discrete(q):
    return all(len(b) == 1 for b in q)


def cycle_mass(blocks, size):
    return F(prod(factorial(len(b) - 1) for b in blocks), factorial(size))


def shapley(v, n):
    x = []
    for i in range(n):
        x.append(sum(F(factorial(len(s)) * factorial(n - len(s) - 1), factorial(n)) * (v[s | {i}] - v[s])
                     for s in v if i not in s))
    return x


def theorem2_game(n, plus):
    r = n // 2 + 1

    def w(s, q):
        if len(s) == n:
            return 1
        t = r + (0 not in s)
        if discrete(q):
            return int(len(s) > t)
        if len(s) < t:
            return 0
        if len(s) > t + 1:
            return 1
        return int((0 in s) == plus)
    return w


def theorem3_game(n, positive, version_a):
    r = n // 2 + 1

    def w(s, q):
        if len(s) != r:
            return int(len(s) > r)
        if discrete(q):
            return int(not positive)
        return int((0 in s) == version_a)
    return w


def analyse(n, game, sign=None):
    N = frozenset(range(n))
    parts = list(set_partitions(n))
    cells = [(s, frozenset(c for c in p if c != s)) for p in parts for s in p]
    w = {(s, q): game(s, q) for s, q in cells}
    lo, hi = {}, {}
    for (s, q), val in w.items():
        assert val in (0, 1)
        lo[s] = min(lo.get(s, 1), val)
        hi[s] = max(hi.get(s, 0), val)
    assert w[(N, frozenset())] == 1
    for s in lo:                                   # strong entry
        for k in N - s:
            assert hi[s] <= lo[s | {k}], "strong entry"
    for p in parts:                                # merger superadditivity
        pset = frozenset(p)
        for k in range(2, len(p) + 1):
            for coll in combinations(p, k):
                union = frozenset().union(*coll)
                assert sum(w[(c, pset - {c})] for c in coll) <= w[(union, pset - set(coll))], "merger"
    if sign is not None:                           # sign condition
        for s, q in cells:
            for c1, c2 in combinations(q, 2):
                q2 = (q - {c1, c2}) | {c1 | c2}
                assert (w[(s, q)] <= w[(s, q2)]) if sign == "positive" else (w[(s, q)] >= w[(s, q2)]), "sign"
    v = {frozenset(): F(0)}
    d = {frozenset(): F(0), N: F(1)}
    for s, q in cells:
        v[s] = v.get(s, F(0)) + cycle_mass(q, n - len(s)) * w[(s, q)]
        if s != N and discrete(q):
            d[s] = F(w[(s, q)])
    x, xd = shapley(v, n), shapley(d, n)
    assert sum(x) == 1
    return d, x, max(abs(a - b) for a, b in zip(x, xd))


say("Theorem 2 (no sign restriction), pair + / -:")
for n in range(5, 9):
    r = n // 2 + 1
    d1, x1, e1 = analyse(n, theorem2_game(n, True))
    d2, x2, e2 = analyse(n, theorem2_game(n, False))
    assert d1 == d2
    formula = sum(1 - F(1, factorial(n - s)) for s in (r, r + 1, r + 1, r + 2)) / n
    assert x1[0] - x2[0] == formula
    assert max(e1, e2) <= F(2, n)
    say(f"  n={n}: equal projections; x_0(+) - x_0(-) = {formula}; half-gap {formula / 2} "
        f"= {float(formula / 2):.6f}; upper bound 2/n = {F(2, n)}; largest error of Sh(d) on the pair {max(e1, e2)}")

say("Theorem 3 (common sign), pairs A / B:")
for n in range(5, 9):
    r = n // 2 + 1
    for sign in ("positive", "negative"):
        pos = sign == "positive"
        dA, xA, eA = analyse(n, theorem3_game(n, pos, True), sign)
        dB, xB, eB = analyse(n, theorem3_game(n, pos, False), sign)
        assert dA == dB
        formula = 2 * (1 - F(1, factorial(n - r))) / n
        assert xA[0] - xB[0] == formula
        assert max(eA, eB) <= F(1, n)
        say(f"  n={n} {sign}: equal projections; x_0(A) - x_0(B) = {formula}; half-gap {formula / 2} "
            f"= {float(formula / 2):.6f}; upper bound 1/n = {F(1, n)}; largest error of Sh(d) on the pair {max(eA, eB)}")

OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
