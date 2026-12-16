#!/usr/bin/env python3
"""Section 6 of "How Many Partitions Must We Observe?": exact checks of the pivotal search.

1. Lemma 2(c) (restriction of cycles): for n = 2, ..., 6, every nonempty set A of labels and
   every partition of A, the probability that the cycles of a uniform permutation of
   {0, ..., n-1}, intersected with A, give that partition equals the cycle law on A.
2. Lemma 12 (exact sampling): for n = 4, 5, 6 and two binary games with entry (one in each
   sign class), the law of the player reported by the binary search, integrated exactly
   over all arrival orders, all permutations whose cycles define the partition and the
   uniform threshold, equals the MPW payments computed by the Shapley formula. The
   program also checks that the realized worths along each arrival order are
   nondecreasing and that each search uses at most ceil(log2 n) queries.

Game: a coalition S wins (worth one) if it is a strict majority and either contains player
0 or faces at most one outsider block (positive class), respectively only singleton
outsider blocks (negative class); all other coalitions have worth zero.

Exact rational arithmetic; standard library only; no random numbers.
Run from any folder: python3 -I pivotal_search.py   (about 7 minutes)
Writes ../results/pivotal_search.out (the printed output).
"""
import pathlib
from fractions import Fraction as F
from itertools import combinations, permutations
from math import ceil, factorial, log2, prod

OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "pivotal_search.out"
lines = []


def say(*parts):
    text = " ".join(str(p) for p in parts)
    print(text)
    lines.append(text)


def cycles(perm):
    seen, out = set(), []
    for start in range(len(perm)):
        if start in seen:
            continue
        block, i = set(), start
        while i not in seen:
            seen.add(i)
            block.add(i)
            i = perm[i]
        out.append(frozenset(block))
    return frozenset(out)


def restrict(q, a):
    return frozenset(b & a for b in q if b & a)


def set_partitions(labels):
    labels = sorted(labels)
    if not labels:
        yield frozenset()
        return
    first, rest = labels[0], labels[1:]
    for p in set_partitions(rest):
        yield p | {frozenset([first])}
        for b in p:
            yield (p - {b}) | {b | {first}}


def cycle_mass(blocks, size):
    return F(prod(factorial(len(b) - 1) for b in blocks), factorial(size))


say("Lemma 2(c), restriction of the cycles of a uniform permutation (exact):")
for n in range(2, 7):
    all_cycles = [cycles(p) for p in permutations(range(n))]
    count = 0
    for size in range(1, n + 1):
        for a in combinations(range(n), size):
            a = frozenset(a)
            law = {}
            for c in all_cycles:
                key = restrict(c, a)
                law[key] = law.get(key, 0) + 1
            for q in set_partitions(a):
                assert F(law.get(q, 0), factorial(n)) == cycle_mass(q, size)
                count += 1
    say(f"  n={n}: {count} (set, partition) pairs agree with the cycle law")

say("Lemma 12, law of the reported player against the MPW payments (exact):")
for n in range(4, 7):
    N = frozenset(range(n))
    for sign in ("positive", "negative"):
        def w(s, q):
            if s == N:
                return 1
            test = len(q) <= 1 if sign == "positive" else all(len(b) == 1 for b in q)
            return int(2 * len(s) > n and (0 in s or test))

        # Entry, one player at a time.
        for p in set_partitions(N):
            for s in p:
                if s == N:
                    continue
                q = p - {s}
                for k in N - s:
                    assert w(s, q) <= w(s | {k}, restrict(q, N - s - {k}))
        # MPW payments by the Shapley formula.
        v = {frozenset(): F(0), N: F(1)}
        for size in range(1, n):
            for s in combinations(range(n), size):
                s = frozenset(s)
                v[s] = sum(cycle_mass(q, n - size) * w(s, q) for q in set_partitions(N - s))
        direct = [sum(F(factorial(len(s)) * factorial(n - len(s) - 1), factorial(n)) * (v[s | {i}] - v[s])
                      for s in v if i not in s) for i in range(n)]
        # Binary search, integrated exactly over the threshold U.
        law = [F(0)] * n
        most = 0
        perms = list(permutations(range(n)))
        weight = F(1, factorial(n) ** 2)
        for sigma in perms:
            c = cycles(sigma)
            for order in perms:
                y = [F(0)] + [F(w(frozenset(order[:t]), restrict(c, N - frozenset(order[:t])))) for t in range(1, n + 1)]
                assert all(y[t] <= y[t + 1] for t in range(n)) and y[n] == 1
                # P(first t with Y_t >= U equals t) = Y_t - Y_{t-1}
                for t in range(1, n + 1):
                    law[order[t - 1]] += weight * (y[t] - y[t - 1])
                # number of queries of the binary search for each possible threshold region
                for t in range(1, n + 1):
                    if y[t] == y[t - 1]:
                        continue
                    lo, hi, calls = 0, n, 0
                    while hi - lo > 1:
                        mid = (lo + hi) // 2
                        calls += 1
                        if y[mid] >= y[t]:      # same outcome as y[mid] >= U for every U in (y[t-1], y[t]]
                            hi = mid
                        else:
                            lo = mid
                    assert hi == t
                    most = max(most, calls)
        assert law == direct and sum(law) == 1
        assert most <= ceil(log2(n))
        say(f"  n={n} {sign}: reported law = MPW payments =", *law, f"; at most {most} queries per search")

OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
