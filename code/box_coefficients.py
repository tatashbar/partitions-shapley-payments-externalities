#!/usr/bin/env python3
"""Appendix A.1 of "How Many Partitions Must We Observe?": exact checks for unrestricted games.

1. For n = 2, ..., 8 and every cell (S, Q) of every proper partition P = {S} u Q, the
   coefficient of w(S, Q) in the payment of player i, computed from the ordinary Shapley
   formula applied to v(S) = sum_Q p(Q) w(S, Q), equals the cycle formula
   p_N(P) if i in S and -p_N(P) |S| / (n - |S|) otherwise (Lemma A.1).
2. Corollary A.1: the average over players of h_i(P) equals p_N(P); hence the residual
   with no query is 1 - 1/n for every player.
3. Corollary A.2: with every projection cell free, the residuals of all players are equal
   to 1 - 1/n - (1/n) sum_{r=1}^{n-1} 1/r!.
4. Theorem A.1 for n = 2, 3, 4: the optimal radius R_n(k) for every k, by enumerating
   every set of queried proper partitions (all 2^14 sets for n = 4).
5. The three-player example after Corollary A.2.

Exact rational arithmetic (fractions); standard library only; no random numbers.
Run from any folder: python3 -I box_coefficients.py   (about 30 seconds)
Writes ../results/box_coefficients.out (the printed output).
"""
import pathlib
from fractions import Fraction as F
from math import comb, factorial, prod

OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "box_coefficients.out"
lines = []


def say(*parts):
    text = " ".join(str(p) for p in parts)
    print(text)
    lines.append(text)


def set_partitions(n):
    """All partitions of {0, ..., n-1} as tuples of frozensets."""
    if n == 0:
        yield ()
        return
    for p in set_partitions(n - 1):
        yield p + (frozenset([n - 1]),)
        for j, b in enumerate(p):
            yield p[:j] + (b | {n - 1},) + p[j + 1:]


def cycle_mass(blocks, size):
    """Cycle law: probability of the partition `blocks` of a set with `size` elements."""
    return F(prod(factorial(len(b) - 1) for b in blocks), factorial(size))


def coefficients(p, n):
    """Coefficients a[(S, i)] of the cells of the proper partition p, from the Shapley formula."""
    a = {}
    for s_block in p:
        s = len(s_block)
        others = [c for c in p if c != s_block]
        prob = cycle_mass(others, n - s)            # p_{N \ S}(Q)
        for i in range(n):
            if i in s_block:                        # S = (S \ i) u i: weight of S \ i as predecessor set
                coef = prob * F(factorial(s - 1) * factorial(n - s), factorial(n))
            else:                                   # S is the predecessor set of i
                coef = -prob * F(factorial(s) * factorial(n - s - 1), factorial(n))
            a[(s_block, i)] = coef
    return a


def is_free(s_block, p):
    """Projection cell: all outsider blocks are singletons."""
    return all(len(c) == 1 for c in p if c != s_block)


say("Lemma A.1, Corollaries A.1 and A.2 (exact):")
for n in range(2, 9):
    proper = [p for p in set_partitions(n) if len(p) > 1]
    h_all = [F(0)] * n          # residual with no query, no free cells
    h_free = [F(0)] * n         # residual with no query, projection free
    mass_total = F(0)
    for p in proper:
        mass = cycle_mass(p, n)
        mass_total += mass
        a = coefficients(p, n)
        for (s_block, i), coef in a.items():
            s = len(s_block)
            expected = mass if i in s_block else -mass * F(s, n - s)
            assert coef == expected, (n, p, s_block, i)
            h_all[i] += abs(coef) / 2
            if not is_free(s_block, p):
                h_free[i] += abs(coef) / 2
        assert sum(abs(c) for c in a.values()) / 2 == n * mass   # average of h_i(P) is p_N(P)
    assert mass_total == 1 - F(1, n)
    assert set(h_all) == {1 - F(1, n)}
    assert len(set(h_free)) == 1
    formula = 1 - F(1, n) - F(1, n) * sum(F(1, factorial(r)) for r in range(1, n))
    assert h_free[0] == formula
    say(f"  n={n}: proper partitions {len(proper)}, R_n(0) = {h_all[0]}, "
        f"projection radius R_n^proj(0) = {h_free[0]} = {float(h_free[0]):.6f}")

say("Theorem A.1, optimal radius R_n(k) by enumeration of all query sets:")
for n in range(2, 5):
    proper = [p for p in set_partitions(n) if len(p) > 1]
    h = [[sum(abs(c) for (b, i), c in coefficients(p, n).items() if i == pl) / 2 for pl in range(n)]
         for p in proper]
    best = [F(1)] * (len(proper) + 1)
    for mask in range(1 << len(proper)):          # bit set = partition omitted
        k = len(proper) - bin(mask).count("1")
        err = max(sum(h[j][pl] for j in range(len(proper)) if mask >> j & 1) for pl in range(n))
        best[k] = min(best[k], err)
    say(f"  n={n}: R_n(k) for k = 0, ..., {len(proper)}:", *best)
    if n == 4:
        masses = sorted((cycle_mass(p, n) for p in proper), reverse=True)
        left = sum(masses[3:])
        say(f"  n=4: three largest masses {masses[0]}, {masses[1]}, {masses[2]}; "
            f"mass of the other proper partitions {left}; R_4(3) = {best[3]}")
        assert best[3] > left

# Three players, projection free: hidden cells are the singletons in two-block partitions.
n = 3
hidden = []
for p in set_partitions(n):
    if len(p) == 2:
        a = coefficients(p, n)
        for s_block in p:
            if not is_free(s_block, p):
                hidden.append((min(s_block), a[(s_block, 0)]))
hidden.sort()
coefs = [c for _, c in hidden]
gap = sum(c * (x - y) for c, x, y in zip(coefs, (1, 0, 0), (0, 1, 1)))
assert coefs == [F(1, 6), F(-1, 12), F(-1, 12)] and gap == F(1, 3)
say("Three players: coefficients of the hidden cells {0},{1},{2} in payment 0:", *coefs,
    "; payment gap between the completions (1,0,0) and (0,1,1):", gap)

OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
