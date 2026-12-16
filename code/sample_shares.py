#!/usr/bin/env python3
"""Section 6 of "How Many Partitions Must We Observe?": the sampling procedure of
Proposition 1 as a reusable function, and a five-player demonstration.

sample(n, query, draws, seed) runs `draws` independent pivotal searches. Players are
labelled 0, ..., n-1. query(partition) receives a tuple of disjoint nonempty frozensets
covering the players and returns a mapping from each block to its worth in [0, 1]. The
grand worth must be one and the game must satisfy entry (Section 3); this is not checked.
The function returns the empirical frequencies of the reported players and the number of
queries used. Random draws use Python's standard generator (random.Random), not ideal
randomness; outputs can differ across Python implementations.

Demonstration: n = 5; a coalition wins (worth one) if it is a strict majority and contains
player 0 or faces at most one outsider block; draws = ceil(3 / 0.01^2) = 30000; seed 173.
The exact MPW payments are computed in rational arithmetic for comparison. This is a
floating-point illustration, not a proof.

Standard library only. Run from any folder: python3 -I sample_shares.py   (a few seconds)
Writes ../results/sample_shares.out (the printed output).
"""
import pathlib
from fractions import Fraction as F
from itertools import combinations
from math import ceil, factorial, log2, prod
from random import Random

OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "sample_shares.out"


def sample(n, query, draws, seed=None):
    if n < 1 or draws < 1:
        raise ValueError("positive n and draws required")
    rng = Random(seed)
    counts = [0] * n
    calls = 0
    for _ in range(draws):
        arrival = list(range(n))
        rng.shuffle(arrival)
        perm = list(range(n))
        rng.shuffle(perm)
        remaining = set(range(n))
        cycles = []
        while remaining:
            i = min(remaining)
            block = set()
            while i in remaining:
                remaining.remove(i)
                block.add(i)
                i = perm[i]
            cycles.append(frozenset(block))
        threshold = 1 - rng.random()          # uniform on (0, 1]
        lo, hi = 0, n                          # Y_lo < threshold <= Y_hi
        while hi - lo > 1:
            mid = (lo + hi) // 2
            s = frozenset(arrival[:mid])
            partition = (s,) + tuple(b - s for b in cycles if b - s)
            calls += 1
            if query(partition)[s] >= threshold:
                hi = mid
            else:
                lo = mid
        counts[arrival[hi - 1]] += 1
    return [c / draws for c in counts], calls


def set_partitions(labels):
    labels = sorted(labels)
    if not labels:
        yield ()
        return
    last = labels[-1]
    for p in set_partitions(labels[:-1]):
        yield p + (frozenset([last]),)
        for j, b in enumerate(p):
            yield p[:j] + (b | {last},) + p[j + 1:]


def exact_payments(n, worth):
    """MPW payments by the Shapley formula; worth(s, outsider_blocks) in [0, 1]."""
    N = frozenset(range(n))
    v = {frozenset(): F(0), N: F(1)}
    for size in range(1, n):
        for s in combinations(range(n), size):
            s = frozenset(s)
            v[s] = sum(F(prod(factorial(len(b) - 1) for b in q), factorial(n - size)) * worth(s, q)
                       for q in set_partitions(N - s))
    return [sum(F(factorial(len(s)) * factorial(n - len(s) - 1), factorial(n)) * (v[s | {i}] - v[s])
                for s in v if i not in s) for i in range(n)]


if __name__ == "__main__":
    n = 5

    def worth(s, outsiders):
        return int(2 * len(s) > n and (0 in s or len(outsiders) <= 1))

    def query(partition):
        return {s: worth(s, [b for b in partition if b != s]) for s in partition}

    draws = ceil(3 / 0.01 ** 2)
    shares, calls = sample(n, query, draws, seed=173)
    exact = exact_payments(n, worth)
    assert sum(exact) == 1
    assert calls <= draws * ceil(log2(n)) and abs(sum(shares) - 1) < 1e-12
    out = [
        f"draws {draws}, seed 173, queries {calls} (bound draws * ceil(log2 n) = {draws * ceil(log2(n))})",
        "estimated " + " ".join(f"{x:.5f}" for x in shares),
        "exact     " + " ".join(str(x) for x in exact),
        f"largest absolute error {max(abs(a - float(b)) for a, b in zip(shares, exact)):.5f}",
    ]
    print("\n".join(out))
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")
