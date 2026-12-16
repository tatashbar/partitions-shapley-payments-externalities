#!/usr/bin/env python3
"""Sections 4 and 5 of "How Many Partitions Must We Observe?": exact checks of the
completions w_j used in the lower bounds of Theorem 1, on small player sets.

For n = 4, ..., 8 and both signs, with small cutoffs in place of the asymptotic ones
(positive class: at most L = 1 outsider block; negative class: every outsider block of
size at most A = 2), the program builds the base game b,
a seed set (every winning projection cell, plus four winning queried cells chosen by a
fixed rule), and the completion w_0 of Section 4 (j = 0). It checks, over every cell:

  * b and w_0 lie in the class: binary worths, grand worth one, entry (one added
    player at a time, which implies entry), the sign condition (one merger of two outsider
    blocks at a time, which implies it for every coarsening), merger superadditivity for
    every collection of at least two blocks of every partition (Lemma 4);
  * w_0 agrees with b on every projection cell and on every cell of each queried
    partition (Lemma 5);
  * the gap x_0(w_0) - x_0(b) computed by the Shapley formula equals the formula of
    Lemma 6.

With the projection seeds only, it also checks the facts used in the randomized lower
bound (Lemma 8): the n completions w_0, ..., w_{n-1} give player j the same payment, the other
players equal payments, and every query partition has at most two distinct answers
across the n completions.

These are checks of the finite constructions only; the asymptotic estimates of Section 5
are proved in the text. Exact rational arithmetic; standard library only.
Run from any folder: python3 -I forced_cells.py   (about 1 minute)
Writes ../results/forced_cells.out (the printed output).
"""
import pathlib
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod

OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "forced_cells.out"
lines = []


def say(*parts):
    text = " ".join(str(p) for p in parts)
    print(text)
    lines.append(text)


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


def restrict(q, a):
    return frozenset(b & a for b in q if b & a)


def coarser(q, r):
    """q is coarser than or equal to r: every block of r lies in a block of q."""
    return all(any(b <= c for c in q) for b in r)


def discrete(q):
    return all(len(b) == 1 for b in q)


def cycle_mass(blocks, size):
    return F(prod(factorial(len(b) - 1) for b in blocks), factorial(size))


def shapley(v, n):
    full = frozenset(range(n))
    x = []
    for i in range(n):
        tot = F(0)
        for s, val in v.items():
            if i not in s:
                tot += F(factorial(len(s)) * factorial(n - len(s) - 1), factorial(n)) * (v[s | {i}] - val)
        x.append(tot)
    assert sum(x) == v[full] - v[frozenset()]
    return x


def run(n, sign):
    N = frozenset(range(n))
    parts = list(set_partitions(range(n)))
    cells = [(s, frozenset(c for c in p if c != s)) for p in parts for s in p]   # includes (N, {})
    L, A = 1, 2

    def b(s, q):
        if s == N:
            return 1
        ok = len(q) <= L if sign == "positive" else max(len(c) for c in q) <= A
        return int(2 * len(s) > n and ok)

    free_seeds = [(s, q) for s, q in cells if s != N and discrete(q) and b(s, q)]
    candidates = sorted(((s, q) for s, q in cells if s != N and not discrete(q) and b(s, q) and 0 not in s),
                        key=lambda c: (len(c[0]), sorted(c[0]), sorted(map(sorted, c[1]))))
    step = max(1, len(candidates) // 4)
    query_seeds = candidates[::step][:4]

    def completion(j, seeds):
        def forced(s, q):
            for t, r in seeds:
                if t <= s:
                    u = restrict(r, N - s)
                    if (coarser(q, u) if sign == "positive" else coarser(u, q)):
                        return True
            return False
        return {(s, q): int(b(s, q) and (j in s or forced(s, q))) for s, q in cells}

    def check_class(w, name):
        for s, q in cells:
            assert w[(s, q)] in (0, 1)
            if s == N:
                assert w[(s, q)] == 1
                continue
            for i in N - s:                                  # entry
                assert w[(s, q)] <= w[(s | {i}, restrict(q, N - s - {i}))], (name, "entry")
            for c1, c2 in combinations(q, 2):                # sign
                q2 = (q - {c1, c2}) | {c1 | c2}
                assert (w[(s, q)] <= w[(s, q2)]) if sign == "positive" else (w[(s, q)] >= w[(s, q2)]), (name, "sign")
        for p in parts:                                      # merger superadditivity
            pset = frozenset(p)
            for k in range(2, len(p) + 1):
                for coll in combinations(p, k):
                    union = frozenset().union(*coll)
                    before = sum(w[(c, pset - {c})] for c in coll)
                    assert before <= w[(union, pset - set(coll))], (name, "merger")

    def payments(w):
        v = {frozenset(): F(0)}
        for s, q in cells:
            v[s] = v.get(s, F(0)) + cycle_mass(q, n - len(s)) * w[(s, q)]
        return shapley(v, n)

    bmap = {(s, q): b(s, q) for s, q in cells}
    check_class(bmap, "b")
    xb = payments(bmap)
    assert set(xb) == {F(1, n)}

    seeds = free_seeds + query_seeds
    w0 = completion(0, seeds)
    check_class(w0, "w_0")
    for s, q in free_seeds:
        assert w0[(s, q)] == bmap[(s, q)]
    for s, q in cells:
        if discrete(q):
            assert w0[(s, q)] == bmap[(s, q)]
    for t, r in query_seeds:
        pset = r | {t}
        for c in pset:
            assert w0[(c, pset - {c})] == bmap[(c, pset - {c})]
    gap = payments(w0)[0] - F(1, n)
    # Lemma 6: gap = (1/n) sum over m of Pr{b = 1, unforced}, S uniform among (n-m)-sets without 0.
    formula = F(0)
    for s, q in cells:
        if s != N and 0 not in s and bmap[(s, q)] and not w0[(s, q)]:
            m = n - len(s)
            formula += cycle_mass(q, m) / F(sum(1 for _ in combinations(range(n - 1), n - m)))
    assert gap == formula / n
    say(f"  n={n} {sign}: {len(cells)} cells, {len(free_seeds)} projection seeds, "
        f"{len(query_seeds)} queried seeds; class and agreement checks passed; gap x_0(w_0) - 1/n = {gap}")

    # Randomized lower bound: projection seeds only, all labels j.
    ws = [completion(j, free_seeds) for j in range(n)]
    gaps = set()
    for j, w in enumerate(ws):
        if j == 0:
            check_class(w, "w_0 free")
        x = payments(w)
        gaps.add(x[j] - F(1, n))
        assert len({x[i] for i in range(n) if i != j}) == 1
        assert x[j] >= max(x[i] for i in range(n) if i != j)
    assert len(gaps) == 1
    most = 0
    for p in parts:
        pset = frozenset(p)
        answers = {tuple(w[(c, pset - {c})] for c in p) for w in ws}
        most = max(most, len(answers))
    assert most <= 2
    say(f"  n={n} {sign}: projection seeds only: common gap {gaps.pop()}, "
        f"at most {most} distinct answers per query partition across the {n} completions")


say("Completions of Section 4 (exact):")
for n in range(4, 9):
    for sign in ("positive", "negative"):
        run(n, sign)

OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
