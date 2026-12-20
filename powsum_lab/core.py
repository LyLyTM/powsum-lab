"""Exact simulation of subset sums avoiding perfect powers.

Paper: Shi-Qiang Chen, "Subset sums avoiding perfect powers"
(arXiv:2612.28998, submitted 17 Dec 2026).  Only the abstract was
available in HTML when this lab was built, so the lab implements the
problem and the two asymptotic theorems stated there from scratch:

    p(N, r) = max{|A| : A subseteq [N], Sigma(A) cap P_r = empty}
    p(N, 2) ~ (80N/21)^(1/3)                       (Erdos' problem)
    p(N, r) ~ (2 N^(r-1))^(1/(r+1))   for fixed r >= 3
            (Alon-Freiman conjecture: false for r = 2, true for r >= 3)

Sigma(A) is the set of subset sums of A (the empty sum 0 is never an
r-th power for r >= 2, so it is harmless), P_r = {1^r, 2^r, ...}.
Note 1 = 1^r, so 1 can never belong to A, and neither can any r-th
power itself.

Everything exact here is integer / bitset arithmetic from the standard
library: subset sums are a Python int used as a bitset, the power set
is another bitset, and compatibility of a new element x with A is the
single test ``(sums << x) & power_mask == 0``.  Heuristics are
labelled as such and always take an explicit seed.
"""

from __future__ import annotations

import random
import time
from fractions import Fraction
from itertools import combinations

__all__ = [
    "powers_upto",
    "power_mask",
    "is_power",
    "subset_sums",
    "sums_bitset",
    "is_valid",
    "witness",
    "candidates",
    "greedy",
    "randomized_greedy",
    "iterated_local_search",
    "best_interval",
    "best_arithmetic_progression",
    "exact_p",
    "brute_p",
    "count_valid_by_size",
    "enumerate_optimal",
    "exact_saturation",
    "maximal_greedy_sizes",
    "margin",
    "margin_by_subset_size",
    "sum_profile",
    "asymptotic",
    "scaled",
    "pair_conflict_density",
]


# ---------------------------------------------------------------- powers


def powers_upto(r: int, hi: int) -> list[int]:
    """All r-th powers 1^r, 2^r, ... that are <= hi."""
    out = []
    i = 1
    while i**r <= hi:
        out.append(i**r)
        i += 1
    return out


def power_mask(r: int, hi: int) -> int:
    """Bitset with bit s set iff s is an r-th power and s <= hi."""
    mask = 0
    for p in powers_upto(r, hi):
        mask |= 1 << p
    return mask


def _iroot(x: int, r: int) -> int:
    """Floor of the r-th root of x >= 0, by binary search."""
    if x < 2:
        return x
    lo, hi = 1, 1 << ((x.bit_length() + r - 1) // r + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid**r <= x:
            lo = mid
        else:
            hi = mid - 1
    return lo


def is_power(x: int, r: int) -> bool:
    return x >= 1 and _iroot(x, r) ** r == x


# ---------------------------------------------------------------- validity


def subset_sums(A) -> set[int]:
    sums = {0}
    for x in A:
        sums |= {s + x for s in sums}
    return sums


def sums_bitset(A) -> int:
    bits = 1
    for x in A:
        bits |= bits << x
    return bits


def is_valid(A, r: int) -> bool:
    """True iff no (nonempty) subset sum of A is an r-th power."""
    A = list(A)
    if len(set(A)) != len(A) or any(x < 1 for x in A):
        return False
    return not (sums_bitset(A) & power_mask(r, sum(A)))


def witness(A, r: int):
    """A subset of A whose sum is an r-th power, or None if A is valid.

    Returns (subset_tuple, power).  Dynamic programming over subset
    sums with parent pointers; exact.
    """
    parent = {0: None}  # sum -> (previous sum, element used)
    for x in A:
        for s in list(parent):
            if s + x not in parent:
                parent[s + x] = (s, x)
    for s in parent:
        if s >= 1 and is_power(s, r):
            subset = []
            cur = s
            while parent[cur] is not None:
                prev, x = parent[cur]
                subset.append(x)
                cur = prev
            return tuple(sorted(subset)), s
    return None


def candidates(N: int, r: int) -> list[int]:
    """Elements of [N] that can appear in a valid set at all."""
    return [x for x in range(2, N + 1) if not is_power(x, r)]


# ---------------------------------------------------------------- heuristics


def greedy(N: int, r: int, order=None, pool=None) -> list[int]:
    """Greedy maximal valid set scanning ``order`` (default descending).

    ``pool`` restricts the universe (default: all candidates in [N]).
    The result is maximal with respect to the pool, not maximum.
    """
    if pool is None:
        pool = candidates(N, r)
    if order is None:
        order = sorted(pool, reverse=True)
    pm = power_mask(r, N * max(1, len(pool)))
    sums = 1
    A = []
    for x in order:
        if (sums << x) & pm:
            continue
        sums |= sums << x
        A.append(x)
    return sorted(A)


def randomized_greedy(N: int, r: int, trials: int = 200, seed: int = 0,
                      pool=None) -> list[int]:
    """Best of ``trials`` random-order greedy runs (seeded)."""
    if pool is None:
        pool = candidates(N, r)
    rng = random.Random(seed)
    best = greedy(N, r, pool=pool)
    asc = greedy(N, r, order=sorted(pool), pool=pool)
    if len(asc) > len(best):
        best = asc
    for _ in range(trials):
        order = pool[:]
        rng.shuffle(order)
        A = greedy(N, r, order=order, pool=pool)
        if len(A) > len(best):
            best = A
    return best


def iterated_local_search(N: int, r: int, A=None, rounds: int = 200,
                          seed: int = 0, pool=None) -> list[int]:
    """ILS heuristic: remove a few elements, refill greedily at random.

    Always returns a valid set at least as large as the starting set.
    """
    if pool is None:
        pool = candidates(N, r)
    rng = random.Random(seed)
    pm = power_mask(r, N * max(1, len(pool)))
    if A is None:
        A = randomized_greedy(N, r, trials=50, seed=seed, pool=pool)
    best = sorted(A)
    current = list(best)
    for _ in range(rounds):
        if not current:
            break
        t = rng.randint(1, max(1, len(current) // 3))
        keep = current[:]
        for _ in range(min(t, len(keep))):
            keep.pop(rng.randrange(len(keep)))
        sums = sums_bitset(keep)
        rest = [x for x in pool if x not in keep]
        rng.shuffle(rest)
        cand = list(keep)
        for x in rest:
            if (sums << x) & pm:
                continue
            sums |= sums << x
            cand.append(x)
        cand.sort()
        if len(cand) >= len(current):
            current = cand
        if len(cand) > len(best):
            best = cand
    return best


# ---------------------------------------------------------------- constructions


def best_interval(N: int, r: int):
    """Longest contiguous interval [a, b] subseteq [N] that is valid.

    Exact scan: for each left end a, extend b until the interval first
    becomes invalid (adding elements can only create new subset sums,
    so the first failure ends that a).  Returns (length, (a, b)).
    """
    pm = power_mask(r, N * N)
    best_len, best_ab = 0, None
    for a in range(2, N + 1):
        if is_power(a, r):
            continue
        sums = 1
        for b in range(a, N + 1):
            if (sums << b) & pm:
                break
            sums |= sums << b
            if b - a + 1 > best_len:
                best_len, best_ab = b - a + 1, (a, b)
    return best_len, best_ab


def best_arithmetic_progression(N: int, r: int):
    """Longest valid arithmetic progression inside [N].  Exact scan.

    Returns (length, (a, d)) for A = {a, a+d, ..., a+(length-1)d}.
    d = 1 recovers the interval construction.
    """
    pm = power_mask(r, N * N)
    best_len, best_ad = 0, None
    for d in range(1, N):
        # an AP of length L with difference d needs a + (L-1)d <= N
        for a in range(2, N + 1):
            if is_power(a, r):
                continue
            sums = 1
            length = 0
            x = a
            while x <= N:
                if (sums << x) & pm:
                    break
                sums |= sums << x
                length += 1
                if length > best_len:
                    best_len, best_ad = length, (a, d)
                x += d
    return best_len, best_ad


# ---------------------------------------------------------------- exact solver


class _BudgetExceeded(Exception):
    pass


def _seed_lower_bound(N, r, max_subset_size, trials, seed):
    """A valid (possibly truncated) set used to seed branch-and-bound."""
    if max_subset_size is None:
        A = randomized_greedy(N, r, trials=trials, seed=seed)
        length, ab = best_interval(N, r)
        if ab is not None and length > len(A):
            A = list(range(ab[0], ab[1] + 1))
        A = iterated_local_search(N, r, A=A, rounds=100, seed=seed)
        return A
    # truncated problem: greedy with layered sums
    pm = power_mask(r, N * N)
    layers = [1] + [0] * max_subset_size
    A = []
    for x in sorted(candidates(N, r), reverse=True):
        if any((layers[j] << x) & pm for j in range(max_subset_size)):
            continue
        for j in range(max_subset_size - 1, -1, -1):
            layers[j + 1] |= layers[j] << x
        A.append(x)
    return sorted(A)


def exact_p(N: int, r: int, max_subset_size=None, node_limit=None,
            time_limit=None, seed_trials: int = 100, seed: int = 0):
    """Exact p(N, r) by branch-and-bound, or a lower bound if budgeted out.

    Branching picks the largest remaining candidate; including it
    filters the candidate list to elements still compatible with the
    enlarged set (subset-sum bitset test), excluding it drops it.
    The bound is |A| + |remaining candidates|.

    With ``max_subset_size = s`` only subset sums of at most s elements
    must avoid r-th powers (s = 1: singletons, s = 2: also pairs, ...);
    the value is then an upper bound on p(N, r), decreasing in s.

    Returns dict(p, A, nodes, proven).  ``proven`` is False iff a node
    or time budget stopped the search; then p = |A| is only a lower
    bound (for the truncated problem, a lower bound on that value).
    """
    cand = candidates(N, r)
    pm = power_mask(r, N * max(1, len(cand)))
    best = _seed_lower_bound(N, r, max_subset_size, seed_trials, seed)
    nodes = 0
    t0 = time.time()

    if max_subset_size is None:
        def compatible(sums, x):
            return not ((sums << x) & pm)

        def extend(sums, x):
            return sums | (sums << x)

        init = 1
    else:
        s = max_subset_size

        def compatible(layers, x):
            return not any((layers[j] << x) & pm for j in range(s))

        def extend(layers, x):
            out = list(layers)
            for j in range(s - 1, -1, -1):
                out[j + 1] |= layers[j] << x
            return out

        init = [1] + [0] * s

    def dfs(A, state, rest):
        nonlocal best, nodes
        nodes += 1
        if node_limit is not None and nodes > node_limit:
            raise _BudgetExceeded
        if time_limit is not None and nodes % 4096 == 0 \
                and time.time() - t0 > time_limit:
            raise _BudgetExceeded
        if len(A) + len(rest) <= len(best):
            return
        if not rest:
            if len(A) > len(best):
                best = list(A)
            return
        x = rest[-1]
        state2 = extend(state, x)
        rest_inc = [y for y in rest[:-1] if compatible(state2, y)]
        if len(A) + 1 > len(best):
            best = A + [x]
        dfs(A + [x], state2, rest_inc)
        dfs(A, state, rest[:-1])

    proven = True
    try:
        dfs([], init, cand)
    except _BudgetExceeded:
        proven = False
    return {"p": len(best), "A": sorted(best), "nodes": nodes,
            "proven": proven}


def brute_p(N: int, r: int):
    """p(N, r) by enumerating all subsets of [N]; oracle for small N.

    Returns (p, number of optimal sets, one optimal set).
    """
    best, count, example = -1, 0, []
    cand = candidates(N, r)
    for mask in range(1 << len(cand)):
        A = [cand[i] for i in range(len(cand)) if (mask >> i) & 1]
        if len(A) < best:
            continue
        if is_valid(A, r):
            if len(A) > best:
                best, count, example = len(A), 1, A
            else:
                count += 1
    return best, count, example


def count_valid_by_size(N: int, r: int) -> dict[int, int]:
    """Number of valid subsets of [N] of each size.  Exact DFS."""
    cand = candidates(N, r)
    pm = power_mask(r, N * max(1, len(cand)))
    counts: dict[int, int] = {}

    def dfs(size, sums, rest):
        counts[size] = counts.get(size, 0) + 1
        for i, x in enumerate(rest):
            sums2 = sums | (sums << x)
            rest2 = [y for y in rest[i + 1:] if not ((sums2 << y) & pm)]
            dfs(size + 1, sums2, rest2)

    dfs(0, 1, cand)
    return counts


def enumerate_optimal(N: int, r: int, limit: int = 100000):
    """All optimal valid sets (size p(N, r)), up to ``limit`` of them."""
    p = exact_p(N, r)["p"]
    cand = candidates(N, r)
    pm = power_mask(r, N * max(1, len(cand)))
    out = []

    def dfs(A, sums, rest):
        if len(out) >= limit:
            return
        if len(A) == p:
            out.append(sorted(A))
            return
        if len(A) + len(rest) < p:
            return
        x = rest[-1]
        sums2 = sums | (sums << x)
        dfs(A + [x], sums2,
            [y for y in rest[:-1] if not ((sums2 << y) & pm)])
        dfs(A, sums, rest[:-1])

    dfs([], 1, cand)
    return out


def exact_saturation(N: int, r: int):
    """Smallest maximal-by-inclusion valid subset of [N], by enumeration.

    Maximal means no element of [N] can be added.  Returns
    (size, number of smallest maximal sets, one example).  The DFS
    only visits valid sets, so this reaches larger N than enumerating
    all 2^N subsets.
    """
    cand = candidates(N, r)
    pm = power_mask(r, N * max(1, len(cand)))
    best, count, example = None, 0, None

    def dfs(A, sums, rest):
        nonlocal best, count, example
        if best is None or len(A) <= best:
            if all(((sums << x) & pm) for x in cand if x not in A):
                if best is None or len(A) < best:
                    best, count, example = len(A), 1, list(A)
                elif len(A) == best:
                    count += 1
        if best is not None and len(A) >= best:
            return
        for i, x in enumerate(rest):
            sums2 = sums | (sums << x)
            rest2 = [y for y in rest[i + 1:] if not ((sums2 << y) & pm)]
            dfs(A + [x], sums2, rest2)

    dfs([], 1, cand)
    return best, count, example


def maximal_greedy_sizes(N: int, r: int, trials: int = 200,
                         seed: int = 0) -> list[int]:
    """Sizes of random-order greedy maximal sets (heuristic sample)."""
    pool = candidates(N, r)
    rng = random.Random(seed)
    sizes = []
    for _ in range(trials):
        order = pool[:]
        rng.shuffle(order)
        sizes.append(len(greedy(N, r, order=order, pool=pool)))
    return sizes


# ---------------------------------------------------------------- profiles


def margin(A, r: int):
    """Closest approach of a subset sum to an r-th power.

    Returns (distance, subset_sum, nearest_power).  Distance 0 iff A
    is invalid.  The empty sum is excluded.
    """
    sums = subset_sums(A) - {0}
    best = None
    for s in sums:
        root = _iroot(s, r)
        for cand_p in (root**r, (root + 1) ** r):
            d = abs(s - cand_p)
            if best is None or d < best[0]:
                best = (d, s, cand_p)
    return best


def margin_by_subset_size(A, r: int) -> dict[int, tuple[int, int, int]]:
    """margin() restricted to subsets of each size j = 1..|A|."""
    A = sorted(A)
    out = {}
    for j in range(1, len(A) + 1):
        best = None
        for sub in combinations(A, j):
            s = sum(sub)
            root = _iroot(s, r)
            for cand_p in (root**r, (root + 1) ** r):
                d = abs(s - cand_p)
                if best is None or d < best[0]:
                    best = (d, s, cand_p)
        out[j] = best
    return out


def sum_profile(A, r: int) -> dict:
    """Distinct subset sums, collisions, and the closest power."""
    A = sorted(A)
    sums = subset_sums(A)
    return {
        "size": len(A),
        "distinct_sums": len(sums),
        "collisions": 2 ** len(A) - len(sums),
        "total": sum(A),
        "min": A[0] if A else None,
        "max": A[-1] if A else None,
        "gaps": [b - a for a, b in zip(A, A[1:])],
        "margin": margin(A, r) if A else None,
    }


def asymptotic(N: int, r: int) -> float:
    """The paper's asymptotic prediction for p(N, r)."""
    if r == 2:
        return (80 * N / 21) ** (1 / 3)
    return (2 * N ** (r - 1)) ** (1 / (r + 1))


def scaled(N: int, r: int, k: int) -> Fraction:
    """k rescaled so the theorem says it tends to a constant.

    r = 2: k^3 / N -> 80/21.  r >= 3: k^(r+1) / N^(r-1) -> 2.
    Exact Fraction.
    """
    if r == 2:
        return Fraction(k**3, N)
    return Fraction(k ** (r + 1), N ** (r - 1))


def pair_conflict_density(N: int, r: int) -> Fraction:
    """Fraction of candidate pairs {x, y} with x + y an r-th power."""
    cand = candidates(N, r)
    bad = sum(1 for x, y in combinations(cand, 2) if is_power(x + y, r))
    total = len(cand) * (len(cand) - 1) // 2
    return Fraction(bad, total) if total else Fraction(0)
