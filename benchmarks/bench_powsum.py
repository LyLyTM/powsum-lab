"""Benchmark / exploration tables for powsum-lab (15 tables).

Run:  python3 benchmarks/bench_powsum.py
Exact tables are proven by branch-and-bound; heuristic rows are
labelled.  Seeds are fixed everywhere.
"""

import random
import statistics
import sys
import time
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from powsum_lab.core import (  # noqa: E402
    asymptotic,
    best_arithmetic_progression,
    best_interval,
    brute_p,
    candidates,
    count_valid_by_size,
    exact_p,
    exact_saturation,
    greedy,
    is_power,
    is_valid,
    iterated_local_search,
    margin_by_subset_size,
    maximal_greedy_sizes,
    pair_conflict_density,
    randomized_greedy,
    scaled,
    sum_profile,
)


def table(title):
    print(f"\n=== {title} ===")


def ils_from_interval(N, r, rounds=300, seed=2):
    length, (a, b) = best_interval(N, r)
    A = list(range(a, b + 1))
    pool = sorted(
        {x for x in range(a - 3 * length, b + 3 * length + 1)
         if 2 <= x <= N and not is_power(x, r)}
        | {x for x in range(2, 60) if not is_power(x, r)})
    B = iterated_local_search(N, r, A=A, rounds=rounds, seed=seed, pool=pool)
    return length, (a, b), B


def main():
    t0 = time.time()

    table("1. Exact p(N,2) vs (80N/21)^(1/3)  [proven]")
    print("N   p  asym  p/asym  p^3/N (limit 80/21=3.810)  nodes  optimal A")
    exact_r2 = {}
    for N in (10, 20, 30, 40, 50, 60, 70, 80):
        res = exact_p(N, 2)
        exact_r2[N] = res
        print(f"{N:<4}{res['p']:<3}{asymptotic(N, 2):<6.2f}"
              f"{res['p'] / asymptotic(N, 2):<8.3f}"
              f"{float(scaled(N, 2, res['p'])):<27.3f}"
              f"{res['nodes']:<9}{res['A']}")

    table("2. Jump points of p(N,2), N=1..60  [proven]")
    seq = []
    for N in range(1, 61):
        seq.append(exact_p(N, 2, seed_trials=20)["p"])
    print("p(N,2) N=1..60:", seq)
    jumps = [(N + 1, seq[N]) for N in range(1, 60) if seq[N] > seq[N - 1]]
    print("jumps (first N reaching each value):", jumps)

    table("3. Exact p(N,3), p(N,4) vs (2N^(r-1))^(1/(r+1))  [proven]")
    print("r  N   p  asym  p/asym  scaled (limit 2)  optimal A")
    for r, Ns in ((3, (20, 30, 40, 50)), (4, (20, 30, 40))):
        for N in Ns:
            res = exact_p(N, r)
            print(f"{r:<3}{N:<4}{res['p']:<3}{asymptotic(N, r):<6.2f}"
                  f"{res['p'] / asymptotic(N, r):<8.3f}"
                  f"{float(scaled(N, r, res['p'])):<18.3f}{res['A']}")

    table("4. Brute-force oracle agreement + number of optimal sets")
    print("r  N   p  #optimal  example")
    for r in (2, 3, 4):
        for N in (16, 20):
            p, count, example = brute_p(N, r)
            assert p == exact_p(N, r)["p"]
            print(f"{r:<3}{N:<4}{p:<3}{count:<10}{example}")

    table("5. Number of valid sets by size  [exact DFS]")
    for N, r in ((30, 2), (40, 2), (30, 3)):
        counts = count_valid_by_size(N, r)
        total = sum(counts.values())
        print(f"N={N} r={r} total={total} by size:",
              [counts[k] for k in sorted(counts)])

    table("6. Truncated bounds: only subset sums of <= s elements avoid powers")
    print("r  N   s=1  s=2  s=3  s=4  full p")
    for N, r in ((50, 2), (35, 3), (30, 4)):
        vals = [exact_p(N, r, max_subset_size=s)["p"] for s in (1, 2, 3, 4)]
        vals.append(exact_p(N, r)["p"])
        print(f"{r:<3}{N:<4}" + "  ".join(f"{v:<4}" for v in vals))

    table("7. Best interval construction vs asymptotic  [exact scan]")
    print("r  N     interval  [a,b]        asym  interval/asym  a/N")
    for r in (2, 3, 4):
        for N in (100, 200, 500, 1000, 2000):
            length, (a, b) = best_interval(N, r)
            print(f"{r:<3}{N:<6}{length:<10}[{a},{b}]"
                  f"{'':<6}{asymptotic(N, r):<6.1f}"
                  f"{length / asymptotic(N, r):<15.3f}{a / N:.3f}")

    table("8. Best arithmetic progression vs interval vs p  [exact scan]")
    print("r  N    AP len  (a,d)     interval  p (exact or heuristic LB)")
    for r, N in ((2, 50), (2, 100), (2, 200), (3, 100), (3, 200), (4, 100)):
        ap_len, ad = best_arithmetic_progression(N, r)
        int_len, _ = best_interval(N, r)
        if N <= 80:
            p = exact_p(N, r)["p"]
        else:
            p = max(len(randomized_greedy(N, r, trials=100, seed=1)),
                    len(ils_from_interval(N, r)[2]))
        print(f"{r:<3}{N:<5}{ap_len:<8}{str(ad):<10}{int_len:<10}{p}")

    table("9. Structure of optimal sets  [proven optima]")
    print("r  N   |A|  min max  gaps              distinct sums  collisions  margin")
    for N, r in ((40, 2), (50, 2), (60, 2), (80, 2), (40, 3), (40, 4)):
        A = exact_p(N, r)["A"]
        prof = sum_profile(A, r)
        print(f"{r:<3}{N:<4}{len(A):<5}{prof['min']:<4}{prof['max']:<5}"
              f"{str(prof['gaps']):<18}{prof['distinct_sums']:<15}"
              f"{prof['collisions']:<12}{prof['margin']}")

    table("10. Margin to nearest power, by subset size")
    for N, r in ((50, 2), (80, 2), (40, 3)):
        A = exact_p(N, r)["A"]
        by_size = margin_by_subset_size(A, r)
        print(f"N={N} r={r} A={A}")
        print("   size:distance",
              {j: v[0] for j, v in by_size.items()})

    table("11. Heuristic lower bounds, r=2, large N  [seeded, not proven]")
    print("N     interval  ILS-from-interval  randomized greedy  asym  scaled(ILS)")
    for N in (100, 200, 500, 1000, 2000):
        length, _, B = ils_from_interval(N, 2)
        g = randomized_greedy(N, 2, trials=100, seed=1)
        print(f"{N:<6}{length:<10}{len(B):<19}{len(g):<19}"
              f"{asymptotic(N, 2):<6.1f}{float(scaled(N, 2, len(B))):.3f}")

    table("12. Heuristic lower bounds, r=3 and r=4, large N  [seeded]")
    print("r  N     interval  ILS-from-interval  asym  scaled(ILS, limit 2)")
    for r in (3, 4):
        for N in (200, 500, 1000, 2000):
            length, _, B = ils_from_interval(N, r)
            print(f"{r:<3}{N:<6}{length:<10}{len(B):<19}"
                  f"{asymptotic(N, r):<6.1f}{float(scaled(N, r, len(B))):.3f}")

    table("13. Saturation: smallest maximal valid set + greedy maximal sizes")
    print("r  N   exact saturation  #smallest  example")
    for N, r in ((24, 2), (30, 2), (40, 2), (50, 2), (30, 3), (40, 3)):
        size, count, example = exact_saturation(N, r)
        print(f"{r:<3}{N:<4}{size:<18}{count:<11}{example}")
    for N, r in ((100, 2), (200, 2), (100, 3)):
        sizes = maximal_greedy_sizes(N, r, trials=200, seed=3)
        print(f"random greedy maximal N={N} r={r}: min={min(sizes)} "
              f"mean={statistics.mean(sizes):.2f} max={max(sizes)}")

    table("14. Greedy order sensitivity (N=100, r=2)")
    pool = candidates(100, 2)
    print("descending:", len(greedy(100, 2)))
    print("ascending :", len(greedy(100, 2, order=sorted(pool))))
    rng = random.Random(4)
    sizes = []
    for _ in range(200):
        order = pool[:]
        rng.shuffle(order)
        sizes.append(len(greedy(100, 2, order=order, pool=pool)))
    print(f"random    : min={min(sizes)} mean={statistics.mean(sizes):.2f} "
          f"max={max(sizes)}")
    top_half = [x for x in pool if x > 50]
    print("descending, pool = top half only:",
          len(greedy(100, 2, pool=top_half)))
    print("descending, pool = bottom half only:",
          len(greedy(100, 2, pool=[x for x in pool if x <= 50])))

    table("15. Pair conflicts vs higher-order conflicts")
    print("r  N    candidates  pair-conflict density")
    for r in (2, 3, 4):
        for N in (50, 100, 200):
            print(f"{r:<3}{N:<5}{len(candidates(N, r)):<12}"
                  f"{float(pair_conflict_density(N, r)):.4f}")
    # triples that are pairwise fine but whose total is a power
    for N, r in ((50, 2), (50, 3)):
        cand = candidates(N, r)
        pair_ok = triple_bad = 0
        for x, y, z in combinations(cand, 3):
            if is_power(x + y, r) or is_power(x + z, r) or is_power(y + z, r):
                continue
            pair_ok += 1
            if is_power(x + y + z, r):
                triple_bad += 1
        print(f"N={N} r={r}: pairwise-ok triples={pair_ok}, "
              f"of which total is a power={triple_bad} "
              f"({triple_bad / pair_ok:.3f})")
        assert is_valid(exact_r2[50]["A"], 2)

    print(f"\nTotal benchmark time: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
