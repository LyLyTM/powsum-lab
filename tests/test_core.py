import unittest
from fractions import Fraction

from powsum_lab.core import (
    asymptotic,
    best_arithmetic_progression,
    best_interval,
    brute_p,
    candidates,
    count_valid_by_size,
    enumerate_optimal,
    exact_p,
    exact_saturation,
    greedy,
    is_power,
    is_valid,
    iterated_local_search,
    margin,
    margin_by_subset_size,
    maximal_greedy_sizes,
    pair_conflict_density,
    power_mask,
    powers_upto,
    randomized_greedy,
    scaled,
    subset_sums,
    sum_profile,
    witness,
)


class TestPowers(unittest.TestCase):
    def test_powers_upto(self):
        self.assertEqual(powers_upto(2, 30), [1, 4, 9, 16, 25])
        self.assertEqual(powers_upto(3, 30), [1, 8, 27])
        self.assertEqual(powers_upto(4, 100), [1, 16, 81])

    def test_is_power(self):
        for x, r in [(1, 2), (64, 2), (64, 3), (64, 6), (2**30, 5)]:
            self.assertTrue(is_power(x, r))
        for x, r in [(0, 2), (2, 2), (63, 3), (65, 3), (10**18 + 1, 2)]:
            self.assertFalse(is_power(x, r))

    def test_power_mask(self):
        mask = power_mask(2, 30)
        self.assertEqual([s for s in range(31) if (mask >> s) & 1],
                         [1, 4, 9, 16, 25])

    def test_candidates_exclude_powers_and_one(self):
        self.assertEqual(candidates(10, 2), [2, 3, 5, 6, 7, 8, 10])
        self.assertNotIn(1, candidates(100, 3))


class TestValidity(unittest.TestCase):
    def test_subset_sums(self):
        self.assertEqual(subset_sums([2, 3, 7]), {0, 2, 3, 5, 7, 9, 10, 12})

    def test_valid_and_invalid(self):
        self.assertTrue(is_valid([2, 3], 2))          # sums 2,3,5
        self.assertFalse(is_valid([2, 2], 2))         # duplicate
        self.assertFalse(is_valid([1, 2], 2))         # 1 = 1^2
        self.assertFalse(is_valid([4], 2))            # singleton power
        self.assertFalse(is_valid([2, 7], 2))         # 2+7 = 9
        self.assertFalse(is_valid([2, 6], 3))         # 2+6 = 8
        self.assertTrue(is_valid([], 2))

    def test_witness(self):
        w = witness([2, 7, 11], 2)
        self.assertIsNotNone(w)
        subset, power = w
        self.assertEqual(sum(subset), power)
        self.assertTrue(is_power(power, 2))
        self.assertIsNone(witness([2, 3, 10], 2))


class TestExact(unittest.TestCase):
    def test_known_values_r2(self):
        for N, p in [(20, 6), (30, 7), (40, 9), (50, 9), (60, 9)]:
            res = exact_p(N, 2)
            self.assertTrue(res["proven"])
            self.assertEqual(res["p"], p, N)
            self.assertTrue(is_valid(res["A"], 2))

    def test_known_values_r3_r4(self):
        self.assertEqual(exact_p(30, 3)["p"], 10)
        self.assertEqual(exact_p(40, 3)["p"], 11)
        self.assertEqual(exact_p(30, 4)["p"], 11)
        self.assertEqual(exact_p(40, 4)["p"], 13)

    def test_brute_agrees(self):
        for r in (2, 3, 4):
            for N in (12, 16):
                p, count, example = brute_p(N, r)
                self.assertEqual(p, exact_p(N, r)["p"], (N, r))
                self.assertGreaterEqual(count, 1)
                self.assertTrue(is_valid(example, r))

    def test_monotone_in_N(self):
        ps = [exact_p(N, 2)["p"] for N in range(10, 41, 5)]
        self.assertEqual(ps, sorted(ps))

    def test_truncated_bounds_decrease(self):
        vals = [exact_p(40, 2, max_subset_size=s)["p"]
                for s in (1, 2, 3, 4)]
        self.assertEqual(vals, sorted(vals, reverse=True))
        self.assertEqual(vals[0], len(candidates(40, 2)))
        self.assertGreaterEqual(vals[-1], exact_p(40, 2)["p"])

    def test_budget_reports_unproven(self):
        res = exact_p(80, 2, node_limit=10)
        self.assertFalse(res["proven"])
        self.assertTrue(is_valid(res["A"], 2))

    def test_count_valid_by_size(self):
        counts = count_valid_by_size(30, 2)
        self.assertEqual(counts[0], 1)
        self.assertEqual(counts[1], len(candidates(30, 2)))
        self.assertEqual(max(counts), exact_p(30, 2)["p"])
        self.assertEqual(counts[7], 47)

    def test_enumerate_optimal(self):
        opts = enumerate_optimal(20, 2)
        p, count, _ = brute_p(20, 2)
        self.assertEqual(len(opts), count)
        for A in opts:
            self.assertEqual(len(A), p)
            self.assertTrue(is_valid(A, 2))


class TestConstructions(unittest.TestCase):
    def test_best_interval_valid_and_optimal_small(self):
        length, (a, b) = best_interval(50, 2)
        self.assertEqual(length, b - a + 1)
        self.assertTrue(is_valid(list(range(a, b + 1)), 2))
        self.assertLessEqual(length, exact_p(50, 2)["p"])

    def test_interval_large_known(self):
        self.assertEqual(best_interval(1000, 2), (16, (627, 642)))
        self.assertEqual(best_interval(1000, 4)[0], 55)

    def test_best_ap_at_least_interval(self):
        for N, r in [(50, 2), (50, 3)]:
            ap_len, (a, d) = best_arithmetic_progression(N, r)
            self.assertGreaterEqual(ap_len, best_interval(N, r)[0])
            A = [a + i * d for i in range(ap_len)]
            self.assertTrue(is_valid(A, r))
            self.assertLessEqual(A[-1], N)

    def test_greedy_maximal(self):
        A = greedy(60, 2)
        self.assertTrue(is_valid(A, 2))
        for x in candidates(60, 2):
            if x not in A:
                self.assertFalse(is_valid(A + [x], 2))

    def test_randomized_and_ils_valid(self):
        A = randomized_greedy(100, 2, trials=50, seed=5)
        self.assertTrue(is_valid(A, 2))
        B = iterated_local_search(100, 2, A=A, rounds=50, seed=5)
        self.assertTrue(is_valid(B, 2))
        self.assertGreaterEqual(len(B), len(A))

    def test_ils_from_interval_beats_interval(self):
        length, (a, b) = best_interval(1000, 2)
        A = list(range(a, b + 1))
        pool = sorted({x for x in range(a - 3 * length, b + 3 * length + 1)
                       if 2 <= x <= 1000 and not is_power(x, 2)}
                      | {x for x in range(2, 60) if not is_power(x, 2)})
        B = iterated_local_search(1000, 2, A=A, rounds=300, seed=2,
                                  pool=pool)
        self.assertTrue(is_valid(B, 2))
        self.assertGreater(len(B), length)


class TestProfiles(unittest.TestCase):
    def test_margin(self):
        d, s, p = margin([2, 3], 2)  # sums 2,3,5; nearest squares 1,4,4
        self.assertEqual(d, 1)
        self.assertEqual(abs(s - p), 1)
        self.assertEqual(margin([2, 7], 2)[0], 0)  # invalid: 9

    def test_margin_by_size(self):
        A = exact_p(40, 2)["A"]
        by_size = margin_by_subset_size(A, 2)
        self.assertEqual(sorted(by_size), list(range(1, len(A) + 1)))
        self.assertTrue(all(v[0] >= 1 for v in by_size.values()))
        self.assertEqual(min(v[0] for v in by_size.values()),
                         margin(A, 2)[0])

    def test_sum_profile(self):
        prof = sum_profile([2, 3, 7], 2)
        self.assertEqual(prof["distinct_sums"], 8)
        self.assertEqual(prof["collisions"], 0)
        prof2 = sum_profile([2, 3, 5], 2)  # 2+3 = 5 collision
        self.assertEqual(prof2["collisions"], 1)

    def test_saturation(self):
        size, count, example = exact_saturation(24, 2)
        self.assertEqual(size, 4)
        self.assertTrue(is_valid(example, 2))
        for x in candidates(24, 2):
            if x not in example:
                self.assertFalse(is_valid(example + [x], 2))

    def test_maximal_greedy_sizes(self):
        sizes = maximal_greedy_sizes(60, 2, trials=30, seed=1)
        self.assertEqual(len(sizes), 30)
        p60 = exact_p(60, 2)["p"]
        self.assertTrue(all(1 <= s <= p60 for s in sizes))

    def test_scaled_exact_fraction(self):
        self.assertEqual(scaled(80, 2, 11), Fraction(1331, 80))
        self.assertEqual(scaled(50, 3, 13), Fraction(13**4, 50**2))
        self.assertAlmostEqual(asymptotic(210, 2), (800) ** (1 / 3))

    def test_pair_conflict_density(self):
        dens = pair_conflict_density(50, 2)
        self.assertIsInstance(dens, Fraction)
        self.assertTrue(0 < dens < Fraction(1, 5))


if __name__ == "__main__":
    unittest.main()
