import random
import unittest
from collections import Counter
from fractions import Fraction
from math import factorial

from lubellposet.core import (
    author_bound,
    avoiding_coloring_search,
    avoiding_colorings_bruteforce,
    canonical_form,
    census_bruteforce,
    chain_distribution,
    complement_family,
    construction,
    construction_t,
    construction_value,
    count_legal,
    find_forbidden,
    forbidden_triples,
    full_rank,
    greedy_maximal,
    is_forbidden_triple,
    is_legal,
    local_search,
    lubell,
    max_lubell,
    mono_triples,
    profile,
    proper_sets,
    ramsey_upper_via_bound,
    rank_coloring,
)


class TestDefinitions(unittest.TestCase):
    def test_triple_counts(self):
        self.assertEqual([len(forbidden_triples(n)) for n in range(3, 7)],
                         [12, 192, 1980, 16800])

    def test_forbidden_triple_roles(self):
        # A={0} < B={0,1}, C={2} incomparable with both.
        self.assertTrue(is_forbidden_triple(0b001, 0b011, 0b100))
        # C comparable with B.
        self.assertFalse(is_forbidden_triple(0b001, 0b011, 0b010))
        # Antichain: no comparable pair at all.
        self.assertFalse(is_forbidden_triple(0b001, 0b010, 0b100))
        # Chain: C comparable with both.
        self.assertFalse(is_forbidden_triple(0b001, 0b011, 0b111))

    def test_empty_and_full_rejected(self):
        self.assertFalse(is_legal(4, [0]))
        self.assertFalse(is_legal(4, [0b1111]))
        self.assertTrue(is_legal(4, []))

    def test_oracle_agrees_with_triple_list(self):
        rng = random.Random(42)
        for n in (4, 5):
            sets = proper_sets(n)
            trips = [set(t) for t in forbidden_triples(n)]
            for _ in range(300):
                fam = [x for x in sets if rng.random() < 0.25]
                by_list = any(t <= set(fam) for t in trips)
                self.assertEqual(is_legal(n, fam), not by_list)


class TestConstruction(unittest.TestCase):
    def test_construction_legal_and_value(self):
        for n in range(4, 11):
            for pair in [(0, 1), (0, n - 1), (1, 2)]:
                fam = construction(n, pair)
                self.assertTrue(is_legal(n, fam), (n, pair))
                self.assertEqual(lubell(n, fam), construction_value(n))
                self.assertEqual(construction_value(n),
                                 1 + Fraction(2, n * (n - 1)))

    def test_complement_also_legal_same_value(self):
        for n in range(4, 9):
            fam = complement_family(n, construction(n))
            self.assertTrue(is_legal(n, fam))
            self.assertEqual(lubell(n, fam), construction_value(n))

    def test_bound_sharp_only_at_n4_among_construction(self):
        self.assertEqual(construction_value(4), author_bound(4))
        for n in range(5, 30):
            self.assertLess(construction_value(n), author_bound(n))

    def test_generalised_construction_t(self):
        from math import comb
        for n in range(5, 11):
            for t in range(2, n - 1):
                fam = construction_t(n, tuple(range(t)))
                self.assertTrue(is_legal(n, fam), (n, t))
                self.assertEqual(lubell(n, fam), 1 + Fraction(1, comb(n, t)))
        for n in range(4, 9):
            self.assertEqual(
                set(complement_family(n, construction(n))),
                set(construction_t(n, tuple(range(2, n)))))

    def test_full_rank_value_one(self):
        for n in range(4, 8):
            for k in range(1, n):
                fam = full_rank(n, k)
                self.assertTrue(is_legal(n, fam))
                self.assertEqual(lubell(n, fam), 1)


class TestCensusAndMax(unittest.TestCase):
    def test_census_n3_n4(self):
        hist3, maximal3, _ = census_bruteforce(3)
        self.assertEqual(sum(hist3.values()), 30)
        self.assertEqual(max(hist3), 1)
        self.assertEqual(hist3[Fraction(1)], 8)
        hist4, maximal4, _ = census_bruteforce(4)
        self.assertEqual(sum(hist4.values()), 374)
        self.assertEqual(max(hist4), Fraction(7, 6))
        self.assertEqual(hist4[Fraction(7, 6)], 6)
        self.assertEqual(len(maximal4), 85)
        vals = [v for _, v in maximal4]
        self.assertEqual((min(vals), max(vals)), (Fraction(1, 2), Fraction(7, 6)))

    def test_count_legal_matches_census(self):
        for n in (3, 4, 5):
            scale, hist, sizes, _ = count_legal(n)
            if n <= 4:
                brute, _, _ = census_bruteforce(n)
                self.assertEqual(
                    {Fraction(v, scale): c for v, c in hist.items()}, dict(brute))
        scale, hist, sizes, _ = count_legal(5)
        self.assertEqual(sum(hist.values()), 11479)
        self.assertEqual(max(hist), 11)  # 11/10
        self.assertEqual(hist[11], 20)
        self.assertEqual(hist[10], 64)

    def test_max_lubell_proved_n4_n5_n6(self):
        expected = {4: (Fraction(7, 6), 6), 5: (Fraction(11, 10), 20),
                    6: (Fraction(16, 15), 30)}
        for n, (best, count) in expected.items():
            res = max_lubell(n)
            self.assertTrue(res["proved"], n)
            self.assertEqual(res["best"], best)
            self.assertEqual(res["best"], construction_value(n))
            self.assertLessEqual(res["best"], author_bound(n))
            self.assertEqual(res["extremal_count"], count)
            for fam in res["extremal_examples"]:
                self.assertTrue(is_legal(n, fam))
                self.assertEqual(lubell(n, fam), best)

    def test_extremal_profiles_and_orbits(self):
        # n=5: 10 construction-type + 10 complement-type, two S_n orbits.
        res = max_lubell(5)
        profiles = Counter(profile(f) for f in res["extremal_examples"])
        self.assertEqual(profiles, Counter({(1, 1, 2, 4, 4, 4): 10,
                                            (1, 1, 1, 3, 4, 4): 10}))
        orbits = Counter(canonical_form(5, f) for f in res["extremal_examples"])
        self.assertEqual(sorted(orbits.values()), [10, 10])
        # n=4: construction and complement coincide as one orbit of 6.
        res4 = max_lubell(4)
        orbits4 = Counter(canonical_form(4, f) for f in res4["extremal_examples"])
        self.assertEqual(list(orbits4.values()), [6])


class TestRamsey(unittest.TestCase):
    def test_rank_coloring_avoids(self):
        for k in range(2, 8):
            n = k + 1
            self.assertEqual(mono_triples(n, rank_coloring(n, k)), [])

    def test_k2_n4_no_avoiding_coloring(self):
        self.assertEqual(avoiding_colorings_bruteforce(4, 2), 0)

    def test_k3_n5_search_exhausted(self):
        coloring, nodes, exhausted = avoiding_coloring_search(5, 3)
        self.assertIsNone(coloring)
        self.assertTrue(exhausted)

    def test_ramsey_arithmetic(self):
        # Author bound per colour at n=k+2 always suffices.
        for k in range(2, 50):
            total, need, holds = ramsey_upper_via_bound(k, author_bound(k + 2))
            self.assertTrue(holds)
            self.assertEqual(need, k + 1)
        # Lab's own proved maxima prove R_2=4, R_3=5, R_4=6 directly.
        for k, best in [(2, Fraction(7, 6)), (3, Fraction(11, 10)),
                        (4, Fraction(16, 15))]:
            self.assertTrue(ramsey_upper_via_bound(k, best)[2])


class TestChainsAndHeuristics(unittest.TestCase):
    def test_chain_mean_equals_lubell(self):
        rng = random.Random(7)
        for n in (4, 5):
            fams = [construction(n), full_rank(n, 2),
                    greedy_maximal(n, rng)]
            for fam in fams:
                dist = chain_distribution(n, fam)
                self.assertEqual(sum(dist.values()), factorial(n))
                mean = Fraction(sum(h * c for h, c in dist.items()), factorial(n))
                self.assertEqual(mean, lubell(n, fam))

    def test_greedy_maximal_is_legal_and_maximal(self):
        rng = random.Random(11)
        for n in (5, 6, 7):
            fam = greedy_maximal(n, rng)
            self.assertTrue(is_legal(n, fam))
            for x in proper_sets(n):
                if x not in fam:
                    self.assertFalse(is_legal(n, fam + [x]))

    def test_local_search_never_beats_construction_small(self):
        rng = random.Random(3)
        fam, val = local_search(7, rng, restarts=15, steps=60)
        self.assertTrue(is_legal(7, fam))
        self.assertLessEqual(val, author_bound(7))


if __name__ == "__main__":
    unittest.main()
