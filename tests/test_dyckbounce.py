import unittest
from fractions import Fraction

from dyckbounce.core import (
    CANDIDATE_LABELS,
    area,
    area_bounce,
    area_marginal,
    bounce,
    bounce_blocks,
    bounce_marginal,
    catalan,
    classes_by_ab,
    dp_counts,
    enum_counts,
    hamming,
    is_symmetric,
    label_audit,
    lex_involution,
    moments,
    partition_numbers,
    area_only_counts,
    bounce_only_counts,
    refinement_asymmetry,
    stat_peaks,
    stat_returns,
    stat_valleys,
)


class TestDefinitions(unittest.TestCase):
    def test_extreme_paths(self):
        n = 6
        diagonal = tuple(range(1, n + 1))          # N E N E ...
        top = tuple([n] * n)                        # N^n E^n
        self.assertEqual(area_bounce(diagonal), (0, 15))
        self.assertEqual(area_bounce(top), (15, 0))

    def test_hand_examples_n3(self):
        # All five paths of semilength 3, computed by hand.
        expected = {
            (1, 2, 3): (0, 3),
            (1, 3, 3): (1, 2),
            (2, 2, 3): (1, 1),
            (2, 3, 3): (2, 1),
            (3, 3, 3): (3, 0),
        }
        for heights, ab in expected.items():
            self.assertEqual(area_bounce(heights), ab)

    def test_bounce_blocks_sum_to_n(self):
        for n in range(1, 9):
            from dyckbounce.core import dyck_paths
            for _, heights in dyck_paths(n):
                self.assertEqual(sum(bounce_blocks(heights)), n)

    def test_area_plus_bounce_bounded(self):
        for n in range(1, 10):
            from dyckbounce.core import dyck_paths
            for _, heights in dyck_paths(n):
                a, b = area_bounce(heights)
                self.assertLessEqual(a + b, n * (n - 1) // 2)
                self.assertGreaterEqual(min(a, b), 0)


class TestCounts(unittest.TestCase):
    def test_dp_matches_enumeration(self):
        for n in range(1, 11):
            self.assertEqual(dp_counts(n), enum_counts(n))

    def test_total_is_catalan(self):
        for n in range(1, 17):
            self.assertEqual(sum(dp_counts(n).values()), catalan(n))

    def test_symmetry(self):
        for n in range(1, 19):
            self.assertTrue(is_symmetric(dp_counts(n)), f"n={n}")

    def test_marginals_equal(self):
        for n in range(1, 15):
            counts = dp_counts(n)
            self.assertEqual(area_marginal(counts), bounce_marginal(counts))

    def test_marginals_match_independent_dps(self):
        for n in range(1, 14):
            counts = dp_counts(n)
            self.assertEqual(area_marginal(counts), area_only_counts(n))
            self.assertEqual(bounce_marginal(counts), bounce_only_counts(n))
            self.assertEqual(area_only_counts(n), bounce_only_counts(n))

    def test_m0_one_path_per_area(self):
        # A + B = C(n, 2) happens for exactly one path at each A = 0..C.
        for n in range(2, 15):
            counts = dp_counts(n)
            c = n * (n - 1) // 2
            for a in range(c + 1):
                self.assertEqual(counts[(a, c - a)], 1, f"n={n} A={a}")

    def test_support_contiguous_in_b(self):
        for n in range(2, 14):
            counts = dp_counts(n)
            by_a = {}
            for a, b in counts:
                by_a.setdefault(a, []).append(b)
            for a, bs in by_a.items():
                self.assertEqual(len(bs), max(bs) - min(bs) + 1)

    def test_every_area_value_occurs(self):
        for n in range(2, 14):
            counts = dp_counts(n)
            c = n * (n - 1) // 2
            self.assertEqual({a for a, _ in counts}, set(range(c + 1)))


class TestPartitionBudget(unittest.TestCase):
    def test_partition_numbers(self):
        p = partition_numbers(30)
        self.assertEqual(p[:11], [1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42])
        self.assertEqual(p[30], 5604)

    def test_class_size_never_exceeds_partition_budget(self):
        # lambda(P) is a partition of m = C - A - B used at most once per
        # class, so |class| <= p(m) is a necessary condition.
        p = partition_numbers(200)
        for n in range(2, 17):
            counts = dp_counts(n)
            c = n * (n - 1) // 2
            for (a, b), size in counts.items():
                self.assertLessEqual(size, p[c - a - b], f"n={n} {(a, b)}")

    def test_tight_class_equals_partition_number(self):
        # The class (C - 2m, m) has size exactly p(m) for m <= n - 3:
        # there lambda must use every partition of m exactly once.
        p = partition_numbers(60)
        for n in range(5, 19):
            counts = dp_counts(n)
            c = n * (n - 1) // 2
            for m in range(0, n - 2):
                self.assertEqual(counts[(c - 2 * m, m)], p[m], f"n={n} m={m}")
                self.assertEqual(counts[(m, c - 2 * m)], p[m], f"n={n} m={m}")

    def test_tightness_breaks_after_threshold(self):
        p = partition_numbers(60)
        for n in range(8, 19):
            counts = dp_counts(n)
            c = n * (n - 1) // 2
            m = n - 2
            self.assertLess(counts[(c - 2 * m, m)], p[m], f"n={n}")


class TestMoments(unittest.TestCase):
    def test_mean_area_equals_mean_bounce(self):
        for n in range(2, 15):
            mean_a, mean_b, var_a, var_b, cov = moments(dp_counts(n))
            self.assertEqual(mean_a, mean_b)
            self.assertEqual(var_a, var_b)
            self.assertLess(cov, 0)

    def test_known_moments_n3(self):
        mean_a, _, var_a, _, cov = moments(dp_counts(3))
        self.assertEqual(mean_a, Fraction(7, 5))
        self.assertEqual(var_a, Fraction(26, 25))
        self.assertEqual(cov, Fraction(-24, 25))


class TestLabelsAndRefinements(unittest.TestCase):
    def test_sorted_heights_injective_but_images_never_match(self):
        collisions, total, matched, pairs = label_audit(
            9, CANDIDATE_LABELS["sorted_heights"])
        self.assertEqual(collisions, 0)
        self.assertEqual(matched, 0)
        self.assertGreater(pairs, 0)

    def test_simple_labels_collide(self):
        for name in ("sorted_area_seq", "bounce_blocks", "peak_heights"):
            collisions, total, _, _ = label_audit(8, CANDIDATE_LABELS[name])
            self.assertGreater(collisions, total // 10, name)

    def test_refinements_break_symmetry(self):
        for stat in (stat_peaks, stat_valleys, stat_returns):
            bad, cells = refinement_asymmetry(8, stat)
            self.assertGreater(bad, cells // 2)


class TestLexInvolution(unittest.TestCase):
    def test_is_involution_exchanging_area_bounce(self):
        n = 8
        mapping = lex_involution(n)
        heights_of = {}
        from dyckbounce.core import dyck_paths
        for word, heights in dyck_paths(n):
            heights_of[word] = heights
        self.assertEqual(len(mapping), catalan(n))
        for word, image in mapping.items():
            self.assertEqual(mapping[image], word)
            a, b = area_bounce(heights_of[word])
            a2, b2 = area_bounce(heights_of[image])
            self.assertEqual((a2, b2), (b, a))

    def test_diagonal_classes_fixed_pointwise(self):
        n = 7
        mapping = lex_involution(n)
        from dyckbounce.core import dyck_paths
        fixed = 0
        for word, heights in dyck_paths(n):
            a, b = area_bounce(heights)
            if a == b:
                self.assertEqual(mapping[word], word)
                fixed += 1
        self.assertGreater(fixed, 0)

    def test_hamming(self):
        self.assertEqual(hamming((1, 0, 1), (1, 1, 0)), 2)


if __name__ == "__main__":
    unittest.main()
