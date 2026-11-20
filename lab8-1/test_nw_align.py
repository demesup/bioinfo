"""Tests for nw_align. Run with:  python -m unittest -v test_nw_align"""

import random
import unittest

from nw_align import (GAP, Scheme, SequenceError, align, clean_sequence, fill_matrix,
                      rescore, traceback)

DEFAULT = Scheme()


def brute_force_best(a, b, scheme):
    """Reference score by plain recursion with memoisation (no matrix, no traceback)."""
    from functools import lru_cache

    @lru_cache(maxsize=None)
    def best(i, j):
        if i == 0 and j == 0:
            return 0
        options = []
        if i > 0 and j > 0:
            s = scheme.match if a[i - 1] == b[j - 1] else scheme.mismatch
            options.append(best(i - 1, j - 1) + s)
        if i > 0:
            options.append(best(i - 1, j) + scheme.gap)
        if j > 0:
            options.append(best(i, j - 1) + scheme.gap)
        return max(options)

    return best(len(a), len(b))


class EditionCases(unittest.TestCase):
    """The table in task.md, cases T1–T6."""

    def test_T1_edition_pair(self):
        r = align("ACCGTGAAGCCAATAC", "AGCGTGCAGCCAATAC", DEFAULT)
        self.assertEqual(r.score, 12)
        self.assertEqual(r.matches, 14)
        self.assertEqual(r.mismatches, 2)
        self.assertEqual(r.gaps, 0)
        self.assertEqual(r.identity, 87.5)
        self.assertEqual(r.match_line, "| |||| |||||||||")

    def test_T2_identical(self):
        r = align("GATTACA", "GATTACA")
        self.assertEqual(r.score, 7)
        self.assertEqual(r.identity, 100.0)

    def test_T3_empty_against_non_empty(self):
        r = align("", "ACG")
        self.assertEqual(r.score, -3)
        self.assertEqual(r.aligned_a, "---")
        self.assertEqual(r.aligned_b, "ACG")

    def test_T4_one_deletion(self):
        r = align("ACGT", "ACT")
        self.assertEqual(r.score, 2)
        self.assertEqual(r.gaps, 1)

    def test_T5_case_insensitive(self):
        r = align("acgt", "ACGT")
        self.assertEqual(r.score, 4)

    def test_T6_invalid_character_rejected(self):
        with self.assertRaises(SequenceError) as ctx:
            align("ACGN", "ACGT")
        self.assertIn("N", str(ctx.exception))


class Properties(unittest.TestCase):
    """Checks every alignment must satisfy, on random inputs."""

    def setUp(self):
        self.rng = random.Random(8)

    def random_seq(self, low=0, high=12):
        return "".join(self.rng.choice("ACGT") for _ in range(self.rng.randint(low, high)))

    def test_alignment_preserves_inputs_and_lengths(self):
        for _ in range(300):
            a, b = self.random_seq(), self.random_seq()
            r = align(a, b)
            self.assertEqual(len(r.aligned_a), len(r.aligned_b))
            self.assertEqual(r.aligned_a.replace(GAP, ""), a)
            self.assertEqual(r.aligned_b.replace(GAP, ""), b)

    def test_score_matches_rescored_alignment(self):
        for _ in range(300):
            a, b = self.random_seq(), self.random_seq()
            r = align(a, b)
            self.assertEqual(r.score, rescore(r.aligned_a, r.aligned_b))

    def test_score_matches_brute_force_reference(self):
        schemes = [Scheme(), Scheme(2, -1, -2), Scheme(3, -2, -1)]
        for scheme in schemes:
            for _ in range(150):
                a, b = self.random_seq(), self.random_seq()
                F = fill_matrix(a, b, scheme)
                self.assertEqual(F[len(a)][len(b)], brute_force_best(a, b, scheme),
                                 msg=f"{a} {b} {scheme}")

    def test_path_runs_from_origin_to_corner(self):
        r = align("ACGTTGCA", "ACGTGCA")
        self.assertEqual(r.path[0], (0, 0))
        self.assertEqual(r.path[-1], (8, 7))
        for (i1, j1), (i2, j2) in zip(r.path, r.path[1:]):
            self.assertTrue((i2 - i1, j2 - j1) in {(1, 1), (1, 0), (0, 1)})

    def test_identity_is_zero_for_two_empty_sequences(self):
        r = align("", "")
        self.assertEqual(r.score, 0)
        self.assertEqual(r.identity, 0.0)

    def test_custom_scheme_changes_score(self):
        default = align("ACGT", "AGGT").score
        boosted = align("ACGT", "AGGT", Scheme(match=2, mismatch=-1, gap=-2)).score
        self.assertNotEqual(default, boosted)
        self.assertEqual(boosted, 2 * 3 - 1)   # three matches, one mismatch


class Traceback(unittest.TestCase):
    def test_single_gap_case(self):
        # "AC" vs "A": the only optimal alignment is AC / A-, so the traceback must find it.
        aligned_a, aligned_b, _ = traceback("AC", "A", fill_matrix("AC", "A"))
        self.assertEqual((aligned_a, aligned_b), ("AC", "A-"))

    def test_tie_break_is_deterministic(self):
        # Ties can have several optimal alignments; the same input must always give the same one.
        first = align("ACACAC", "ACAC")
        for _ in range(5):
            again = align("ACACAC", "ACAC")
            self.assertEqual((first.aligned_a, first.aligned_b), (again.aligned_a, again.aligned_b))


class Cleaning(unittest.TestCase):
    def test_whitespace_and_case_removed(self):
        self.assertEqual(clean_sequence(" ac gt\n"), "ACGT")

    def test_error_lists_bad_characters(self):
        with self.assertRaises(SequenceError) as ctx:
            clean_sequence("ACXZ", "Sequence 2")
        self.assertIn("Sequence 2", str(ctx.exception))
        self.assertIn("X Z", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
