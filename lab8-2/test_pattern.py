"""Unit tests for pattern.py. Run with: python -m unittest -v test_pattern"""

import unittest

from pattern import (
    TASK_CG,
    TASK_IC,
    TASK_SEQUENCE,
    SequenceError,
    analyse,
    centre_of_weight,
    cg_content,
    clean_sequence,
    expand_runs,
    information_content,
    kappa_ic,
    parse_fasta,
    pattern_centre,
    pattern_points,
    sliding_windows,
)


class FastaAndPatternTests(unittest.TestCase):
    def test_parse_fasta_records(self):
        text = ">a 1\nacgt\nTT\n>b\nGGCC\n"
        self.assertEqual(parse_fasta(text), [("a 1", "ACGTTT"), ("b", "GGCC")])

    def test_pattern_centre_is_mean_of_points(self):
        points = pattern_points("GGGGAAAA", 4)     # windows GGGG, GGGA, GGAA, GAAA, AAAA
        cg_mean, kic_mean = pattern_centre(points)
        self.assertAlmostEqual(cg_mean, (100 + 75 + 50 + 25 + 0) / 5)


class CleanSequenceTests(unittest.TestCase):
    def test_run_notation_is_expanded(self):
        self.assertEqual(expand_runs("CA[A(3)]T"), "CAAAAT")

    def test_task_sequence_has_73_bases(self):
        s = clean_sequence(TASK_SEQUENCE)
        self.assertEqual(len(s), 73)
        self.assertEqual(s[15:42], "A" * 27)

    def test_fasta_header_and_whitespace_are_removed(self):
        self.assertEqual(clean_sequence(">seq1\nacg t\n"), "ACGT")

    def test_j_is_rejected(self):
        with self.assertRaisesRegex(SequenceError, "J"):
            clean_sequence("CGJTA")

    def test_empty_is_rejected(self):
        with self.assertRaises(SequenceError):
            clean_sequence("   ")


class CGContentTests(unittest.TestCase):
    def test_all_gc(self):
        self.assertEqual(cg_content("GGCC"), 100.0)

    def test_no_gc(self):
        self.assertEqual(cg_content("ATAT"), 0.0)

    def test_half(self):
        self.assertEqual(cg_content("ACGT"), 50.0)


class InformationContentTests(unittest.TestCase):
    def test_single_repeated_base_is_zero(self):
        self.assertAlmostEqual(information_content("AAAA"), 0.0)

    def test_no_equal_pairs_is_hundred(self):
        self.assertAlmostEqual(information_content("ACGT"), 100.0)

    def test_hand_computed_value(self):
        # AAAT: lag 1 -> 2/3 equal pairs, lag 2 -> 1/2, lag 3 -> 0.
        # mean = (2/3 + 1/2 + 0) / 3 = 7/18, so sigma = 100 - 100*7/18 = 61.111...
        self.assertAlmostEqual(information_content("AAAT"), 100 - 100 * 7 / 18, places=9)

    def test_needs_two_bases(self):
        with self.assertRaises(SequenceError):
            information_content("A")


class WindowTests(unittest.TestCase):
    def test_window_count_task_sequence(self):
        s = clean_sequence(TASK_SEQUENCE)
        windows = sliding_windows(s, 30)
        self.assertEqual(len(windows), 73 - 30 + 1)
        self.assertEqual(windows[0][0], 1)
        self.assertEqual(windows[-1][0], 44)
        self.assertEqual(len(windows[0][1]), 30)

    def test_window_longer_than_sequence(self):
        with self.assertRaises(SequenceError):
            sliding_windows("ACGT", 5)


class CentreOfWeightTests(unittest.TestCase):
    def test_centre_of_equal_weights(self):
        self.assertEqual(centre_of_weight("GGCC"), 2.5)

    def test_single_gc_base(self):
        self.assertEqual(centre_of_weight("AGAA"), 2.0)

    def test_no_gc_gives_none(self):
        self.assertIsNone(centre_of_weight("AAAA"))

    def test_window_centres_are_in_sequence_coordinates(self):
        # GC at S positions 3 and 5 only -> window starting at 3 of width 3 ("GAC")
        s = "AAGAC"
        results = analyse(s, 3)
        self.assertEqual([r.start for r in results], [1, 2, 3])
        # window 1 "AAG": only base 3 is G -> centre 3
        self.assertEqual(results[0].centre, 3.0)
        # window 3 "GAC": G at 1, C at 3 -> centre (1+3)/2 = 2 locally -> 3+2-1 = 4 in S
        self.assertEqual(results[2].centre, 4.0)


def promkappa_vb_ic(seq):
    """Literal port of PromKappa's VB6 function IC() in Kappa.bas (Round to 2 decimals)."""
    total = 0.0
    maximum = len(seq) - 1
    for u in range(1, maximum + 1):
        s2 = seq[u:]
        count = sum(1 for i in range(len(s2)) if seq[i] == s2[i])
        total += count / len(s2) * 100
    return round(total / maximum, 2)


class PromKappaAgreementTests(unittest.TestCase):
    def test_kappa_ic_equals_promkappa_ic_on_task_windows(self):
        # PromKappa's IC = 100 - our sigma; compare each window with the VB6 port.
        s = clean_sequence(TASK_SEQUENCE)
        for start, window in sliding_windows(s, 30):
            self.assertAlmostEqual(round(kappa_ic(window), 2), promkappa_vb_ic(window), places=2,
                                   msg=f"window {start}")

    def test_kappa_ic_is_complement_of_sigma(self):
        for w in ("AAAT", "ACGTACGTTT", "GGGCCCAAATTT"):
            self.assertAlmostEqual(kappa_ic(w) + information_content(w), 100.0, places=9)


class TaskReferenceValues(unittest.TestCase):
    """The task text gives target values. These tests report what the code produces.

    The task's CG target (29.27) cannot be a 30-base window value, since such a value is a multiple
    of 100/30. The IC target (53) is matched only approximately by one window. See README.md.
    """

    def test_cg_target_is_not_a_window_value(self):
        s = clean_sequence(TASK_SEQUENCE)
        values = {round(r.cg, 2) for r in analyse(s, 30)}
        self.assertNotIn(TASK_CG, values)

    def test_ic_target_is_close_to_one_window(self):
        s = clean_sequence(TASK_SEQUENCE)
        closest = min(analyse(s, 30), key=lambda r: abs(r.ic - TASK_IC))
        self.assertLess(abs(closest.ic - TASK_IC), 0.5)


if __name__ == "__main__":
    unittest.main()
