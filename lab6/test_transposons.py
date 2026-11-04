"""Tests for every case in CASES over 20 seeds (see app_plan.md).

Required and positive cases must find every planted transposon with exact
start and end, and report no extras. Negative cases must report nothing.
"""

import unittest

from transposons import CASES, detect, evaluate, generate

SEEDS = range(20)


class PlantedCases(unittest.TestCase):
    def test_required_and_positive_cases(self):
        for case_id, spec in CASES.items():
            if spec.group == "negative":
                continue
            for seed in SEEDS:
                with self.subTest(case=case_id, seed=seed):
                    record = generate(case_id, seed)
                    result = evaluate(record["planted"], detect(record["sequence"]))
                    self.assertEqual(result["missed"], [], "planted transposon not found")
                    self.assertEqual(result["extra"], [], "unexpected extra detection")

    def test_length_in_range(self):
        for case_id, spec in CASES.items():
            for seed in SEEDS:
                with self.subTest(case=case_id, seed=seed):
                    length = generate(case_id, seed)["length"]
                    self.assertTrue(spec.lo <= length <= spec.hi)

    def test_planted_counts(self):
        expected = {"C1": {3, 4}, "C2": {3, 4}, "C3": {3, 4},
                    "P1": {2}, "P2": {3}, "P3": {1}}
        for case_id, counts in expected.items():
            for seed in SEEDS:
                with self.subTest(case=case_id, seed=seed):
                    self.assertIn(len(generate(case_id, seed)["planted"]), counts)


class NegativeCases(unittest.TestCase):
    def test_negative_cases_find_nothing(self):
        for case_id, spec in CASES.items():
            if spec.group != "negative":
                continue
            for seed in SEEDS:
                with self.subTest(case=case_id, seed=seed):
                    record = generate(case_id, seed)
                    self.assertEqual(detect(record["sequence"]), [])


class Reproducible(unittest.TestCase):
    def test_same_seed_same_output(self):
        for case_id in CASES:
            with self.subTest(case=case_id):
                self.assertEqual(generate(case_id, 3), generate(case_id, 3))


if __name__ == "__main__":
    unittest.main()
