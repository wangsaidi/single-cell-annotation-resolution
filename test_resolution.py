"""Small arithmetic fixtures only. No benchmark observations are bundled."""
import unittest
from fractions import Fraction
from itertools import product
from resolution import ceilings, collapse


class TestCeilings(unittest.TestCase):
    def test_pure(self):
        result = ceilings([[3, 0], [0, 4]])
        self.assertEqual(result["accuracy"], 1)
        self.assertEqual(result["balanced_accuracy"], 1)

    def test_pool_with_shared_optimum(self):
        rows = [[3, 1], [2, 2]]
        pooled = collapse(rows, ["shared", "shared"])
        self.assertEqual(ceilings(pooled.values())["max_matches"], ceilings(rows)["max_matches"])

    def test_pool_with_distinct_optima(self):
        rows = [[3, 1], [1, 4]]
        pooled = collapse(rows, ["same", "same"])
        self.assertEqual(ceilings(rows)["max_matches"] - ceilings(pooled.values())["max_matches"], 2)

    def test_different_objectives(self):
        result = ceilings([[2, 1], [8, 0]])
        self.assertFalse(result["joint_optimum"])
        self.assertEqual(result["balanced_accuracy"], Fraction(9, 10))

    def test_restricted_abstention(self):
        result = ceilings([[3, 1], [1, 4]], [[1], []])
        self.assertEqual(result["max_matches"], 1)
        self.assertEqual(result["min_errors"], 8)

    def test_exhaustive_small_matrices(self):
        for a, b, c, d in product(range(1, 4), repeat=4):
            rows = [[a, b], [c, d]]
            result = ceilings(rows)
            scores = []
            for assignment in product(range(2), repeat=2):
                correct = [sum(row[i] for row, j in zip(rows, assignment) if i == j)
                           for i in range(2)]
                ba = (Fraction(correct[0], a+c) + Fraction(correct[1], b+d)) / 2
                scores.append((sum(correct), ba))
            expected = tuple(map(max, zip(*scores)))
            self.assertEqual(expected, (result["max_matches"], result["balanced_accuracy"]))
            self.assertEqual(expected in scores, result["joint_optimum"])
            self.assertEqual(max(scores)[1], result["max_ba_at_max_accuracy"])
            self.assertEqual(Fraction(max((ba, m) for m, ba in scores)[1], sum(map(sum, rows))),
                             result["max_accuracy_at_max_ba"])
            self.assertEqual(result["ba_loss_pp"] == 0, result["joint_optimum"])
            self.assertEqual(result["accuracy_loss_pp"] == 0, result["joint_optimum"])

    def test_accuracy_tie_allows_joint_optimum(self):
        result = ceilings([[2, 2], [3, 0]])
        self.assertEqual(result["incompatible_states"], 0)
        self.assertEqual(result["max_ba_at_max_accuracy"], result["balanced_accuracy"])

    def test_conflict_and_abstention(self):
        result = ceilings([[2, 1], [8, 0]], [[0, 1], []])
        self.assertEqual(result["incompatible_states"], 1)
        self.assertEqual(result["max_ba_at_max_accuracy"], Fraction(1, 10))
        self.assertEqual(result["max_accuracy_at_max_ba"], Fraction(1, 11))
        self.assertEqual(result["ba_loss_pp"], 40)
        self.assertEqual(result["accuracy_loss_pp"], Fraction(100, 11))

    def test_invalid_inputs(self):
        for bad in ([], [[0]], [[1, 0]], [[0, 0], [1, 2]], [[1], [1, 2]],
                    [[1, -1]], [[1.0]], [[True]]):
            with self.assertRaises(ValueError):
                ceilings(bad)
        for allowed in ([], [[2]], [[0], [1]]):
            with self.assertRaises(ValueError):
                ceilings([[1, 1]], allowed)


if __name__ == "__main__":
    unittest.main()
