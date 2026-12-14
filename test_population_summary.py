"""Small constructed unit tests. No archived labels or results are required."""
import unittest
from population_summary import subtype_summary, typography
from subtype_tv import binary_limits


class PopulationTest(unittest.TestCase):
    def test_net_change_and_overlap(self):
        rows = [dict(truth="CD14 Mono", scanvi=a, scsorter=b, cells=str(n))
                for a, b, n in [("CD16 Mono", "CD16 Mono", 1),
                                ("CD16 Mono", "CD14 Mono", 3),
                                ("other", "CD16 Mono", 5)]]
        out = subtype_summary(rows)
        self.assertEqual(out["net_scSorter_minus_scANVI"], 2)
        self.assertEqual(out["cd16_overlap"]["shared"], 1)
        self.assertEqual(out["scsorter"]["monocytes"], 9)
        self.assertEqual(out["scsorter"]["cd16_fraction"], 6/9)
        with self.assertRaises(ValueError):
            subtype_summary(rows + rows)

    def test_name_merger_and_separate_datasets(self):
        result = typography([("x", "model", "T cell"), ("x", "model", " - T  Cell "),
                             ("y", "model", "T CELL"), ("x", "model", "T cell")])
        self.assertEqual(result["model"], {"exact": 3, "normalised": 2, "datasets_changed": 1})

    def test_absence_is_not_zero(self):
        one = dict(truth="other", scanvi="other", scsorter="CD14 Mono", cells="3")
        out = subtype_summary([one])
        self.assertIsNone(out["scanvi"]["cd16_fraction"])
        self.assertEqual(out["scsorter"]["cd16_fraction"], 0)

    def test_conditional_distributions(self):
        self.assertEqual(binary_limits([(2, 1), (4, 2)])["total_variation"], 0)
        self.assertEqual(binary_limits([(3, 0), (0, 2)])["total_variation"], 1)
        with self.assertRaises(ValueError):
            binary_limits([(1, 2, 3)])
