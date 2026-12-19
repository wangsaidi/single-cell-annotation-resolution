"""Small, synthetic checks for the aggregate monocyte replay."""

import unittest

from replay_monocytes import LABELS, bounds, evaluate, observed, prediction


class TestMonocyteReplay(unittest.TestCase):
    def test_indicator_can_hide_additional_candidates(self):
        a, b = LABELS
        memberships = {1: {a}, 2: {b}, 3: {b, "other"}, 4: {a, b}}
        totals = {1: (2, 1), 2: (0, 3), 3: (1, 2), 4: (3, 2)}
        view = observed(memberships, totals)
        self.assertEqual(view[b], dict(reference=8, focal_only=5, unique_correct=3,
                                       with_other_candidates=2))
        self.assertEqual(view[a]["focal_only"], 2)

    def test_coarsening_and_active_restrictions(self):
        folds = {(1, 1): (2, 0), (1, 2): (0, 3), (2, 1): (0, 1)}
        flags = {1: (0, 1), 2: (0, 1)}
        pooled = bounds(folds, flags, False)
        within = bounds(folds, flags, True)
        self.assertEqual(pooled["complete_sets"]["unrestricted"], 5)
        self.assertEqual(within["complete_sets"]["unrestricted"], 6)
        self.assertEqual(within["two_indicators"]["unrestricted"], 4)
        for mode in (pooled, within):
            for result in mode.values():
                self.assertEqual(result["active_only"], 4)

    def test_tie_order_and_holdout(self):
        self.assertEqual(prediction((1, 1), (4, 5), "majority"), 0)
        # In a tie before withholding, each held-out label becomes the minority.
        result = evaluate({(1, 1): (2, 2)}, "majority")
        self.assertEqual(result["confusion"], [[0, 2, 0], [2, 0, 0]])

    def test_majority_excludes_the_target(self):
        counts = {(1, 1): (1, 0), (1, 2): (0, 1)}
        self.assertEqual(evaluate(counts, "majority")["matches"], 0)
        abstain = evaluate(counts, "abstain")
        self.assertEqual(abstain["abstentions"], 2)
        self.assertEqual(abstain["BA_percent"], 0)

    def test_calibration_halves_remain_in_their_respective_folds(self):
        counts = {(1, 1): (3, 0), (1, 2): (1, 0), (2, 1): (0, 1), (2, 2): (0, 3)}
        first = {(1, 1): (2, 0), (1, 2): (0, 0), (2, 1): (0, 0), (2, 2): (0, 2)}
        second = {k: (x-first[k][0], y-first[k][1]) for k, (x, y) in counts.items()}
        for half in (first, second):
            scores = evaluate(counts, "majority", half)
            self.assertEqual(scores["matches"], 8)
            self.assertEqual(scores["unseen"], 2)
            self.assertEqual(evaluate(counts, "abstain", half)["BA_percent"], 75)


if __name__ == "__main__":
    unittest.main()
