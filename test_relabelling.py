"""Exact leave-one-out match counts for a fixed categorical report.

The fitted workflow is never run here. A singleton lacks calibration support.
Ties between positive counts use a fixed total order on the type names.
"""
from fractions import Fraction
from itertools import product
import unittest


def decomposed(values):
    """Values are cell counts in priority order. Return deleted-label outcomes."""
    if any(type(v) is not int or v < 0 for v in values) or not sum(values):
        raise ValueError("Use nonnegative integer counts with a positive total.")
    top = max(values)
    first = values.index(top)
    ties = values.count(top)
    rivals = values.count(top-1) if top > 1 else 0
    before = top-1 in values[:first]
    if sum(values) == 1:
        return 0, 1, 0, 0, Fraction(0)
    if ties > 1:
        return 0, 0, top, 0, Fraction(0)
    return (0 if before else top, 0, 0, top if before else 0,
            Fraction(top, 1+rivals))


def slow(values):
    """Remove one vote, score its true class, and average uniform tie breaks."""
    exact, expected = 0, Fraction(0)
    for label, count in enumerate(values):
        if not count:
            continue
        rest = list(values)
        rest[label] -= 1
        peak = max(rest)
        if peak > 0 and rest[label] == peak:
            exact += count * (label == rest.index(peak))
            expected += Fraction(count, rest.count(peak))
    return exact, expected


class TestDeletion(unittest.TestCase):
    def test_decomposition(self):
        for counts in product(range(6), repeat=5):
            if not any(counts):
                continue
            matches, single, tied, lost, mean = decomposed(counts)
            self.assertEqual((matches, mean), slow(counts))
            self.assertEqual(matches + single + tied + lost, max(counts))

    def test_unsupported(self):
        self.assertEqual(decomposed([0,1,0]), (0,1,0,0,0))
        with self.assertRaises(ValueError):
            decomposed([0,0])


if __name__ == "__main__":
    unittest.main()
