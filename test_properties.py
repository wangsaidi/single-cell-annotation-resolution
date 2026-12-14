"""Exhaustive small-matrix tests of independent labelling and pooling.

Integer fixtures are mathematical tests only. The exhaustive calculation
enumerates assignments directly, independently of the blockwise solution.
"""
from fractions import Fraction
from itertools import product
from unittest import TestCase
from resolution import ceilings, collapse
from subtype_tv import binary_limits


def assignments(counts, choices):
    n = tuple(map(sum, zip(*counts)))
    for labels in product(*(c or (None,) for c in choices)):
        matched = [0] * len(n)
        for row, k in zip(counts, labels):
            if k is not None:
                matched[k] += row[k]
        yield (Fraction(sum(matched), sum(n)),
               sum(Fraction(a, b) for a, b in zip(matched, n)) / len(n))


def small_tables():
    for height, width, stop in [(2, 2, 4), (3, 2, 2), (2, 3, 2)]:
        options = [r for r in product(range(stop), repeat=width) if any(r)]
        for rows in product(options, repeat=height):
            if all(map(sum, zip(*rows))):
                yield rows


class FiniteCheck(TestCase):
    def test_objective_intersection_and_pooling(self):
        for rows in small_tables():
            k = len(rows[0])
            full = tuple(range(k))
            subsets = [tuple(j for j in full if mask >> j & 1) for mask in range(2**k)]
            if k == 2:
                binary_limits(rows)
            for choices in product(subsets, repeat=len(rows)):
                scores = set(assignments(rows, choices))
                a, b = max(scores)
                c, d = max(scores, key=lambda pair: pair[::-1])
                result = ceilings(rows, choices)
                self.assertEqual((a, b, c, d), (result["accuracy"],
                                  result["max_ba_at_max_accuracy"], result["max_accuracy_at_max_ba"],
                                  result["balanced_accuracy"]))
                self.assertEqual(result["joint_optimum"], (a, d) in scores)
                # Merge only the first two states. Permitted labels must match.
                if choices[0] == choices[1]:
                    keys = [0, 0] + list(range(1, len(rows) - 1))
                    pooled = list(collapse(rows, keys).values())
                    pairs = set(assignments(pooled, choices[1:]))
                    for j, top in enumerate((a, d)):
                        new = max(s[j] for s in pairs)
                        optimal = [labels for labels, s in zip(
                            product(*(c or (None,) for c in choices)), assignments(rows, choices))
                                   if s[j] == top]
                        self.assertLessEqual(new, top)
                        self.assertEqual(top == new, any(x[0] == x[1] for x in optimal))
