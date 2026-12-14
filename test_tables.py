"""Workbook-layout tests with synthetic tuples only. No underlying study data."""
import unittest
from types import SimpleNamespace

from matched_bounds import unique, voting_limits
try:
    import openpyxl
except ImportError:
    openpyxl = None


class TestGroups(unittest.TestCase):
    def test_vote_merges_different_optima(self):
        records = [
            {"cluster": "a", "truth": "left", "raw": "left", "vote": "left"},
            {"cluster": "b", "truth": "right", "raw": "right", "vote": "left"},
        ]
        result = voting_limits(records)
        self.assertEqual(result["clusters"]["max_matches"], 2)
        self.assertEqual(result["pooled"]["max_matches"], 1)
        self.assertEqual(result["observed"], 1)

    def test_invalid_vote(self):
        rows = [{"cluster": "a", "vote": vote} for vote in ["a", "b"]]
        with self.assertRaises(ValueError):
            voting_limits(rows)

    def test_missing_or_duplicated_key(self):
        for records in [[("a",), ("a",)], [(None,)]]:
            with self.assertRaises(ValueError):
                unique(records, (0,))


@unittest.skipUnless(openpyxl, "Install openpyxl to run the layout tests")
class TestLayouts(unittest.TestCase):
    class Sheet:
        def __init__(self, values):
            self.values = values

        def iter_rows(self, **kw):
            self.bounds = kw
            yield from self.values

    class Book(dict):
        @property
        def sheetnames(self):
            return list(self)

    def test_same_records(self):
        from table_sections import read_section
        data = [("Key", "Rate"), (" label ", None), ("label", 0)]
        new = self.Book(arbitrary=self.Sheet(data))
        new.defined_names = {"Table_S3A": SimpleNamespace(destinations=[("arbitrary", "$D$20:$E$22")])}
        old = self.Book(S11_Voting=self.Sheet(data))
        old.defined_names = {}
        self.assertEqual(read_section(new, "S3A"), read_section(old, "S3A"))
        self.assertEqual(new["arbitrary"].bounds,
                         dict(min_row=20, max_row=22, min_col=4, max_col=5, values_only=True))
        self.assertEqual(old["S11_Voting"].bounds["min_row"], 4)

    def test_bad_ranges(self):
        from table_sections import read_section
        book = self.Book(arbitrary=self.Sheet([("X", "X"), (1, 2)]))
        for refs in [[], [("arbitrary", "A1:B2")], [("a", "A1"), ("b", "B2")]]:
            book.defined_names = {"Table_S3A": SimpleNamespace(destinations=refs)}
            with self.assertRaises(ValueError):
                read_section(book, "S3A")


if __name__ == "__main__":
    unittest.main()
