"""Small synthetic fixtures. No study records are needed."""
import unittest
from unittest.mock import patch

try:
    import openpyxl
except ImportError:
    openpyxl = None


@unittest.skipUnless(openpyxl, "requires openpyxl")
class TestClusterRecords(unittest.TestCase):
    def setUp(self):
        import cluster_records as cr
        self.cr = cr
        genes = list("ABCDEFGHIJ")
        self.row = ["x", "01", 8, "- label", "type  ", 1, 1, "|".join(genes),
                    "|".join(reversed(genes)), "False", "True", 10]
        self.tables = {
            "S2A": [("x", "test/IFNB", 8)],
            "S6B": [("IFNB", "AICellType", "- label", 8, 1),
                    ("IFNB", "GPTCelltype", "type  ", 8, 1)],
            "S6C": [("IFNB", "Yes", 8, "Yes", 1, 0, 1)],
            "S6D": [("01", 3, 4, 1)],
            "S6E": [self.row],
        }

    def read(self):
        def section(book, key):
            return self.cr.COLUMNS, self.tables[key]
        with patch.object(self.cr, "read_section", section):
            return self.cr.paired_records(None)

    def test_flags_order_and_exact_strings(self):
        r, = self.read()
        self.assertEqual((r["cluster"], r["AICellType"], r["GPTCelltype"]),
                         ("01", "- label", "type  "))
        self.assertIs(r["ordered_markers_equal"], False)
        self.assertIs(r["marker_sets_equal"], True)
        self.row[9:11] = [False, True]
        self.assertEqual(self.read(), [r])

    def test_duplicate_key(self):
        self.tables["S6E"].append(self.row)
        with self.assertRaisesRegex(ValueError, "duplicate cluster"):
            self.read()

    def test_invalid_markers(self):
        for i, v in ((9, "maybe"), (9, "True"), (11, 9), (7, "A|A")):
            with self.subTest(column=i):
                old, self.row[i] = self.row[i], v
                with self.assertRaisesRegex(ValueError, "S6E"):
                    self.read()
                self.row[i] = old

    def test_space_loss_in_name(self):
        self.row[4] = self.row[4].rstrip()
        with self.assertRaisesRegex(ValueError, "S6B"):
            self.read()

    def test_reference_composition(self):
        self.tables["S6D"] = [("01", 3, 4, 2)]
        with self.assertRaisesRegex(ValueError, "S6D"):
            self.read()

    def test_registry_link(self):
        self.tables["S2A"] = [("x", "test/Other", 8)]
        with self.assertRaisesRegex(ValueError, "S2A"):
            self.read()
