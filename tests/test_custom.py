import gzip
from pathlib import Path
import tempfile
import unittest

from geneset import read_sets

try:
    from openpyxl import Workbook
except ImportError:
    Workbook = None


class ReadSetsTest(unittest.TestCase):
    def test_directory_and_shared_ids(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "a.csv").write_text("id,gene,name\nP,001,Pathway\nP,001,Pathway\n",
                                        encoding="utf-8")
            (root / "b.txt").write_text("id\tgene\nR\t003\n", encoding="utf-16")
            with gzip.open(root / "c.gmt.gz", "wt", encoding="utf-8") as handle:
                handle.write("P\tna\t002\n")
            sets = read_sets(root, organism="human", id_type="SYMBOL")
        self.assertEqual(sets.members, [("a::P", "001"), ("R", "003"), ("c::P", "002")])
        self.assertEqual(sets.names["a::P"], "Pathway")
        self.assertIsNone(sets.version)

    def test_conflicting_names(self):
        rows = [{"id": "P", "gene": "001", "name": "First"},
                {"id": "P", "gene": "002", "name": "Second"}]
        with self.assertRaisesRegex(ValueError, "one display name"):
            read_sets(rows)

    @unittest.skipIf(Workbook is None, "install geneset[excel] to test Excel")
    def test_excel_sheet_and_text_gene_id(self):
        with tempfile.TemporaryDirectory() as folder:
            workbook = Workbook()
            sheet = workbook.create_sheet("Signatures")
            sheet.append(["id", "gene", "name"])
            sheet.append(["P", "0005", "Pathway"])
            path = Path(folder) / "signatures.xlsx"
            workbook.save(path)
            self.assertEqual(read_sets(path, sheet="Signatures").members, [("P", "0005")])
            self.assertEqual(read_sets(path, sheet=2).as_dict(), {"P": ["0005"]})


if __name__ == "__main__":
    unittest.main()
