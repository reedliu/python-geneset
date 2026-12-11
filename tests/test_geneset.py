import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from geneset import GeneSets, find_sets, get_go
from geneset import _manifest, _table


class GeneSetsTest(unittest.TestCase):
    def test_gmt_and_metadata(self):
        sets = GeneSets(
            [("P1", "001"), ("P1", "001"), ("P1", "ABC")],
            {"P1": "A pathway"},
            {"version": "2026-12-01-806461a1b52c", "id_type": "SYMBOL"},
        )
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "sets.gmt"
            sets.write_gmt(output)
            self.assertEqual(output.read_text(), "P1\tA pathway\t001\tABC\n")
            self.assertEqual(json.loads(output.with_suffix(".gmt.json").read_text()),
                             sets.annotation)

    def test_catalog_alias_and_category(self):
        catalog = {
            "aliases": {"human": "homo sapiens"},
            "databases": {"go": {
                "organisms": {"hsa": "Homo sapiens"},
                "collections": [{"category": "bp", "codes": ["hsa"],
                                 "version": "2026-12-01-020e672d9b2c", "id_type": "SYMBOL"}],
            }},
        }
        with tempfile.TemporaryDirectory() as folder:
            with patch("geneset._fetch", return_value=json.dumps(catalog).encode()):
                rows = find_sets("human", source="go", category="bp", data_dir=folder)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["code"], "hsa")
            self.assertEqual(rows, find_sets("Homo_sapiens", source="go",
                                            data_dir=folder, offline=True))

    def test_fixed_release_and_corrupt_download(self):
        release = "2026-12-01-020e672d9b2c"
        url = "https://example.org/go"
        file = "bp/human_bp_geneset.fst"
        raw = b"expected bytes"
        checksum = hashlib.sha256(raw).hexdigest()
        manifest = dict(schema_version=1, source="go", date="2026-12-01",
                        version="020e672d9b2c", files={file: checksum})
        with tempfile.TemporaryDirectory() as folder:
            with patch("geneset._fetch", return_value=json.dumps(manifest).encode()):
                current, cache, _ = _manifest(url, "go", None, Path(folder), False)
            fixed, _, cached = _manifest(url, "go", release, Path(folder), True)
            self.assertEqual(fixed, current)
            self.assertTrue(cached)
            with patch("geneset._fetch", return_value=b"invalid"):
                with self.assertRaisesRegex(ValueError, "Checksum mismatch"):
                    _table(fixed, file, url, cache, False)
            self.assertFalse((cache / "files" / f"{checksum}.fst").exists())

    def test_invalid_ontology_and_version(self):
        with self.assertRaisesRegex(ValueError, "Choose ontology"):
            get_go(ontology="bpp")
        with self.assertRaisesRegex(ValueError, "release ID"):
            get_go(version="../invalid")


if __name__ == "__main__":
    unittest.main()
