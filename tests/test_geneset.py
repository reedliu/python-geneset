import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from urllib.error import URLError

from geneset import GeneSets, find_sets, get_go, get_hpo, list_versions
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

    def test_versions_follow_the_getter_and_check_required_tables(self):
        current = dict(date="2026-12-09", version="e1a6a810df70")
        older = dict(date="2026-12-08", version="5874a23ed098")
        missing = dict(date="2026-12-07", version="000000000000")
        base, fallback = "https://example.org/kegg", "https://example.org/archive"
        members, names = "ko/mmu_geneset.fst", "ko/terms_geneset_name.fst"

        def manifest(release, *paths):
            return dict(release, schema_version=1, source="kegg",
                        files=dict.fromkeys(paths, "a" * 64))

        catalog = {"aliases": {}, "databases": {"kegg": {
            "organisms": {"mmu": "Mus musculus"}, "collections": [],
        }}}
        responses = {
            base + "/latest.json": dict(manifest(current, members), releases=[missing, older]),
            base + "/releases/2026-12-07-000000000000/manifest.json": manifest(missing),
            base + "/releases/2026-12-08-5874a23ed098/manifest.json": manifest(older, members, names),
            fallback + "/latest.json": manifest(current, members, names),
        }

        def fetch(url):
            if url not in responses:
                raise URLError("missing")
            return json.dumps(responses[url]).encode()

        with tempfile.TemporaryDirectory() as folder:
            with patch("geneset._catalog", return_value=catalog), \
                 patch("geneset._bases", return_value=[base, fallback]), \
                 patch("geneset._fetch", side_effect=fetch):
                online = list_versions("kegg", "mmu", "ko", data_dir=folder)
                offline = list_versions("kegg", "mmu", "ko", data_dir=folder, offline=True)
        self.assertEqual(online, offline)
        self.assertEqual([row["version"] for row in online],
                         ["2026-12-09-e1a6a810df70", "2026-12-08-5874a23ed098"])
        self.assertEqual([row["latest"] for row in online], [True, False])

    def test_hpo_preserves_labels_and_deduplicates_members(self):
        raw = (
            "hpo_id\thpo_name\tncbi_gene_id\n"
            'HP:1\tSjögren "label"\t001\n'
            'HP:1\tSjögren "label"\t001\n'
            'HP:1\tSjögren "label"\t002\n'
        ).encode()
        manifest = dict(schema_version=1, source="hpo", date="2026-12-01",
                        version="bd7a7c4cf4aa",
                        files={"genes_to_phenotype.txt": hashlib.sha256(raw).hexdigest()})
        catalog = {"aliases": {"human": "homo sapiens"}, "databases": {"hpo": {
            "organisms": {"Homo_sapiens": "Homo sapiens"}, "collections": [],
        }}}
        with tempfile.TemporaryDirectory() as folder:
            with patch("geneset._catalog", return_value=catalog), \
                 patch("geneset._fetch", side_effect=[json.dumps(manifest).encode(), raw]):
                current = get_hpo(data_dir=folder)
            with patch("geneset._catalog", return_value=catalog), \
                 patch("geneset._fetch", side_effect=AssertionError("offline fetch")):
                pinned = get_hpo(data_dir=folder, version=current.version, offline=True)
        self.assertEqual(pinned.members, [("HP:1", "001"), ("HP:1", "002")])
        self.assertEqual(pinned.names, {"HP:1": 'Sjögren "label"'})

    def test_invalid_ontology_and_version(self):
        with self.assertRaisesRegex(ValueError, "Choose ontology"):
            get_go(ontology="bpp")
        with self.assertRaisesRegex(ValueError, "release ID"):
            get_go(version="../invalid")


if __name__ == "__main__":
    unittest.main()
