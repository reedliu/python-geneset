"""Retrieve published gene sets in Python."""

from collections import defaultdict
from dataclasses import dataclass
from difflib import get_close_matches
from hashlib import sha256
import json
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from urllib.error import URLError
from urllib.request import urlopen

from ._fst import read_pairs as _read_pairs

__all__ = ["GeneSets", "find_sets", "get_go", "get_kegg", "get_wiki"]

_CATALOG = "https://reedliu.github.io/geneset/species.json"
_STAGING = "https://genekitr-china.oss-accelerate.aliyuncs.com/anno/geneset/v1/staging"
_KEGG_BASE = "https://genekitr-geneset.oss-cn-shenzhen.aliyuncs.com/anno/geneset/v2/kegg"
_KEGG_NAMES = "2026-12-08-c4a5396c72f3"
_SOURCES = ("go", "kegg", "wikipathway")
_VERSION = re.compile(r"\d{4}-\d{2}-\d{2}-[0-9a-f]{12}")


@dataclass
class GeneSets:
    """Two-column membership and name tables, plus annotation metadata."""

    members: list[tuple[str, str]]
    names: dict[str, str]
    annotation: dict

    @property
    def version(self) -> str:
        """Full data release ID."""
        return self.annotation["version"]

    def as_dict(self) -> dict[str, list[str]]:
        """Return set IDs and unique member genes for GSEApy."""
        groups = defaultdict(list)
        for term, gene in self.members:
            groups[term].append(gene)
        return {term: list(dict.fromkeys(genes)) for term, genes in groups.items()}

    def write_gmt(self, path):
        """Write GMT and a JSON sidecar containing the annotation metadata."""
        path = Path(path)
        with path.open("w", encoding="utf-8", newline="\n") as output:
            for term, genes in self.as_dict().items():
                name = " ".join(self.names.get(term, term).split())
                output.write("\t".join([term, name, *genes]) + "\n")
        sidecar = path.with_suffix(path.suffix + ".json")
        sidecar.write_text(json.dumps(self.annotation, ensure_ascii=False, indent=2) + "\n",
                           encoding="utf-8")


def _cache(data_dir):
    if data_dir is not None:
        return Path(data_dir).expanduser()
    if os.name == "nt" and os.getenv("LOCALAPPDATA"):
        return Path(os.environ["LOCALAPPDATA"]) / "geneset"
    return Path(os.getenv("XDG_CACHE_HOME", Path.home() / ".cache")) / "geneset"


def _fetch(url):
    with urlopen(url, timeout=45) as response:
        return response.read()


def _write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
        temporary.write(data)
    try:
        Path(temporary.name).replace(path)
    finally:
        Path(temporary.name).unlink(missing_ok=True)


def _catalog(cache, offline):
    path = cache / "species.json"
    if not offline:
        try:
            payload = _fetch(_CATALOG)
            catalog = json.loads(payload)
        except (URLError, OSError, ValueError):
            if not path.is_file():
                raise RuntimeError("Could not download the geneset species catalog.") from None
        else:
            _write(path, payload)
            return catalog
    if not path.is_file():
        raise FileNotFoundError("No cached species catalog. Run find_sets() online first.")
    return json.loads(path.read_bytes())


def _normalize(value):
    return " ".join(value.replace("_", " ").casefold().split())


def _matching_codes(database, organism, aliases, *, exact=False):
    names = database["organisms"]
    if organism is None:
        return list(names)
    key = _normalize(organism)
    matches = [code for code in names if _normalize(code) == key]
    if matches:
        return matches
    key = aliases.get(key, key)
    keys = {code: _normalize(name.split(" (", 1)[0]) for code, name in names.items()}
    matches = [code for code, name in keys.items() if name == key]
    if matches or exact:
        return matches
    return [code for code, name in keys.items() if key in name]


def find_sets(organism=None, source=None, category=None, *, data_dir=None, offline=False):
    """List available GO, KEGG and WikiPathways collections as dictionaries."""
    catalog = _catalog(_cache(data_dir), offline)
    rows = []
    sources = _SOURCES if source is None else (source.casefold(),)
    for source in sources:
        if source not in _SOURCES:
            raise ValueError("Choose source='go', 'kegg', or 'wikipathway'.")
        database = catalog["databases"][source]
        matching = set(_matching_codes(database, organism, catalog["aliases"]))
        for collection in database["collections"]:
            if category is not None and collection["category"].casefold() != category.casefold():
                continue
            for code in collection["codes"]:
                if code in matching:
                    rows.append(dict(source=source, code=code, organism=database["organisms"][code],
                                     category=collection["category"], version=collection["version"],
                                     id_type=collection.get("id_type", "Unknown")))
    return rows


def _bases(source, category):
    bases = [
        f"{_STAGING}/reedliu/v2/{source}",
        f"{_STAGING}/reedliu/{source}",
        f"{_STAGING}/{source}",
    ]
    if source == "kegg" and category in ("pathway", "module", "disease", "drug", "brite", "ko"):
        bases.insert(0, _KEGG_BASE)
    return bases


def _manifest(base, source, version, cache, offline):
    suffix = f"releases/{version}/manifest.json" if version else "latest.json"
    folder = cache / sha256(base.encode()).hexdigest()[:16]
    target = folder / suffix
    if not offline:
        try:
            data = _fetch(f"{base}/{suffix}")
        except (URLError, OSError):
            data = None
        else:
            _write(target, data)
    else:
        data = None
    if data is None:
        if not target.is_file():
            return None, folder, False
        data = target.read_bytes()
        cached = True
    else:
        cached = False
    index = json.loads(data)
    release = f"{index['date']}-{index['version']}"
    if index.get("schema_version") != 1 or index.get("source") != source or not _VERSION.fullmatch(release):
        raise ValueError("Invalid geneset release manifest.")
    if version and release != version:
        raise ValueError("The manifest does not match the requested geneset version.")
    if not version:
        existing = folder / "releases" / release / "manifest.json"
        _write(existing, data)
    return index, folder, cached


def _table(index, relative, base, folder, offline):
    checksum = index["files"][relative]
    if not re.fullmatch(r"[0-9a-f]{64}", checksum):
        raise ValueError("Invalid geneset file checksum.")
    path = folder / "files" / f"{checksum}.fst"
    if not path.is_file() or sha256(path.read_bytes()).hexdigest() != checksum:
        if offline:
            raise FileNotFoundError(f"No verified cached table for {relative}.")
        release = f"{index['date']}-{index['version']}"
        data = _fetch(f"{base}/releases/{release}/{relative}")
        if sha256(data).hexdigest() != checksum:
            raise ValueError(f"Checksum mismatch for {relative}.")
        _write(path, data)
    return _read_pairs(str(path))


def _get(source, organism, category, version, data_dir, offline):
    version = None if version == "latest" else version
    if version is not None and not _VERSION.fullmatch(version):
        raise ValueError("Use a release ID such as '2026-12-01-806461a1b52c' for version.")
    cache = _cache(data_dir)
    catalog = _catalog(cache, offline)
    database = catalog["databases"][source]
    codes = _matching_codes(database, organism, catalog["aliases"], exact=True)
    if len(codes) != 1:
        choices = ", ".join(get_close_matches(organism.casefold(), database["organisms"].keys(), n=3))
        hint = f" Similar codes: {choices}." if choices else ""
        raise ValueError(f"Choose one {source} organism from find_sets().{hint}")
    code = codes[0]
    if not re.fullmatch(r"[A-Za-z0-9_-]+", code):
        raise ValueError("Invalid organism code in the species catalog.")
    stem = f"{category}/{code}_{category}" if source == "go" else code
    if source == "kegg":
        stem = f"{category}/{code}"
    name_stem = f"{category}/terms" if source == "kegg" and category in ("ko", "brite") else stem
    members_path = f"{stem}_geneset.fst"
    names_path = f"{name_stem}_geneset_name.fst"
    for base in _bases(source, category):
        index, folder, cached = _manifest(base, source, version, cache, offline)
        if index is None or members_path not in index["files"]:
            continue
        name_base, name_folder, name_index = base, folder, index
        if names_path not in index["files"] and base == _KEGG_BASE and category in (
            "pathway", "module", "disease", "drug"
        ):
            for candidate in _bases(source, category)[1:]:
                archive, archive_folder, _ = _manifest(candidate, source, _KEGG_NAMES, cache, offline)
                if archive is not None and names_path in archive["files"]:
                    name_base, name_folder, name_index = candidate, archive_folder, archive
                    break
        if names_path not in name_index["files"]:
            continue
        members = _table(index, members_path, base, folder, offline)
        names = dict(_table(name_index, names_path, name_base, name_folder, offline))
        if source == "kegg":
            names = {term: names.get(term, term) for term in dict.fromkeys(term for term, _ in members)}
        release = f"{index['date']}-{index['version']}"
        annotation = {key: index[key] for key in ("license", "downloaded_date", "published_date")
                      if key in index}
        upstream = index.get("upstream", {})
        official_date = upstream.get("category_dates", {}).get(category) if source == "kegg" else None
        id_type = next(
            (entry.get("id_type", "Unknown") for entry in database["collections"]
             if code in entry["codes"] and entry["category"] == category and entry["version"] == release),
            "Unknown",
        )
        if source == "wikipathway" or (source == "kegg" and code in ("hsa", "mmu", "rno")):
            id_type = "NCBI Gene"
        if source == "go":
            id_type = upstream.get("gene_id_types", {}).get(code, id_type)
        annotation.update(source=source, organism=database["organisms"][code], code=code,
                          category=category, version=release, id_type=id_type,
                          official_date=official_date or index.get("official_date"), cached=cached,
                          attribution=upstream.get("attribution", {}))
        if name_index is not index:
            annotation["name_version"] = _KEGG_NAMES
        return GeneSets(members, names, annotation)
    requested = version or "latest"
    raise FileNotFoundError(f"No {source} {category} collection for {code} in release {requested}.")


def get_go(organism="human", ontology="bp", *, version=None, data_dir=None, offline=False):
    """Load GO terms and member genes for one ontology."""
    ontology = ontology.casefold()
    if ontology not in ("bp", "cc", "mf"):
        raise ValueError("Choose ontology='bp', 'cc', or 'mf'.")
    return _get("go", organism, ontology, version, data_dir, offline)


def get_wiki(organism="human", *, version=None, data_dir=None, offline=False):
    """Load WikiPathways sets for a species."""
    return _get("wikipathway", organism, "", version, data_dir, offline)


def get_kegg(organism="human", category="pathway", *, version=None, data_dir=None, offline=False):
    """Load a published KEGG category. Follow the dataset terms in annotation."""
    category = category.casefold()
    if category not in ("pathway", "module", "enzyme", "disease", "drug", "network", "ko", "brite"):
        raise ValueError("Choose a KEGG category from find_sets(source='kegg').")
    return _get("kegg", organism, category, version, data_dir, offline)
