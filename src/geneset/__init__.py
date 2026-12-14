"""Retrieve published gene sets in Python."""

from collections import defaultdict
import csv
from dataclasses import dataclass
from difflib import get_close_matches
from hashlib import sha256
import json
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from typing import Optional
from urllib.error import URLError
from urllib.request import urlopen

from ._fst import read_pairs as _read_pairs

__all__ = [
    "GeneSets", "find_sets", "list_versions",
    "get_go", "get_kegg", "get_wiki", "get_reactome",
    "get_interpro", "get_bgee", "get_hpa", "get_rhea", "get_string", "get_complex_portal",
    "get_do", "get_disgenet", "get_ncg", "get_covid19", "get_hpo", "get_orphadata",
    "get_msigdb", "get_enrichr", "get_mesh", "read_sets",
]

_CATALOG = "https://reedliu.github.io/geneset/species.json"
_STAGING = "https://genekitr-china.oss-accelerate.aliyuncs.com/anno/geneset/v1/staging"
_KEGG_BASE = "https://genekitr-geneset.oss-cn-shenzhen.aliyuncs.com/anno/geneset/v2/kegg"
_KEGG_NAMES = "2026-12-08-c4a5396c72f3"
_HUMAN_DISEASE = ("do", "disgenet", "ncg", "covid19_clinical", "hpo", "orphadata")
_SOURCES = (
    "go", "kegg", "wikipathway", "reactome", "msigdb", "enrichrdb", "mesh",
    "interpro", "bgee", "hpa", "rhea", "string", "complexportal", *_HUMAN_DISEASE,
)
_KEGG_CATEGORIES = ("pathway", "module", "enzyme", "disease", "drug", "network", "ko", "brite")
_KEGG_ARCHIVE_NAMES = ("pathway", "module", "disease", "drug")
_VERSION = re.compile(r"\d{4}-\d{2}-\d{2}-[0-9a-f]{12}")


@dataclass
class GeneSets:
    """Two-column membership and name tables, plus annotation metadata."""

    members: list[tuple[str, str]]
    names: dict[str, str]
    annotation: dict
    evidence: Optional[list[tuple[str, str]]] = None

    @property
    def version(self) -> Optional[str]:
        """Data release ID, if available."""
        return self.annotation.get("version")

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
    if key == "saccharomyces cerevisiae" and "559292" in names:
        return ["559292"]
    keys = {code: _normalize(name.split(" (", 1)[0]) for code, name in names.items()}
    matches = [code for code, name in keys.items() if name == key]
    if matches or exact:
        return matches
    return [code for code, name in keys.items() if key in name]


def _source_key(source):
    source = source.casefold()
    source = {"wiki": "wikipathway", "complex_portal": "complexportal",
              "covid19": "covid19_clinical", "enrichr": "enrichrdb"}.get(source, source)
    if source not in _SOURCES:
        raise ValueError(f"Unknown source {source!r}. Choose from {', '.join(_SOURCES)}.")
    return source


def find_sets(organism=None, source=None, category=None, *, data_dir=None, offline=False,
              show="collections", search=None):
    """List collections, or search published Enrichr libraries with show="libraries"."""
    if show == "libraries" and (source is None or _source_key(source) == "enrichrdb"):
        return _enrichr_libraries(organism or "human", search, data_dir, offline)
    if show != "collections":
        raise ValueError('Use show="collections" or show="libraries" for Enrichr.')
    catalog = _catalog(_cache(data_dir), offline)
    rows = []
    sources = _SOURCES if source is None else (_source_key(source),)
    for source in sources:
        database = catalog["databases"].get(source)
        if database is None:
            continue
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


def _release_id(index):
    return f"{index['date']}-{index['version']}"


def _manifest(base, source, version, cache, offline):
    suffix = f"releases/{version}/manifest.json" if version else "latest.json"
    folder = cache / sha256(base.encode()).hexdigest()[:16]
    target = folder / suffix
    data = None
    if not offline:
        try:
            data = _fetch(f"{base}/{suffix}")
        except (URLError, OSError):
            pass
    cached = data is None
    if cached:
        if not target.is_file():
            return None, folder, False
        data = target.read_bytes()
    index = json.loads(data)
    release = _release_id(index)
    if (index.get("schema_version") != 1 or index.get("source") != source
            or not _VERSION.fullmatch(release) or not isinstance(index.get("files"), dict)):
        raise ValueError("Invalid geneset release manifest.")
    if version and release != version:
        raise ValueError("The manifest does not match the requested geneset version.")
    if not cached:
        _write(target, data)
    if not version:
        existing = folder / "releases" / release / "manifest.json"
        _write(existing, data)
    return index, folder, cached


def _file(index, relative, base, folder, offline):
    checksum = index["files"][relative]
    if not re.fullmatch(r"[0-9a-f]{64}", checksum):
        raise ValueError("Invalid geneset file checksum.")
    path = folder / "files" / f"{checksum}{Path(relative).suffix}"
    if not path.is_file() or sha256(path.read_bytes()).hexdigest() != checksum:
        if offline:
            raise FileNotFoundError(f"No verified cached table for {relative}.")
        data = _fetch(f"{base}/releases/{_release_id(index)}/{relative}")
        if sha256(data).hexdigest() != checksum:
            raise ValueError(f"Checksum mismatch for {relative}.")
        _write(path, data)
    return path


def _table(index, relative, base, folder, offline):
    return _read_pairs(str(_file(index, relative, base, folder, offline)))


def _organism_code(source, database, organism, aliases):
    codes = _matching_codes(database, organism, aliases, exact=True)
    if len(codes) != 1:
        key = _normalize(organism)
        choices = {_normalize(code): code for code in database["organisms"]}
        choices.update({_normalize(name): name for name in database["organisms"].values()})
        choices.update({alias: name for alias, name in aliases.items() if name in choices})
        similar = [choices[key] for key in get_close_matches(key, choices, n=3)]
        hint = f" Did you mean {', '.join(dict.fromkeys(similar))}?" if similar else ""
        raise ValueError(f"Choose one {source} organism from find_sets().{hint}")
    code = codes[0]
    if not re.fullmatch(r"[A-Za-z0-9_-]+", code):
        raise ValueError("Invalid organism code in the species catalog.")
    return code


def _paths(source, code, category):
    if source == "hpo":
        return source, {"members": "genes_to_phenotype.txt"}
    stem = code
    if source == "go":
        stem = f"{category}/{code}_{category}"
    elif source == "kegg":
        stem = f"{category}/{code}"
    elif source in _HUMAN_DISEASE:
        stem = "human"
    paths = {"members": f"{stem}_geneset.fst"}
    if source == "ncg":
        return f"ncg_{category}", paths
    name_stem = f"{category}/terms" if source == "kegg" and category in ("ko", "brite") else stem
    paths["names"] = f"{name_stem}_geneset_name.fst"
    if source == "complexportal":
        paths["evidence"] = f"{stem}_evidence.fst"
    return source, paths


def _name_snapshot(source, category, base, index, folder, paths, cache, offline):
    if index is None or any(
        path not in index["files"] for key, path in paths.items() if key != "names"
    ):
        return None
    if "names" not in paths or paths["names"] in index["files"]:
        return base, index, folder
    if base == _KEGG_BASE and category in _KEGG_ARCHIVE_NAMES:
        for candidate in _bases(source, category)[1:]:
            archive, archive_folder, _ = _manifest(candidate, source, _KEGG_NAMES, cache, offline)
            if archive is not None and paths["names"] in archive["files"]:
                return candidate, archive, archive_folder
    return None


def _dates(index, category):
    upstream = index.get("upstream", {})
    return {
        "official_date": (
            upstream.get("category_dates", {}).get(category)
            or index.get("official_date")
            or upstream.get("date")
        ),
        "downloaded_date": index.get("downloaded_date"),
        "published_date": index.get("published_date"),
    }


def _id_type(database, source, code, category, index):
    if source == "kegg":
        return "NCBI Gene" if code in ("hsa", "mmu", "rno") else "KEGG Gene"
    if source == "go":
        recorded = index.get("upstream", {}).get("gene_id_types", {}).get(code)
        if recorded:
            return recorded
    matching = [entry for entry in database["collections"]
                if entry["category"] == category and code in entry["codes"]]
    for entry in matching:
        if entry["version"] == _release_id(index):
            return entry.get("id_type", "Unknown")
    return matching[0].get("id_type", "Unknown") if matching and source != "go" else "Unknown"


def _read_hpo(path):
    members, names = {}, {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            term = row["hpo_id"]
            members[term, row["ncbi_gene_id"]] = None
            names[term] = row["hpo_name"]
    return list(members), names


def _get(source, organism, category, version, data_dir, offline):
    version = None if version == "latest" else version
    if version is not None and not _VERSION.fullmatch(version):
        raise ValueError("Use a release ID such as '2026-12-01-806461a1b52c' for version.")
    cache = _cache(data_dir)
    catalog = _catalog(cache, offline)
    database = catalog["databases"][source]
    code = _organism_code(source, database, organism, catalog["aliases"])
    family, paths = _paths(source, code, category)
    for base in _bases(family, category):
        index, folder, cached = _manifest(base, family, version, cache, offline)
        names_snapshot = _name_snapshot(family, category, base, index, folder, paths, cache, offline)
        if names_snapshot is None:
            continue
        name_base, name_index, name_folder = names_snapshot
        names, evidence = {}, None
        if source == "hpo":
            members, names = _read_hpo(_file(index, paths["members"], base, folder, offline))
        else:
            members = _table(index, paths["members"], base, folder, offline)
            if "names" in paths:
                names = dict(_table(name_index, paths["names"], name_base, name_folder, offline))
            if "evidence" in paths:
                evidence = _table(index, paths["evidence"], base, folder, offline)
        if source == "kegg":
            names = {term: names.get(term, term) for term in dict.fromkeys(term for term, _ in members)}
        upstream = index.get("upstream", {})
        annotation = dict(source=family, organism=database["organisms"][code], code=code,
                          category=category, version=_release_id(index), cached=cached,
                          id_type=_id_type(database, source, code, category, index),
                          attribution=upstream.get("attribution", {}), **_dates(index, category))
        for key in ("license", "checked_date"):
            if key in index:
                annotation[key] = index[key]
        annotation["upstream"] = {
            key: upstream[key]
            for key in ("name", "date", "version", "url", "status", "archive_modified_date")
            if key in upstream
        }
        if name_index is not index:
            annotation["name_version"] = _release_id(name_index)
        return GeneSets(members, names, annotation, evidence)
    requested = version or "latest"
    raise FileNotFoundError(f"No {source} {category} collection for {code} in release {requested}.")


def list_versions(source, organism="human", category=None, *, data_dir=None, offline=False,
                  library=None, method=None):
    """List releases for one collection. Pass a returned version to its getter."""
    source = _source_key(source)
    if source in ("msigdb", "enrichrdb", "mesh"):
        return _collection_versions(source, organism, category, library, method, data_dir, offline)
    default = {"go": "bp", "kegg": "pathway", "ncg": "v7"}.get(source, "")
    category = default if category is None else category.casefold()
    choices = {"go": ("bp", "cc", "mf"), "kegg": _KEGG_CATEGORIES, "ncg": ("v6", "v7")}.get(source, ("",))
    if category not in choices:
        raise ValueError(f"Choose a category from find_sets(source={source!r}).")
    cache = _cache(data_dir)
    catalog = _catalog(cache, offline)
    code = _organism_code(source, catalog["databases"][source], organism, catalog["aliases"])
    family, paths = _paths(source, code, category)

    releases = {}
    latest = None
    for base in _bases(family, category):
        current, folder, _ = _manifest(base, family, None, cache, offline)
        candidates = {}
        if current is not None:
            candidates[_release_id(current)] = current
            for entry in current.get("releases", []):
                candidates.setdefault(_release_id(entry), entry)
        if offline:
            for file in folder.glob("releases/*/manifest.json"):
                if _VERSION.fullmatch(file.parent.name):
                    candidates.setdefault(file.parent.name, {})
        for version, entry in candidates.items():
            is_current = current is not None and version == _release_id(current)
            if version in releases and not (is_current and latest is None):
                continue
            if not _VERSION.fullmatch(version):
                continue
            index = current
            if not is_current:
                index, _, _ = _manifest(base, family, version, cache, offline)
            if _name_snapshot(family, category, base, index, folder, paths, cache, offline) is None:
                continue
            if is_current and latest is None:
                latest = version
            dates = {key: value or entry.get(key) for key, value in _dates(index, category).items()}
            releases.setdefault(version, dict(version=version, **dates))

    order = sorted(releases, key=lambda version: (version == latest, version), reverse=True)
    return [dict(releases[version], latest=version == latest) for version in order]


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
    if category not in _KEGG_CATEGORIES:
        raise ValueError("Choose a KEGG category from find_sets(source='kegg').")
    return _get("kegg", organism, category, version, data_dir, offline)


def get_reactome(organism="human", *, version=None, data_dir=None, offline=False):
    """Load Reactome pathways for a species."""
    return _get("reactome", organism, "", version, data_dir, offline)


def get_interpro(organism="human", *, version=None, data_dir=None, offline=False):
    """Load InterPro protein families and domains."""
    return _get("interpro", organism, "", version, data_dir, offline)


def get_bgee(organism="human", *, version=None, data_dir=None, offline=False):
    """Load Bgee anatomical expression sets."""
    return _get("bgee", organism, "", version, data_dir, offline)


def get_hpa(organism="human", *, version=None, data_dir=None, offline=False):
    """Load Human Protein Atlas subcellular localization sets."""
    return _get("hpa", organism, "", version, data_dir, offline)


def get_rhea(organism="human", *, version=None, data_dir=None, offline=False):
    """Load Rhea biochemical reaction sets."""
    return _get("rhea", organism, "", version, data_dir, offline)


def get_string(organism="human", *, version=None, data_dir=None, offline=False):
    """Load STRING local network clusters."""
    return _get("string", organism, "", version, data_dir, offline)


def get_complex_portal(organism="human", *, version=None, data_dir=None, offline=False):
    """Load Complex Portal protein complexes and evidence codes."""
    return _get("complexportal", organism, "", version, data_dir, offline)


def get_do(*, version=None, data_dir=None, offline=False):
    """Load human Disease Ontology sets."""
    return _get("do", "human", "", version, data_dir, offline)


def get_disgenet(*, version=None, data_dir=None, offline=False):
    """Load the published human DisGeNET archive."""
    return _get("disgenet", "human", "", version, data_dir, offline)


def get_covid19(*, version=None, data_dir=None, offline=False):
    """Load human COVID-19 clinical expression signatures."""
    return _get("covid19_clinical", "human", "", version, data_dir, offline)


def get_hpo(*, version=None, data_dir=None, offline=False):
    """Load Human Phenotype Ontology sets."""
    return _get("hpo", "human", "", version, data_dir, offline)


def get_orphadata(*, version=None, data_dir=None, offline=False):
    """Load human Orphanet disorder sets."""
    return _get("orphadata", "human", "", version, data_dir, offline)


def get_ncg(edition="v7", *, version=None, data_dir=None, offline=False):
    """Load Network of Cancer Genes edition v7 or v6."""
    edition = edition.casefold()
    if edition not in ("v6", "v7"):
        raise ValueError("Choose edition='v6' or 'v7'.")
    return _get("ncg", "human", edition, version, data_dir, offline)


from ._collections import (  # Imported after the shared snapshot helpers are defined.
    collection_versions as _collection_versions,
    enrichr_libraries as _enrichr_libraries,
    get_enrichr,
    get_mesh,
    get_msigdb,
)
from ._custom import read_sets
