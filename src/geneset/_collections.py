"""Published snapshots for MSigDB, Enrichr and MeSH."""

from hashlib import sha256
from importlib.resources import files
import json
import re

from . import (
    GeneSets, _VERSION, _bases, _cache, _catalog, _dates, _file, _manifest,
    _organism_code, _read_pairs, _release_id, _table,
)

_MSIGDB_VERSION = re.compile(r"(\d{4})\.(\d+)\.(Hs|Mm)")
_MESH_CURRENT = ("hsa", "mmu", "rno")
_ENRICHR_SOURCES = ("enrichrdb", "enrichrdb_archive")


def _organism(source, organism, cache, offline):
    catalog = _catalog(cache, offline)
    database = catalog["databases"][source]
    code = _organism_code(source, database, organism, catalog["aliases"])
    return code, database


def _pin(version):
    if version is None or version == "latest":
        return None
    if not isinstance(version, str) or not _VERSION.fullmatch(version):
        raise ValueError("Use a snapshot ID from list_versions().")
    return version


def _indexes(source, cache, offline, version=None, *, history=False):
    for base in _bases(source, ""):
        index, folder, cached = _manifest(base, source, version, cache, offline)
        if index is not None:
            yield base, index, folder, cached
        if not history or version:
            continue
        entries = {_release_id(row) for row in (index or {}).get("releases", ())}
        if offline:
            entries.update(path.parent.name for path in folder.glob("releases/*/manifest.json"))
        if index is not None:
            entries.discard(_release_id(index))
        for release in sorted(entries, reverse=True):
            if _VERSION.fullmatch(release):
                old, _, cached = _manifest(base, source, release, cache, offline)
                if old is not None:
                    yield base, old, folder, cached


def _collection(source, code, database, category, id_type, snapshot, path, offline,
                *, names_path=None, official_version=None, official_date=None):
    base, index, folder, cached = snapshot
    upstream = index.get("upstream", {})
    info = dict(source=source, organism=database["organisms"][code], code=code,
                category=category, id_type=id_type, cached=cached,
                version=official_version or _release_id(index), **_dates(index, category))
    for field in ("license", "checked_date"):
        if field in index:
            info[field] = index[field]
    info["upstream"] = {key: value for key, value in upstream.items()
                        if key in ("name", "status", "archive_modified_date", "attribution")}
    archive_date = upstream.get("archive_modified_dates", {}).get(path)
    if archive_date:
        info["upstream"]["archive_modified_date"] = archive_date
    if official_version:
        info.update(official_date=official_date, snapshot_version=_release_id(index))
    members = _table(index, path, base, folder, offline)
    if source == "msigdb_archive":
        mapped = [(term, gene) for term, gene in members if gene not in (None, "", "NA")]
        if len(mapped) != len(members):
            info["unmapped_rows"] = len(members) - len(mapped)
        members = mapped
    names = dict(_table(index, names_path, base, folder, offline)) if names_path else {}
    return GeneSets(members, names, info)


def _msigdb_matches(code, category, version, cache, offline, *, history=False):
    if not re.fullmatch(r"[A-Za-z0-9_-]+", category):
        raise ValueError("Choose an MSigDB category from find_sets(source='msigdb').")
    archive = version if version and _VERSION.fullmatch(version) else None
    mouse = re.match(r"^M(H|[0-9]+)(-|$)", category)
    if mouse and code != "Mus_musculus":
        raise ValueError("Native mouse MSigDB categories require the mouse organism.")
    edition = "Mm" if mouse else "Hs"
    native = bool(mouse or code == "Homo_sapiens")
    if version and not archive:
        if not native or not _MSIGDB_VERSION.fullmatch(version) or not version.endswith("." + edition):
            raise ValueError("Choose a release for this MSigDB collection from list_versions().")

    if native:
        collection = "C2-CP-KEGG_LEGACY" if category == "C2-CP-KEGG" else category
        fst_name = collection.lower() + ("-all" if "-" not in collection else "") + "_geneset.fst"
        field = "mouse" if mouse else "human"
        candidates = []
        for snapshot in _indexes("msigdb", cache, offline, archive, history=history):
            index = snapshot[1]
            upstream = index.get("upstream", {})
            for path in index["files"]:
                folder, _, filename = path.partition("/")
                release = folder.replace("_", ".")
                match = _MSIGDB_VERSION.fullmatch(release)
                if filename != fst_name or not match or match[3] != edition:
                    continue
                if version is None or archive or version == release:
                    date = upstream.get(field + "_date") if release == upstream.get(field + "_version") else None
                    candidates.append((snapshot, path, release, date))
        candidates.sort(key=lambda item: tuple(map(int, item[2].split(".")[:2])), reverse=True)
        yield from candidates

        if category == ("MH" if mouse else "H"):
            path = f"{code}_geneset.fst"
            for snapshot in _indexes("msigdb_hallmark", cache, offline, archive, history=history):
                index = snapshot[1]
                upstream = index.get("upstream", {})
                release = upstream.get(field + "_version")
                if release and path in index["files"] and (version is None or archive or version == release):
                    yield snapshot, path, release, upstream.get(field + "_date")

    if version is None or archive:
        stem = "MM/" if mouse else ""
        categories = [category]
        if category == "C2-CP-KEGG_LEGACY":
            categories.append("C2-CP-KEGG")
        for snapshot in _indexes("msigdb_archive", cache, offline, archive, history=history):
            for name in categories:
                path = f"{stem}{name}/{code}_geneset.fst"
                if path in snapshot[1]["files"]:
                    yield snapshot, path, None, None
                    break


def get_msigdb(organism="human", category="H", *, version=None, data_dir=None, offline=False):
    """Load a native MSigDB collection or a published ortholog projection."""
    cache = _cache(data_dir)
    code, database = _organism("msigdb", organism, cache, offline)
    category = category.strip().replace(":", "-").upper()
    version = None if version == "latest" else version
    for snapshot, path, official, date in _msigdb_matches(
        code, category, version, cache, offline, history=bool(version)
    ):
        return _collection(snapshot[1]["source"], code, database, category, "NCBI Gene",
                           snapshot, path, offline, official_version=official, official_date=date)
    raise FileNotFoundError(f"No MSigDB {category} collection for {code} in {version or 'latest'}.")


def _mesh_matches(code, database, category, method, version, cache, offline, *, history=False):
    if category not in tuple("ABCDEFGHIJKLMNZ"):
        raise ValueError("Choose a MeSH category from A–N or Z.")
    methods = {entry["category"].casefold(): entry["category"]
               for entry in database["collections"] if code in entry["codes"]}
    if method is None:
        method = next((key for key in ("gene2pubmed", "gendoo", "rbbh")
                       if key in methods), "")
    method = method.casefold()
    if method not in methods:
        raise ValueError(f"Choose an available MeSH method for {code}: {', '.join(methods)}.")
    candidates = []
    if method == "gene2pubmed" and code in _MESH_CURRENT:
        candidates.append(("mesh_gene2pubmed", f"{code}/{category}", f"{code}/{category}"))
    candidates.append(("mesh", f"{code}/{code}_{methods[method]}_{category}", f"{code}/{code}"))
    for source, stem, names in candidates:
        member_path = f"{stem}_geneset.fst"
        names_path = f"{names}_geneset_name.fst"
        for snapshot in _indexes(source, cache, offline, version, history=history):
            if {member_path, names_path} <= snapshot[1]["files"].keys():
                yield snapshot, member_path, names_path, methods[method]


def get_mesh(organism="human", category="A", *, method=None, version=None, data_dir=None, offline=False):
    """Load a MeSH descriptor category and its term names."""
    version = _pin(version)
    cache = _cache(data_dir)
    code, database = _organism("mesh", organism, cache, offline)
    category = category.upper()
    for snapshot, path, names, method in _mesh_matches(code, database, category, method, version, cache, offline):
        source = snapshot[1]["source"]
        id_type = "NCBI Gene" if source == "mesh_gene2pubmed" else "Unknown"
        result = _collection(source, code, database, category, id_type,
                             snapshot, path, offline, names_path=names)
        result.annotation["method"] = method
        return result
    raise FileNotFoundError(f"No MeSH category {category} for {code} in {version or 'latest'}.")


def _enrichr_path(code, library):
    key = sha256(library.encode("utf-8")).hexdigest()
    return f"{code}/{key}_geneset.fst"


def _enrichr_matches(code, library, version, cache, offline, *, history=False):
    if not isinstance(library, str) or not library.strip():
        raise ValueError("Choose a library from find_sets(source='enrichr', show='libraries').")
    path = _enrichr_path(code, library)
    for source in _ENRICHR_SOURCES:
        for snapshot in _indexes(source, cache, offline, version, history=history):
            if path in snapshot[1]["files"]:
                yield snapshot, path


def get_enrichr(library, organism="human", *, version=None, data_dir=None, offline=False):
    """Load an Enrichr library from a published snapshot or archive."""
    version = _pin(version)
    cache = _cache(data_dir)
    code, database = _organism("enrichrdb", organism, cache, offline)
    for snapshot, path in _enrichr_matches(code, library, version, cache, offline):
        return _collection(snapshot[1]["source"], code, database, library, "Library-specific",
                           snapshot, path, offline)
    raise FileNotFoundError(f"No Enrichr library {library!r} for {code} in {version or 'latest'}.")


def enrichr_libraries(organism, search, data_dir, offline):
    cache = _cache(data_dir)
    code, _ = _organism("enrichrdb", organism, cache, offline)
    names = {}
    for base, index, folder, _ in _indexes("enrichrdb", cache, offline):
        path = f"{code}/catalog.fst"
        if path in index["files"]:
            try:
                catalog = _file(index, path, base, folder, offline)
            except FileNotFoundError:
                continue
            names.update((name, False) for (name,) in _read_pairs(str(catalog), "library"))
            break
    archive = json.loads(files("geneset").joinpath("enrichr-archive-libraries.json").read_text(encoding="utf-8"))
    for _, index, _, _ in _indexes("enrichrdb_archive", cache, offline):
        for library in archive.get(code, ()):
            if _enrichr_path(code, library) in index["files"]:
                names.setdefault(library, True)
    match = re.compile(search, re.I) if search else None
    return [dict(library=name, organism=code, archive=is_archive)
            for name, is_archive in sorted(names.items()) if match is None or match.search(name)]


def collection_versions(source, organism, category, library, method, data_dir, offline):
    cache = _cache(data_dir)
    code, database = _organism(source, organism, cache, offline)
    if source == "msigdb":
        category = (category or "H").strip().replace(":", "-").upper()
        matches = ((snapshot, version, date) for snapshot, _, version, date in
                   _msigdb_matches(code, category, None, cache, offline, history=True))
    elif source == "mesh":
        category = (category or "A").upper()
        matches = ((snapshot, None, None) for snapshot, _, _, _ in
                   _mesh_matches(code, database, category, method, None, cache, offline, history=True))
    else:
        category = library
        matches = ((snapshot, None, None) for snapshot, _ in
                   _enrichr_matches(code, library, None, cache, offline, history=True))
    versions = {}
    for (_, index, _, _), version, date in matches:
        snapshot = _release_id(index)
        key = version or snapshot
        if key in versions:
            continue
        row = dict(version=key, latest=not versions, **_dates(index, category))
        if version:
            row.update(official_date=date, snapshot_version=snapshot)
        versions[key] = row
    return list(versions.values())
