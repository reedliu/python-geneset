"""Read local gene-set tables."""

from collections import Counter
from collections.abc import Mapping
import csv
import gzip
import math
from pathlib import Path

from . import GeneSets

_EXTENSIONS = (".csv", ".tsv", ".txt", ".gmt", ".gmt.gz", ".xls", ".xlsx")


def _cell(value):
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return ""
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("Use text or finite numbers in gene-set tables.")
        if value.is_integer():
            return str(int(value))
    if not isinstance(value, (str, int, float)):
        raise ValueError("Use text or finite numbers in gene-set tables.")
    return str(value).strip()


def _rows(data):
    if hasattr(data, "to_dict"):
        data = data.to_dict("records")
    for row in data:
        if not isinstance(row, Mapping) or "id" not in row or "gene" not in row:
            raise ValueError("Use a table with id and gene columns and an optional name column.")
        term, gene, name = (_cell(row.get(key)) for key in ("id", "gene", "name"))
        if not term or not gene:
            raise ValueError("Fill in every id and gene value.")
        yield term, gene, name


def _excel(path, sheet):
    if path.suffix.casefold() == ".xlsx":
        try:
            from openpyxl import load_workbook
        except ImportError as error:
            raise ImportError("Install geneset[excel] to import Excel files.") from error
        book = load_workbook(path, read_only=True, data_only=True)
        try:
            worksheet = book[sheet] if isinstance(sheet, str) else book.worksheets[sheet - 1]
            yield from worksheet.values
        finally:
            book.close()
    else:
        try:
            import xlrd
        except ImportError as error:
            raise ImportError("Install geneset[excel] to import Excel files.") from error
        with xlrd.open_workbook(str(path), on_demand=True) as book:
            worksheet = book.sheet_by_name(sheet) if isinstance(sheet, str) else book.sheet_by_index(sheet - 1)
            yield from (worksheet.row_values(i) for i in range(worksheet.nrows))


def _file_rows(path, sheet):
    name = path.name.casefold()
    if name.endswith((".gmt", ".gmt.gz")):
        opener = gzip.open if name.endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
            for line in handle:
                if not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 3 or not fields[0].strip():
                    raise ValueError("Use one GMT row per set with a description and at least one gene.")
                term, label, *genes = fields
                label = "" if label.strip().casefold() == "na" else label
                for gene in genes:
                    if gene.strip():
                        yield term.strip(), gene.strip(), label.strip()
    elif name.endswith((".xlsx", ".xls")):
        values = _excel(path, sheet)
        try:
            headers = next(values, ())
            yield from _rows(dict(zip(headers, row)) for row in values
                             if any(value is not None and value != "" for value in row))
        finally:
            values.close()
    elif name.endswith((".csv", ".tsv", ".txt")):
        with path.open("rb") as raw:
            encoding = "utf-16" if raw.read(2) in (b"\xff\xfe", b"\xfe\xff") else "utf-8-sig"
        with path.open(encoding=encoding, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="," if name.endswith(".csv") else "\t")
            yield from _rows(reader)
    else:
        raise ValueError(f"Unsupported file format: {path.name}.")


def _combine(tables):
    ids = [dict.fromkeys(term for term, _, _ in rows) for _, rows in tables]
    counts = Counter(term for terms in ids for term in terms)
    used = {term for term, count in counts.items() if count == 1}
    members, names = {}, {}
    for (path, rows), terms in zip(tables, ids):
        assigned = {}
        for term in terms:
            target = term
            if counts[term] > 1:
                stem = path.stem if path.suffix.casefold() != ".gz" else Path(path.stem).stem
                target = f"{stem}::{term}"
                suffix = 1
                while target in used:
                    target = f"{stem}::{term}.{suffix}"
                    suffix += 1
                used.add(target)
            assigned[term] = target
        for term, gene, name in rows:
            term = assigned[term]
            members[term, gene] = None
            if name:
                if term in names and names[term] != name:
                    raise ValueError(f"Use one display name for {term!r}.")
                names[term] = name
    if not members:
        raise ValueError("No gene-set memberships found.")
    return list(members), {term: names.get(term, term) for term in dict.fromkeys(t for t, _ in members)}


def read_sets(data, *, organism=None, id_type=None, sheet=1):
    """Import a table, one or more files, or a directory into a GeneSets object."""
    if not isinstance(sheet, (int, str)) or isinstance(sheet, int) and sheet < 1:
        raise ValueError("Supply an Excel sheet name or a positive sheet number.")
    if isinstance(data, (str, Path)):
        path = Path(data).expanduser()
        data = [path]
        if path.is_dir():
            data = sorted(item for item in path.iterdir() if item.is_file()
                          and item.name.casefold().endswith(_EXTENSIONS)
                          and not item.name.startswith("~$"))
    if hasattr(data, "to_dict"):
        tables = [(None, list(_rows(data)))]
    else:
        records = list(data)
        if records and all(isinstance(item, (str, Path)) for item in records):
            paths = dict.fromkeys(Path(item).expanduser().resolve() for item in records)
            tables = []
            for path in paths:
                rows = list(_file_rows(path, sheet))
                if not rows:
                    raise ValueError(f"No gene-set memberships in {path.name}.")
                tables.append((path, rows))
        else:
            tables = [(None, list(_rows(records)))]
    members, names = _combine(tables)
    annotation = dict(source="custom", organism=organism, id_type=id_type or "Unknown")
    return GeneSets(members, names, annotation)
