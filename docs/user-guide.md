# geneset for Python

Find a gene-set collection for your species, inspect its members, and save the data release you used. The examples run with the base package and include a small custom collection you can create locally.

<span id="install"></span>

## 1. Install

Use CPython 3.9 or newer. PyPI provides wheels for CPython 3.10–3.14 on Linux x86-64, Apple Silicon and Intel Macs, and Windows x86-64. Installing from source requires a C/C++ compiler. [PyPI](https://pypi.org/project/geneset/)

```bash
python -m pip install --upgrade geneset
```

<span id="find-collections"></span>

## 2. Find a collection for your species

Does WikiPathways have a human collection, and which gene IDs does it use?

```python
from geneset import find_sets

for row in find_sets("human", source="wikipathway"):
    print(row["organism"], row["code"], row["id_type"])
```

```text
Homo sapiens Homo_sapiens NCBI Gene
```

Leave out `organism` to list all species for a source. Filter a collection with `category`, for example `find_sets("mouse", source="kegg", category="ko")`.

<span id="inspect-pathways"></span>

## 3. Open a collection and inspect a pathway

Open the latest available human WikiPathways collection and look up DNA replication by its pathway ID.

```python
from geneset import get_wiki

sets = get_wiki("human")
pathway = "WP466"
genes = sets.as_dict()[pathway]

print(sets.names[pathway], len(genes))
print(genes[:3])
print(sets.annotation["id_type"], sets.version)
```

One published snapshot returned the following. The member count can change with a new release.

```text
DNA replication 42
['1017', '10714', '10926']
NCBI Gene 2026-12-01-806461a1b52c
```

| Result | Contents |
| --- | --- |
| `sets.members` | Pairs of set ID and gene ID |
| `sets.names` | Labels keyed by set ID, when supplied by the collection |
| `sets.as_dict()` | Unique gene IDs grouped by set ID |
| `sets.annotation` | Source, organism, gene ID type and release details |
| `sets.version` | Data release ID |

Gene IDs are strings. Use the ID type recorded in `sets.annotation["id_type"]` when matching members to your own data.

<span id="databases"></span>

### Available databases

| Type | Functions |
| --- | --- |
| Ontologies, pathways and literature | `get_go()`, `get_kegg()`, `get_wiki()`, `get_reactome()`, `get_mesh()` |
| Signature libraries | `get_msigdb()`, `get_enrichr()` |
| Protein families, complexes, reactions and networks | `get_interpro()`, `get_complex_portal()`, `get_rhea()`, `get_string()` |
| Anatomy and subcellular localization | `get_bgee()`, `get_hpa()` |
| Diseases, phenotypes and clinical signatures | `get_do()`, `get_disgenet()`, `get_ncg()`, `get_covid19()`, `get_hpo()`, `get_orphadata()` |

For GO use `ontology="bp"`, `"cc"`, or `"mf"`. For MSigDB, use `get_msigdb("human", "H")` for human Hallmark or `get_msigdb("mouse", "MH")` for native mouse Hallmark. Use `find_sets("human", source="enrichr", show="libraries", search="ChEA")` to find Enrichr library names for `get_enrichr()`.

<span id="reopen-release"></span>

## 4. Save and reopen a release

`write_gmt()` writes the gene-set file and a JSON file with the release and identifier type. Load that release from the cache to reproduce an export.

```python
import json
from pathlib import Path

sets.write_gmt("human-wikipathways.gmt")
metadata = json.loads(Path("human-wikipathways.gmt.json").read_text(encoding="utf-8"))

saved = get_wiki("human", version=metadata["version"], offline=True)
print(saved.version)
```

Leave out `offline=True` to fetch that release on another machine. Use `list_versions("wikipathway", "human")` to see other releases. For native MSigDB, pass the recorded `snapshot_version` to the getter to reopen the exact published files.

<span id="custom-gene-sets"></span>

## 5. Read your own gene sets

Create a small example table and import it with `read_sets()`. Use `id` and `gene` as column headers, with `name` as an optional display label.

```python
from pathlib import Path

from geneset import read_sets

Path("my-sets.tsv").write_text(
    "id\tgene\tname\n"
    "interferon\tISG15\tInterferon response\n"
    "interferon\tMX1\tInterferon response\n"
    "cell_cycle\tCDK1\tCell cycle\n",
    encoding="utf-8",
)

custom = read_sets("my-sets.tsv", organism="human", id_type="SYMBOL")
print(custom.as_dict())
custom.write_gmt("my-sets.gmt")
```

```text
{'interferon': ['ISG15', 'MX1'], 'cell_cycle': ['CDK1']}
```

`read_sets()` also accepts a list of paths, a folder, a pandas DataFrame or a list of row dictionaries. Supported formats include CSV, TSV, tab-delimited TXT, GMT and compressed GMT. Install with `python -m pip install "geneset[excel]"` for Excel workbooks.
