# geneset for Python

<img src="https://raw.githubusercontent.com/reedliu/python-geneset/main/docs/python-geneset-hex.svg" width="120" align="right" alt="Python-geneset hex logo" />

[![PyPI](https://img.shields.io/pypi/v/geneset?logo=pypi&logoColor=white&cacheSeconds=300)](https://pypi.org/project/geneset/)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-3776AB?logo=python&logoColor=white)](#quick-start)
[![GSEApy workflow](https://img.shields.io/badge/GSEApy-workflow-2B7A78)](docs/user-guide.md#3-run-enrichment-locally)
[![Python User Guide](https://img.shields.io/badge/docs-Python_User_Guide-506176)](docs/user-guide.md)

Find gene sets for your species and use them in Python enrichment workflows. Python and R read the same published data releases, so you can use the same collections in GSEApy and Genekitr. [Python User Guide](docs/user-guide.md) · [R package](https://github.com/reedliu/geneset) · [Database coverage](https://reedliu.github.io/geneset/libraries.html)

## Quick start

Use CPython 3.9 or newer. Prebuilt wheels cover CPython 3.10–3.14 on Linux x86-64, Intel and Apple Silicon Macs, and Windows x86-64. Installing from source requires a C/C++ compiler.

```bash
python -m pip install --upgrade geneset
```

```python
from geneset import find_sets, get_reactome

find_sets("human", source="reactome")

sets = get_reactome("human")
print(sets.version)
print(sets.annotation["id_type"])  # NCBI Gene
print(list(sets.names.items())[:3])
```

The getters open the latest published snapshot by default. Each result contains `members` as `(set_id, gene_id)` pairs, `names` as a mapping from set ID to label, and `annotation` with release information. Gene IDs are strings. Match your input and background to `annotation["id_type"]`.

## Choose a database

| Collections | Functions |
| --- | --- |
| Ontologies and pathways | `get_go()`, `get_kegg()`, `get_wiki()`, `get_reactome()`, `get_mesh()`
| Signature collections | `get_msigdb()`, `get_enrichr()` |
| Protein families, complexes, reactions and interaction clusters | `get_interpro()`, `get_complex_portal()`, `get_rhea()`, `get_string()` |
| Anatomy and subcellular localization | `get_bgee()`, `get_hpa()` |
| Diseases, phenotypes and clinical signatures | `get_do()`, `get_disgenet()`, `get_ncg()`, `get_covid19()`, `get_hpo()`, `get_orphadata()` |

Use `find_sets()` to check supported species and categories. For GO, choose `ontology="bp"`, `"cc"`, or `"mf"`. For KEGG, choose a category such as `"pathway"`, `"ko"`, or `"brite"`. NCG supports `edition="v7"` and `"v6"` and returns membership with an empty `names` dictionary. DisGeNET and NCG currently use archived collections. The original archive date is in `sets.annotation["upstream"]`. Complex Portal includes complex and evidence-code pairs in `sets.evidence`.

## Open a signature library

```python
from geneset import find_sets, get_enrichr, get_mesh, get_msigdb

hallmarks = get_msigdb("human", "H")
mesh = get_mesh("human", "A")
libraries = find_sets("human", source="enrichr", show="libraries", search="ChEA")
chea = get_enrichr("ChEA_2016")
```

## Import your own gene sets

```python
from geneset import read_sets

sets = read_sets(["pathways.gmt", "signatures.tsv"], organism="human", id_type="SYMBOL")
sets.write_gmt("my-gene-sets.gmt")
```

For a table, use the columns `id` and `gene`, with `name` as an optional label. Import a single file, several files, or a folder. CSV, TSV, tab-delimited TXT, GMT, and compressed GMT work with the base package. Install the `excel` extra for `.xlsx` and `.xls`. [More examples](docs/user-guide.md#6-bring-your-own-gene-sets)

## Use the sets in GSEApy

For local ORA with numeric NCBI Gene IDs, follow the guide to align ID types across the query, pathways and background. You can also export a GMT file with a JSON sidecar that records the release, organism and gene ID type. [GSEApy example](docs/user-guide.md#3-run-enrichment-locally)

```python
sets.write_gmt("human-reactome.gmt")
```

## Reproduce an analysis

Use `list_versions()` to look up releases for a collection. Each row includes the release ID, whether it is the default, and the available official, download and publication dates. Use `offline=True` to reopen a downloaded, checksum-verified snapshot from the local cache.

```python
from geneset import get_kegg, list_versions

releases = list_versions("kegg", "mouse", category="ko")
sets = get_kegg("mouse", category="ko", version=releases[0]["version"])
previous = get_kegg("mouse", category="ko", version=sets.version, offline=True)
```
