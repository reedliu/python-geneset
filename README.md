# geneset for Python

Find gene sets by species and use the same published GO, KEGG and WikiPathways releases as geneset for R. The package reads the published FST snapshots with a bundled native reader and verifies their SHA-256 checksums before caching them. [R package](https://github.com/reedliu/geneset) · [User guide](https://reedliu.github.io/geneset/)

## Install

Use CPython 3.9 or newer. Installation from GitHub builds the reader with your system C and C++ compiler.

```bash
python -m pip install "git+https://github.com/reedliu/python-geneset.git"
```

## Find and open a gene set

```python
from geneset import find_sets, get_wiki

for collection in find_sets("human", source="wikipathway"):
    print(collection["organism"], collection["version"], collection["id_type"])

sets = get_wiki("human")
print(sets.names["WP466"])    # DNA replication
print(sets.as_dict()["WP466"][:3])
print(sets.version)
```

The getters select the latest published snapshot by default. `sets.members` contains `(set_id, gene_id)` pairs. Gene IDs are strings so leading zeros are preserved. Check `sets.annotation["id_type"]` before matching genes to your experiment.

```python
from geneset import get_go, get_kegg

go = get_go("human", ontology="bp")
ko = get_kegg("mouse", category="ko")
```

KEGG downloads use the published snapshots. Refer to the terms and citations in the returned annotation when using those data. [KEGG data notice](https://github.com/reedliu/geneset/blob/master/inst/KEGG-NOTICE)

## Use the sets in GSEApy

Pass `sets.as_dict()` as the `gene_sets` argument to GSEApy, or save a GMT file. The GMT export also saves a JSON sidecar with the source, organism, gene ID type and release.

```python
sets.write_gmt("human-wikipathways.gmt")
```

To rerun an analysis with the same release, pass its ID as `version`. Use `offline=True` to open a copy already downloaded and verified in your cache.

```python
previous = get_wiki("human", version=sets.version, offline=True)
```
