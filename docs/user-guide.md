# Python User Guide

> Which Reactome pathways are over-represented among genes upregulated by dexamethasone?

Follow a human airway smooth muscle RNA-seq example from differential expression to a pathway table you can save. The experiment compared dexamethasone-treated and untreated cells from four donors. [Himes et al. (2014)](https://doi.org/10.1371/journal.pone.0099625) · [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)

## 1. Install and download the example

Run these commands in a terminal. Installation from GitHub uses Git and a C/C++ compiler and requires CPython 3.9 or newer.

```bash
python -m pip install "git+https://github.com/reedliu/python-geneset.git" "gseapy==1.1.11" pandas "scipy>=1.11"
```

Save the example TSV to your working folder, then run the Python blocks in order in a Python session or notebook. For your own experiment, use the full tested table with one row per gene, including genes that did not reach your significance threshold. [Download airway-de.tsv](https://raw.githubusercontent.com/reedliu/python-geneset/main/docs/airway-de.tsv)

| Column | Meaning |
| --- | --- |
| `gene_id` | NCBI Gene ID |
| `log2_fc` | Log₂ fold change, treated versus untreated |
| `padj` | Adjusted p-value for differential expression |

<details>
<summary>How the example table was prepared</summary>

The counts are from Bioconductor's `airway` 1.30.0. We filtered low counts with edgeR's `filterByExpr()` and used a quasi-likelihood model with donor and treatment terms. The model tested 16,860 Ensembl IDs. Mapping through `org.Hs.eg.db` 3.23.1 and excluding ambiguous or duplicated matches left 14,243 distinct NCBI Gene IDs. The table preserves the adjusted p-values from the full differential-expression test. [Bioconductor airway](https://bioconductor.org/packages/release/data/experiment/html/airway.html)

</details>

## 2. Find Reactome and check your IDs

```python
from geneset import find_sets, get_reactome

collection = find_sets("human", source="reactome")[0]
print(collection["organism"], collection["id_type"])

sets = get_reactome("human")
print(sets.version)
```

This returns `Homo sapiens` and `NCBI Gene`. Use NCBI Gene IDs in the input table. If your table contains gene symbols or Ensembl IDs, map them before running this example. [Database coverage](https://reedliu.github.io/geneset/libraries.html)

```python
import pandas as pd

de = pd.read_csv("airway-de.tsv", sep="\t", dtype={"gene_id": str})
up = set(de.loc[(de["padj"] < 0.05) & (de["log2_fc"] >= 1), "gene_id"])

gene_sets = sets.as_dict()
annotated = {gene for members in gene_sets.values() for gene in members}
background = set(de["gene_id"]) & annotated
query = up & background

print(f"Upregulated genes covered by Reactome: {len(query)}/{len(up)}")
print(f"Tested genes covered by Reactome: {len(background)}/{len(de)}")
```

In the example release, Reactome covers **300 of 525** genes with an adjusted p-value below 0.05 and log₂ fold change of at least 1. The background includes all **7,954 of 14,243** tested genes with a Reactome annotation. If the overlap is zero, check the gene ID type and the differential-expression cutoffs.

## 3. Run enrichment locally

Pass the Reactome collections as a dictionary to GSEApy. Restrict pathway members to the tested background and use integers for the matched NCBI Gene IDs. GSEApy 1.1.11 reads the query as digit strings and converts them to integers internally.

```python
import gseapy as gp
from scipy.stats import false_discovery_control

if not query:
    raise ValueError("No selected genes match Reactome. Check the gene IDs and cutoffs.")

local_sets = {
    term: [int(gene) for gene in background.intersection(members)]
    for term, members in gene_sets.items()
}

ora = gp.enrichr(
    gene_list=sorted(query),
    gene_sets=local_sets,
    background={int(gene) for gene in background},
    outdir=None,
)

results = ora.results.set_index("Term")
tested_terms = [term for term, members in local_sets.items() if members]
pvalues = results["P-value"].reindex(tested_terms, fill_value=1.0)
fdr = pd.Series(false_discovery_control(pvalues), index=pvalues.index)

results["FDR"] = fdr.reindex(results.index)
results["Pathway"] = results.index.map(sets.names)
results = results.reset_index().sort_values(["FDR", "P-value", "Term"])

columns = ["Term", "Pathway", "Overlap", "FDR"]
print(results[columns].head(3).to_string(index=False))
results[columns + ["P-value", "Genes"]].to_csv("airway-reactome-ora.tsv", sep="\t", index=False)
```

With Reactome release `2026-12-01-5a9707e2de3f` and GSEApy 1.1.11, these were the top three pathways.

| Reactome ID | Pathway | Overlap | FDR |
| --- | --- | ---: | ---: |
| R-HSA-5661231 | Metallothioneins bind metals | 4/5 | 0.02609 |
| R-HSA-71384 | Ethanol oxidation | 5/11 | 0.03832 |
| R-HSA-5660526 | Response to metal ions | 4/7 | 0.04526 |

An overlap of `4/5` means four of the five pathway genes present in the background were in the upregulated list. The TSV includes their IDs in the `Genes` column. The table lists pathways with at least one hit. The Benjamini–Hochberg correction includes all 2,709 pathways with genes in the background, assigning a p-value of 1 to each pathway with zero hits. This example uses no pathway size cutoff.

## 4. Save the release and rerun

Export your collection. The accompanying JSON file records the release and ID type.

```python
sets.write_gmt("reactome-human.gmt")
```

Load the version from the JSON file and rerun the ID check and enrichment.

```python
import json
from pathlib import Path

from geneset import get_reactome

annotation = json.loads(Path("reactome-human.gmt.json").read_text(encoding="utf-8"))
sets = get_reactome("human", version=annotation["version"], offline=True)
```

Leave out `offline=True` to download the saved release on another machine. To reproduce the printed example, use `get_reactome("human", version="2026-12-01-5a9707e2de3f")` in step 2. The default tracks new Reactome releases.

## 5. Open other published collections

```python
from geneset import find_sets, get_enrichr, get_mesh, get_msigdb

hallmarks = get_msigdb("human", "H")
print(hallmarks.version)  # Official MSigDB release
print(hallmarks.annotation.get("snapshot_version"))

mesh = get_mesh("human", "A")  # MeSH Anatomy
libraries = find_sets("human", source="enrichr", show="libraries", search="ChEA")
chea = get_enrichr("ChEA_2016")
```

For native mouse Hallmark use `get_msigdb("mouse", "MH")`. Archived ortholog projections use human categories such as `"H"` with the target organism. Missing gene IDs in archived MSigDB projections are skipped and counted in `annotation["unmapped_rows"]` when present.

MeSH defaults to the current gene2pubmed collection for human, mouse and rat. Use `find_sets(source="mesh")` to see which methods are available for other organisms. Enrichr library results include an `archive` flag. Check the gene identifiers for your chosen Enrichr library before matching your input.

Use `list_versions("msigdb", "human", "H")`, `list_versions("mesh", "human", "A")`, or `list_versions("enrichr", library="ChEA_2016")` for release IDs. For an exact rerun of a native MSigDB collection, use its `snapshot_version` as the getter's `version`.

## 6. Bring your own gene sets

Each row of a table represents one gene in one set. Store IDs with leading zeros as text.

| id | gene | name |
| --- | --- | --- |
| interferon | ISG15 | Interferon response |
| interferon | MX1 | Interferon response |
| cell_cycle | CDK1 | Cell cycle |

```python
from geneset import read_sets

custom = read_sets(["my-signatures.tsv", "pathways.gmt"], organism="human", id_type="SYMBOL")
print(custom.as_dict())
custom.write_gmt("combined.gmt")
```

Use `read_sets("my-folder")` to read supported files at the top level of a folder. Repeated set IDs from different files get a filename prefix. A pandas DataFrame or a list of row dictionaries also works. Install the Excel extra for `.xlsx` and `.xls`. Use `sheet="Signatures"` to choose a worksheet by name or `sheet=2` for the second worksheet.

```bash
python -m pip install "geneset[excel] @ git+https://github.com/reedliu/python-geneset.git"
```
