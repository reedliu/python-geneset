# Python User Guide

> Which Reactome pathways are over-represented among genes upregulated by dexamethasone?

Follow a human airway smooth muscle RNA-seq example from differential expression to a pathway table you can save. The experiment compared dexamethasone-treated and untreated cells from four donors. [Himes et al. (2014)](https://doi.org/10.1371/journal.pone.0099625) · [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)

## 1. Install and download the example

Use CPython 3.9 or newer and a C/C++ compiler.

```bash
python -m pip install "git+https://github.com/reedliu/python-geneset.git" gseapy pandas
curl -fsSLO https://raw.githubusercontent.com/reedliu/python-geneset/main/docs/airway-de.tsv
```

The example has three columns. For your own experiment, use the full tested table with one row per gene, including genes that did not reach your significance threshold. [Download the example TSV](airway-de.tsv)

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

This returns `Homo sapiens` and `NCBI Gene`. Match the input and background to this ID type before running enrichment. [Database coverage](https://reedliu.github.io/geneset/libraries.html)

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

Reactome covers **300 of 525** selected upregulated genes. The background is the **7,954 of 14,243** tested genes in the table that have a Reactome annotation.

## 3. Run enrichment locally

Pass the Reactome collections as a dictionary to GSEApy. Restrict pathway members to the tested background and use integers for the matched NCBI Gene IDs. GSEApy converts an all-numeric query to integers internally.

```python
import gseapy as gp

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

results = ora.results.sort_values(["Adjusted P-value", "P-value", "Term"]).copy()
results["Pathway"] = results["Term"].map(sets.names)

columns = ["Term", "Pathway", "Overlap", "Adjusted P-value"]
print(results[columns].head(3).to_string(index=False))
results[columns + ["P-value", "Genes"]].to_csv("airway-reactome-ora.tsv", sep="\t", index=False)
```

With Reactome release `2026-12-01-5a9707e2de3f` and GSEApy 1.1.11, these were the top three pathways.

| Reactome ID | Pathway | Overlap | Adjusted p-value |
| --- | --- | ---: | ---: |
| R-HSA-5661231 | Metallothioneins bind metals | 4/5 | 0.00946 |
| R-HSA-71384 | Ethanol oxidation | 5/11 | 0.01389 |
| R-HSA-5660526 | Response to metal ions | 4/7 | 0.01640 |

An overlap of `4/5` means four of the five pathway genes present in the background were in the upregulated list. The TSV includes their IDs in the `Genes` column. In this run GSEApy adjusted p-values across the 982 pathways with at least one hit.

## 4. Save the release and rerun

Export your collection. The accompanying JSON file records the release and ID type.

```python
sets.write_gmt("reactome-human.gmt")
```

Load the version from the JSON file and rerun the ID check and enrichment.

```python
import json
from pathlib import Path

annotation = json.loads(Path("reactome-human.gmt.json").read_text(encoding="utf-8"))
sets = get_reactome("human", version=annotation["version"], offline=True)
```

Leave out `offline=True` to download this release on another machine. Use `list_versions("reactome", "human")` to find other releases.
