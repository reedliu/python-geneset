# geneset for Python

<img src="https://raw.githubusercontent.com/reedliu/python-geneset/main/docs/python-geneset-hex.svg" width="120" align="right" alt="Python-geneset hex logo" />

[![PyPI](https://img.shields.io/pypi/v/geneset?logo=pypi&logoColor=white&cacheSeconds=300)](https://pypi.org/project/geneset/)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-3776AB?logo=python&logoColor=white)](#quick-start)
[![Python User Guide](https://img.shields.io/badge/docs-Python_User_Guide-506176)](https://github.com/reedliu/python-geneset/blob/main/docs/user-guide.md)

Find gene sets by species, inspect pathway members, and save the annotation release you used. The Python package covers 19 published databases and also reads your own collections. [Python User Guide](https://github.com/reedliu/python-geneset/blob/main/docs/user-guide.md)

## Quick start

```bash
python -m pip install --upgrade geneset
```

```python
from geneset import find_sets, get_wiki

print(find_sets("human", source="wikipathway"))
sets = get_wiki("human")
print(sets.names["WP466"], sets.as_dict()["WP466"][:3])
print(sets.annotation["id_type"], sets.version)
```

| Goal | Python interface |
| --- | --- |
| Find species, categories or Enrichr libraries | `find_sets()` |
| Read a published collection | `get_go()`, `get_kegg()`, `get_wiki()`, `get_reactome()` and other database getters |
| Import custom gene sets | `read_sets()` |
| Save sets with release metadata | `sets.write_gmt()` |
| Reopen a specific release | `list_versions()` and the getter's `version` argument |
