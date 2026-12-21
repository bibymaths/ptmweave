# Reference

Generated from the docstrings in `src/ptmweave/`. For a guided tour with examples and measured speeds, see
[API](../api.md).

The top-level package exports `build`, `map`, `Network`, `read`, `check`, `FORMAT` and `__version__` (imported on first
use):

```python
import ptmweave as pw
net = pw.build("entities.csv", sources=["omnipath"], expand="upstream:1")
```

| module | what it holds |
|---|---|
| [`ptmweave.build`](build.md) | `build`: subgraph, expansion, filters, manifest |
| [`ptmweave.network`](network.md) | `Network`, reading and checking format v1 |
| [`ptmweave.ids`](ids.md) | canonical identifiers and the resolver |
| [`ptmweave.idmap`](idmap.md) | `map`: canonical ids, one row per input row |
| [`ptmweave.cache`](cache.md) | downloads and provenance |
| [`ptmweave.index`](index_module.md) | the parquet index per source |
| [`ptmweave.graph`](graph.md) | the CSR graph index per edge source |
| [`ptmweave.plot`](plot.md) | plots and Cytoscape export |
| [`ptmweave.connectors`](connectors.md) | one module per source |
