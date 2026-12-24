# API reference

Every public function and class, generated from the docstrings, is in the [Reference](reference/index.md).

`pw.map(entities, *, mapping=None, cache=None, offline=False)` gives canonical ids, one row per input row: see
[identifiers](identifiers.md).

```python
import ptmweave as pw
```

## `pw.build(entities, sources=None, *, min_evidence=None, expand=None, min_score=None, expressed_in=None, expression_source="proteomicsdb", mapping=None, cache=None, offline=False, source_options=None, use_index=True) -> Network`

Builds a network on the entities of a table (a path to a CSV/TSV, or a DataFrame).

| argument | meaning |
|---|---|
| `sources` | connector names; default: the edge sources that are on (`omnipath`). A source that is off raises `SourceDisabled`; a non-commercial one warns (`NonCommercialWarning`). |
| `min_evidence` | `"curated"`, `"high-throughput"`, `"predicted"` or `"co-evolution"`: keep that class and every stronger one |
| `expand` | `None` or `"upstream:1"` |
| `min_score` | `{source: threshold}` on that source's own score; an edge of that source without a score is dropped. The scale is the source's [`score_kind`](format.md#what-a-score-means-score_kind) |
| `expressed_in` | tissue or cell line (name or BTO id); needs `expand` |
| `mapping` | identifier table (path or DataFrame) instead of the cached UniProt table |
| `cache` | a `Cache`, or a folder; default `PTMWEAVE_CACHE` or the user cache folder |
| `offline` | use only cached files; raise `OfflineError` when one is missing |
| `source_options` | `{source: {option: value}}`, e.g. `{"omnipath": {"licence": "academic"}}` |
| `use_index` | read sources from their index in the cache (default True; see [speed](#speed-the-index-in-the-cache)) |

## `pw.read(directory) -> Network` and `pw.check(directory) -> list[str]`

`read` reads format v1 and refuses another format or counts that disagree with the tables. `check` returns the
problems of a directory (schema, unique ids, edge ends, ids against columns); an empty list means it is valid.

## `Network`

| member | |
|---|---|
| `nodes`, `edges` | DataFrames with the format v1 columns ([format](format.md)) |
| `manifest` | dict: provenance, filters, unmapped entities, licence summary |
| `summary(print_it=True) -> str` | counts per edge type and source, unmapped entities, licences |
| `filter(edge_type=None, min_score=None, source_db=None, evidence_class=None, drop_isolated=False) -> Network` | a new network; the call is recorded in `manifest["filters"]["after_build"]` |
| `regulators(id) -> DataFrame` | the `enzyme->site` and `tf->gene` edges into one site or protein, strongest evidence class first |
| `unmapped() -> DataFrame` | the input entities not resolved, and why (`entity`, `reason`) |
| `licences() -> DataFrame` | one row per source: licence, `non_commercial`, redistribution, citation, blocking resources |
| `reported() -> DataFrame` | the input sites dbPTM reports, with references (`site`, `references`); needs dbPTM in the build |
| `cytoscape(path) -> Path` and `graph()` | `to_cytoscape(path)` and `to_networkx()` |
| `around(id, depth=1) -> Network` | a new network of the nodes at most `depth` edges from `id` and the edges between them; recorded like `filter` |
| `plot(ax=None, *, label="gene", layout="spring", seed=0, max_nodes=400, path=None, title=None)` | a matplotlib figure (extra `plot`) |
| `to_networkx() -> networkx.MultiDiGraph` | node and edge attributes are the columns |
| `to_cytoscape(path=None) -> dict` | Cytoscape.js JSON (`.cyjs`) |
| `write(directory, csv=False) -> Path` | format v1 |
| `document() -> dict` | the network as the one JSON document the schema describes |

## Identifiers: `ptmweave.ids`

`site_id(uniprot, residue, position, ptm)`, `parse_id(id)`, `ptm_name(text)`, `PTM_ALIASES`, and
`Resolver.from_table(df)` with `.protein(name)` and `.site(protein, residue, position, ptm)`. Both return
`(id, None)` or `(None, reason)`.

## Connectors: `ptmweave.connectors`

`sources()` (the entries of `sources.toml`), `module(name)`, `default_sources()`, `require_enabled(name)`. Each
connector module has `fetch(cache, **options)`, `read(cache, resolver, **options)` and `meta(cache=None, **options)`.

## Cache: `ptmweave.cache.Cache(root=None, offline=False)`

`folder(source)`, `records(source)`, `record(source, file)`, `path(source, file)`, `download(...)`, `add(...)`.
Every cached file has a record: URL, version, retrieval time, sha256, bytes and licence.

## Command line

```text
ptmweave sources [-v]
ptmweave fetch SOURCE [--cache DIR] [--proteins A,B] [-o KEY=VALUE ...]
ptmweave build ENTITIES -o DIR [--sources a,b] [--min-evidence CLASS] [--expand upstream:1]
               [--min-score SOURCE=X ...] [--expressed-in TISSUE] [--mapping FILE]
               [--option SOURCE.KEY=VALUE ...] [--csv] [--cache DIR] [--offline] [--no-index]
ptmweave show DIR | check DIR | licences DIR [--json] | clear-index [SOURCE] | cache-dir
```

## Speed: the index in the cache

Parsing a source does not depend on your entities, so ptmweave does it once. The first build that uses OmniPath or
PTMcode 2 stores the connector's whole table, parsed and resolved, as parquet in `<cache>/<source>/_index/`. The table
is sorted by `target_id` and kept in small row groups. Later builds read only the row groups that hold edges into
your entities.

The key of an index is the index format, the ptmweave version, the sha256 of every cached file of the source, the
mapping table and the source options. A new release of a source, another mapping table or other options build a new
index; nothing stale is used. The UniProt table is stored the same way, keyed by its file's sha256, and within one
Python session the last two identifier resolvers are kept in memory.

Measured on 2026-12-20 on one laptop (40 entities, OmniPath and PTMcode 2, `expand="upstream:1"`, real cache):

| | time |
|---|---|
| first build (indexes built; PTMcode parses 24 M lines) | 89 s |
| next builds, `ptmweave build` command | 1.2 s, of which ~0.65 s is importing pandas |
| next builds, `pw.build` again in the same Python session | 0.13 s |
| one site's PTMcode partners, read from the 2.8 M-row index | 11 ms |
| `ptmweave sources`, `ptmweave licences DIR` (no pandas) | < 0.1 s |

`build(..., use_index=False)` and `ptmweave build --no-index` parse the cached files every time and give the same
network. Only the manifest differs: it then lists rows outside your proteins among the rows not used. `ptmweave
clear-index [SOURCE]` removes the indexes. Like the cached files, an index is never committed or packaged.

KiNet is indexed like OmniPath, and dbPTM's site table by site id. Not indexed: the Kinase Library, which scores only the sites asked for, and ProteomicsDB, which is fetched per
protein.

## The graph index: `ptmweave.graph`

On top of the parquet index, each edge source gets a CSR graph: `<cache>/<source>/_graph/<key>/`. It holds
`edges.arrow` (uncompressed Arrow IPC, memory-mapped), the sorted node ids, and `in_indptr`, `out_indptr` and
`out_rows` (`.npy`, memory-mapped). It is built from the parquet index the first time it is needed, and its key is
the index's key plus the graph format. Every open checks the sha256 of every file against its `manifest.json`. A
mismatch is never read: the graph is rebuilt, with a warning. `build` uses the graph by default and gives the same
network. `use_graph=False` or `PTMWEAVE_GRAPH=0` reads the parquet index directly.

```python
from ptmweave import graph
g, info = graph.graph_for(cache, "ptmcode", module, resolver, mapping_fingerprint, {})
ids = g.node_ids(["P04637-S-15-phospho", "unknown"])   # -1 for unknown; g.last_unknown == 1
g.in_edges(ids)      # pyarrow Table: edges ending at these nodes (upstream)
g.out_edges(ids)     # edges starting at them (downstream); no build option uses this yet
g.in_degree(ids), g.out_degree(ids)
```

Measured numbers, and what was not measured, are in `BENCHMARKS.md`.
