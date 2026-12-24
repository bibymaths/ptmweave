# Network format (`ptmweave-network/1`, and `/2` with context)

A network is a directory of three files:

| file | content |
|---|---|
| `nodes.parquet` | one row per protein or site |
| `edges.parquet` | one row per edge and source |
| `manifest.json` | format, provenance, filters, unmapped entities, licence summary |

`write(csv=True)` also writes `nodes.csv` and `edges.csv`, for readers without pyarrow. `ptmweave.read` uses the parquet
files, or the CSV ones when there is no parquet.

The JSON Schema is [`schema/network-v1.schema.json`](https://github.com/bibymaths/ptmweave/blob/main/schema/network-v1.schema.json).
It describes the manifest and the rows of both tables as one JSON document `{"manifest", "nodes", "edges"}`.
`ptmweave check <dir>` validates against it. It also checks what a schema cannot: that ids are unique, that every
edge end is a node, that each id agrees with its columns, and that the manifest counts match the tables.

## nodes

| column | type | meaning |
|---|---|---|
| `id` | string | canonical id: the UniProt accession (`P04637`) or `UNIPROT-RESIDUE-POSITION-PTM` (`P04637-S-15-phospho`) |
| `kind` | `protein` \| `site` | |
| `uniprot` | string | the accession (of the site's protein, for a site) |
| `gene` | string, null | primary gene symbol, where known |
| `residue` | one letter, null | sites only |
| `position` | integer ≥ 1, null | sites only; on the canonical UniProt sequence |
| `ptm` | string, null | sites only; see [identifiers](identifiers.md) |
| `in_input` | bool | the entity is in the user's input table |

## edges

| column | type | meaning |
|---|---|---|
| `source_id`, `target_id` | string | node ids |
| `edge_type` | `enzyme->site` \| `tf->gene` \| `ptm<->ptm` \| `protein-protein` | |
| `sign` | -1, 0, +1 | +1 activates or adds the mark; -1 inhibits or removes it (a phosphatase); 0 unknown or unsigned |
| `score` | float, null | the source's own score, on that source's scale (see each source's page) |
| `evidence_class` | `curated` \| `high-throughput` \| `predicted` \| `co-evolution` | |
| `source_db` | string | connector name |
| `db_version` | string, null | the source's version, release or file date |
| `reference` | string, null | `PMID:n` or `doi:...`, `;`-separated, where the source gives them |
| `licence` | string | the licence(s) of this edge's data |

The same pair of nodes can have several edges: one per source and edge type. `ptm<->ptm` and `protein-protein` edges are
stored once, in one direction.

## manifest.json

```json
{
  "format": "ptmweave-network/1",
  "ptmweave_version": "0.1.0",
  "created": "2026-12-20T10:00:00+00:00",
  "input": {"file": "sites.csv", "sha256": "…", "rows": 120},
  "sources": {
    "omnipath": {"title": "OmniPath", "status": "on", "version": "…", "licence": "…", "licence_url": "…",
                 "non_commercial": false, "redistribution": "per-resource", "no_redistribution": false,
                 "files": [{"file": "enzsub.tsv", "url": "…", "version": "…", "retrieved": "…", "sha256": "…", "licence": "…"}],
                 "options": {"licence": "commercial"}, "rows_not_used": {"…reason…": 12}, "citation": "…"}
  },
  "filters": {"sources": ["omnipath"], "min_evidence": "curated", "evidence_classes_kept": ["curated"],
              "min_score": {}, "expand": "upstream:1", "expressed_in": null},
  "unmapped": [{"entity": "NOPE1", "reason": "not found in the mapping table"}],
  "licences": {"licences": ["CC BY 4.0", "…"], "non_commercial": false, "no_redistribution": false, "notes": ["…"]},
  "counts": {"nodes": 140, "edges": 310}
}
```

The values above are placeholders. The fields:

- **`sources`**: every source used, including the identifier mapping (UniProt) and an expression source. Each source
  has its terms (from `sources.toml`, with the date they were read) and every cached file it was built from.
- **`filters`**: what the build applied. `after_build` lists later calls to `Network.filter`.
- **`unmapped`**: every input row that was not used, with the reason. Nothing is dropped silently.
- **`licences`**:
  - the distinct licences of the edges, plus those of the sources used without contributing rows;
  - `non_commercial`: some data may not be used commercially;
  - `no_redistribution`: some data may not be redistributed, or their terms are unknown.

## Optional: `edge_resources.parquet`

Only a network built with `build(..., edge_resources=True)` (`ptmweave build --edge-resources`) has it. It names the
resources behind each edge, one row per edge and resource:

| column | meaning |
|---|---|
| `source_id`, `target_id`, `edge_type`, `source_db` | the edge, as in `edges` |
| `resource` | one resource behind it, as the source names it (OmniPath: `SIGNOR`, `PhosphoSite`, ...) |

The manifest then has `edge_resources`: `{"file": "edge_resources.parquet", "option": "edge_resources=True",
"rows": ..., "columns": [...], "sources": [...], "sha256": ...}` (and `csv_sha256` when `edge_resources.csv` is
written too), so a copied network shows whether the file belongs to it. The edges, and their `source_db`, are the
same with or without the file, so a reader that does not know it can ignore it and reads the same network. This keeps
format 1: the file is optional and the manifest key is new and optional.

`ptmweave check` reports a file that the manifest does not name, a file whose sha256 differs from the manifest's, a row
that is there twice, and a row whose edge is not in the network. A network written without the file into a directory
that had one removes it.

A manifest that names `edge_resources` without the file beside it (for example a copy of only `manifest.json`, nodes
and edges) is an error for `ptmweave read` and `ptmweave check`: the folder is no longer the network its manifest
describes. Copy the file with the network, or drop the manifest's `edge_resources` key together with it.

## What a score means: `score_kind`

Scores of different sources are not comparable. Each source entry of the manifest says what its own score is, in two
optional keys (the format stays 1; networks written by 0.1.0 lack them):

| source | `score_kind` | `score_range` | the score |
|---|---|---|---|
| `omnipath` | `count` | `[0, null]` | distinct (resource, PMID) pairs among the kept resources |
| `kinase_library` | `percentile` | `[0, 100]` | percentile of the motif score |
| `ptmcode`, `kinet`, `dbptm`, `proteomicsdb`, `uniprot` | `none` | `null` | no edge score |

The vocabulary is `count`, `percentile`, `probability`, `confidence` and `none`. In `score_range`, `null` means
unbounded on that side. A `min_score` on a source with `score_kind = "none"` drops all its edges.

## Example network

[`tests/fixtures/example_network/`](https://github.com/bibymaths/ptmweave/tree/main/tests/fixtures/example_network)
is a small **invented** network for tests in other repositories: proteins, phospho sites, `enzyme->site` edges with
both signs, `tf->gene`, `protein-protein`, `ptm<->ptm`, an unmapped entity and a non-commercial licence entry. Copy the
folder. It changes only when the format changes.

## Versioning

`read()` and `check` reject unknown node or edge columns in both parquet and CSV tables; extra columns are not silently discarded.

The major version is in `format`. A reader refuses a format it does not know. Adding optional manifest keys keeps the
format at 1. Changing or removing a column needs a new format.

## Format 2 (`ptmweave-network/2`): format 1 plus ptmlink's context

**Every build writes format 1, except a build with `context=`.** Format 2 is format 1 with five more edge columns and
one more manifest key. Nothing in format 1 changes. The schema is
[`schema/network-v2.schema.json`](https://github.com/bibymaths/ptmweave/blob/main/schema/network-v2.schema.json).

| column | type | meaning (ptmlink's, computed by ptmlink) |
|---|---|---|
| `context_omnipath` | number or null, 0 to 1 | random walk with restart from the kinase to the site's protein, on the whole OmniPath protein-protein layer |
| `context_omnipath_dc` | number or null, >= 0 | the same divided by the walk's stationary probability at that protein (degree correction) |
| `context_string` | number or null, 0 to 1 | as `context_omnipath`, on the STRING network given |
| `context_string_dc` | number or null, >= 0 | as `context_omnipath_dc`, on STRING |
| `gate` | boolean or null | whether the kinase is in the expression list given |

All five columns are present on every edge. They are null on the edges of other sources, for a network not given, and
(`gate`) without an expression list. Only `kinase_library` edges get values. The manifest's `context` block records
how they were made:

- `rwr`: the walk parameters, as given. ptmlink has no defaults, and ptmweave has none either.
- `networks`: ptmlink's record of each network: its files with sha256 (names only, no local paths), the graph it built
  (rows read, edges, nodes, isolated nodes, what was merged or skipped), and STRING's credit and changes.
- `omnipath_layer`: the licence mode and the number of rows of the OmniPath layer. It is the whole layer, not the built
  subgraph, because a random walk is not local.
- `expressed`: the expression list's name and sha256, and ptmlink's gate counts, or null.
- `ptmlink_version`, `source` (`kinase_library`) and `columns`.

The context networks' licences are merged into `licences`: every OmniPath resource of the layer ("(used for
context)"), and STRING (CC BY 4.0: credit STRING and indicate changes) when it is used.

```python
net = pw.build(entities, sources=["omnipath", "kinase_library"], expand="upstream:1",
               context={"rwr": {"restart": R, "tol": TOL, "max_iter": N}, "omnipath": True})
net.format            # "ptmweave-network/2"
```

```bash
ptmweave build entities.csv --sources omnipath,kinase_library --expand upstream:1 \
  --context-rwr R,TOL,N --context-omnipath -o network/
```

STRING: `string={"links": ..., "aliases": ..., "threshold": ...}` (`--context-string-links`, `-aliases`,
`-threshold`), STRING's own files, which ptmweave does not download. Expression gate: `expressed=FILE`
(`--context-expressed`), one column `uniprot`, the proteins detected in the study, never the proteins of the sites.

**Reading.** `ptmweave read` and `check` accept both formats, strictly. Format 1 refuses the context columns. Format 2
needs all five and the `context` block, and refuses any other column. A tool that reads only format 1 refuses format 2
(phoskintime does); to give it a format 1 network, build without `context`.
