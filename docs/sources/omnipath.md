# OmniPath

**Status: on (default), filtered to commercially usable evidence.** OmniPath is a default edge source. By default
(`licence="commercial"`) ptmweave keeps only the evidence of resources whose licence allows commercial use.
`licence="academic"` is opt-in: it keeps every resource, including those with non-commercial terms, and the build then
warns (`NonCommercialWarning`) and marks the manifest's licence summary `non_commercial: true`.

| | |
|---|---|
| Homepage | <https://omnipathdb.org/> |
| Kind | edges (`enzyme->site`, `tf->gene`, `protein-protein`) |
| Licence | none of its own: per original resource |
| Terms read at | <https://omnipathdb.org/> (FAQ), <https://omnipathdb.org/info> and <https://omnipathdb.org/resources?format=json>, on 2026-12-20 |
| Version | the server version from <https://omnipathdb.org/about> (on 2026-12-20: "omnipath-server 0.1.5") |
| Citation | Türei D et al. (2021) Integrated intra- and intercellular signaling knowledge for multicellular omics analysis. Mol Syst Biol 17:e9923. doi:10.15252/msb.20209923 |

## What it gives

Three human (`organisms=9606`) datasets of the OmniPath web service, each one edge type:

| Dataset (option `datasets`) | Query | Edge type |
|---|---|---|
| `enzsub` | `/enzsub` | `enzyme->site`: an enzyme (kinase, phosphatase, ...) to a modified site of its substrate |
| `collectri` | `/interactions?datasets=collectri` | `tf->gene`: a transcription factor to its target gene (CollecTRI) |
| `omnipath` | `/interactions?datasets=omnipath`, rows of `type` `post_translational` only | `protein-protein`: directed or undirected signalling interactions |

Default: all three (`datasets=["enzsub", "collectri", "omnipath"]`).

## Licence

The OmniPath FAQ (<https://omnipathdb.org/>) says: "The data redistributed by the OmniPath web service doesn't have a
license, each original resource carries over its license." The licence of every resource is machine-readable at
<https://omnipathdb.org/resources?format=json>: a dictionary from resource name to an entry whose `license` has
`name`, `full_name`, `purpose` (`commercial`, `academic`, `non_profit`, `nonprofit`, `composite`), `attrib`, `sharing`
(`free`, `alike`, `noderiv`, `composite`) and `url`. Derived resources have their own keys (for example
`PhosphoSite_MIMP`, `TRRUST_CollecTRI`), and the umbrella `CollecTRI` is `composite` ("Constituting databases carry their
own licenses"). On 2026-12-20 the table had 228 entries: 167 `commercial`, 53 `academic`, 5 `non_profit`/`nonprofit`,
3 `composite`.

The web service accepts a `license` query parameter, but on 2026-12-20 it did not filter: the same enzyme-substrate rows
came back for `academic`, `commercial` and `ignore`. ptmweave does not send it, and filters every row itself against
the resources table it caches.

How ptmweave reads a resource's `purpose`:

- `commercial`: allows commercial use;
- `academic`, `non_profit`, `nonprofit`: non-commercial;
- `composite`, a missing entry, or a resource name not in the table: not confirmed.

Option `licence`:

- `"commercial"` (default): a row is kept only if at least one of its resources has purpose `commercial`; only those
  resources stay in the row (its resources, references, licence and score). Rows without such a resource are not used
  and counted (`rows_not_used` in the manifest).
- `"academic"` (opt-in): all rows, with all their resources. Resources whose licence is composite or not confirmed are
  kept and listed in `df.attrs["unconfirmed_resources"]` of `read`'s result. The source's manifest entry then says
  `non_commercial: true`.

Each edge's `licence` is the sorted set of licence names of its kept resources, joined by `; ` (a resource not in the
table appears as `<name>: licence not confirmed`). `read` also sets `df.attrs["licence_flags"]`:

- `non_commercial`: any kept resource is non-commercial or not confirmed;
- `no_redistribution`: any kept resource has `sharing` `noderiv`, `composite` or unknown.

The build copies these flags into the manifest's licence summary.

### Resources that do not allow redistribution

`sources.omnipath.no_redistribution_resources` in the manifest names each resource behind the `no_redistribution` flag,
with its `sharing` value and the number of the network's edges it supports:

```json
"no_redistribution_resources": {"DIP": {"sharing": "noderiv", "edges": 9}}
```

`ptmweave licences <dir>` and `net.summary()` print the same. To build without them:

```bash
ptmweave build entities.csv --sources omnipath --option omnipath.exclude_no_redistribution=true -o network/
```

```python
pw.build(entities, sources=["omnipath"], source_options={"omnipath": {"exclude_no_redistribution": True}})
```

Their evidence is left out: resource names, PMIDs, scores and signs come from the remaining resources, and an edge with
no other resource is dropped and counted. `sources.omnipath.excluded_resources` records what was excluded. This removes
only what stands in the way of redistribution as OmniPath records it; attribution and share-alike terms still apply, and
`academic` mode stays non-commercial. On 2026-12-22, with files downloaded on 2026-12-20 and the default mode, the one
such resource used was DIP (`noderiv`); in a 40-entity test build it supported 9 of 1,728 edges and excluding it lost no
edge. Recording a licence is not legal advice; check each
resource's terms before relying on them.

### The resources behind each edge

`source_db` is `omnipath` for every OmniPath edge. To apply a rule per resource (for example, which resources may enter
a published model), build with `edge_resources=True` (`--edge-resources`): `net.edge_resources` lists the OmniPath
resources behind each edge, after the licence mode and the exclusions above. It is written beside the network as
`edge_resources.parquet` (see [format](../format.md#optional-edge_resourcesparquet)).

### An evidence threshold: `min_curated_resources`

There is no threshold by default. `min_curated_resources=N` keeps an edge only if at least N of its resources are
primary and curated:

- **primary:** the name has no `_`. This is the OmniPath Python client's own rule for `n_primary_sources` (version
  1.0.12, `omnipath/_core/requests/_utils.py`). It leaves out derived resources such as `SIGNOR_ProtMapper` or
  `ExTRI_CollecTRI`.
- **curated:** the resource's `evidence_class` is curated, so MIMP (a prediction) and PhosphoNetworks
  (high-throughput) do not count. The client's `n_primary_sources` counts MIMP; this option does not.

It counts the resources kept after the licence mode and the exclusions, and it applies to every OmniPath dataset of
the build (enzyme-substrate, CollecTRI and the interaction layer), so it can also remove `tf->gene` edges.

```bash
ptmweave build entities.csv --sources omnipath --tf-sites --option omnipath.min_curated_resources=2 -o network/
```

Measured on the human `enzsub` table downloaded 2026-12-24, phosphorylation rows on CollecTRI TFs: 8,249 rows on
3,006 TF sites with no threshold; `n_sources >= 2` 5,729 rows on 2,142 sites; `n_primary_sources >= 2` (client's rule)
3,180 rows on 1,742 sites; the same without MIMP and PhosphoNetworks 2,982 rows on 1,674 sites; at least two references
2,547 rows on 1,202 sites. These are counts of raw rows before ptmweave maps them.

## How it is fetched

`ptmweave fetch omnipath` (or `omnipath.fetch(cache, datasets=...)`) downloads, with `requests`, into the cache folder
`omnipath/` (files kept as served, TSV with a header line):

| File | URL | Parameters |
|---|---|---|
| `about.txt` | `https://omnipathdb.org/about` | none; the server version is read from it |
| `resources.json` | `https://omnipathdb.org/resources` | `format=json` |
| `enzsub.tsv` | `https://omnipathdb.org/enzsub` | `genesymbols=yes`, `organisms=9606`, `fields=sources,references,curation_effort` |
| `collectri.tsv` | `https://omnipathdb.org/interactions` | `datasets=collectri`, `genesymbols=yes`, `organisms=9606`, `fields=sources,references,curation_effort,type` |
| `omnipath.tsv` | `https://omnipathdb.org/interactions` | `datasets=omnipath`, the same other parameters |

Each file is recorded with its URL, the server version, the retrieval time, sha256 and the licence statement. On
2026-12-20 the human enzyme-substrate table had about 41,500 rows.

Columns (checked against the live headers on 2026-12-20):

- `enzsub`: `enzyme enzyme_genesymbol substrate substrate_genesymbol residue_type residue_offset modification sources
  references curation_effort`;
- interactions: `source target source_genesymbol target_genesymbol is_directed is_stimulation is_inhibition
  consensus_direction consensus_stimulation consensus_inhibition sources references type curation_effort`, flags as
  `True`/`False`.

`sources` is a `;`-separated list of resource names, `references` a `;`-separated list of `Resource:PMID`.

## How rows map to format v1

| Column | From |
|---|---|
| `source_id` | `enzyme` / `source` (a UniProt accession, checked against the mapping table) |
| `target_id` | `enzsub`: the site `substrate-residue_type-residue_offset-ptm`, checked against the canonical sequence; otherwise `target` |
| `edge_type` | by dataset (table above) |
| `sign` | `enzsub`: `-1` for a modification that removes the mark (`de...`, e.g. dephosphorylation; the site's PTM is the mark itself, `phospho`), else `+1`. Interactions: `+1` if `is_stimulation` and not `is_inhibition`, `-1` if `is_inhibition` and not `is_stimulation`, else `0` |
| `score` | the number of distinct (resource, PMID) pairs in `references` among the kept resources: OmniPath's curation effort, recomputed on the evidence ptmweave keeps. It can be `0` (a kept resource without references, e.g. a prediction) |
| `evidence_class` | the strongest class among the kept resources (curated > high-throughput > predicted), see below |
| `reference` | `PMID:<n>` for each PMID of a kept resource, deduplicated, `;`-joined; empty if none |
| `source_db`, `db_version` | `omnipath`, the server version recorded with the file |
| `licence` | see above |

`read` also returns `resources` (the kept resource names), `source_gene` and `target_gene` (OmniPath's gene symbols,
used as labels).

Evidence class: ptmweave's own classification, not OmniPath's (the `/info` page lists both resources below with
category "Undefined"):

- `MIMP` and resources ending in `_MIMP` (MIMP's predictions on other resources' sites): **predicted** (MIMP, "Mutations
  IMpact on Phosphorylation", predicts kinase-substrate relations from kinase specificity);
- `PhosphoNetworks`: **high-throughput** (a protein-microarray screen);
- every other resource: **curated**.

**Complexes.** OmniPath writes a complex as `COMPLEX:` plus its members' accessions joined by `_` (e.g. AP-1 as a TF in
CollecTRI, `COMPLEX:<FOS>_<JUN>`; on 2026-12-20 about 22,800 of 64,500 CollecTRI rows and 51,300 of 86,200
`omnipath`-dataset rows had a complex as source). With option `complexes="members"` (default) a complex end becomes one
edge per member protein, with the row's sign, evidence and references; a member does not get an edge to itself
through its own complex. A complex is used only if every member maps; otherwise the row is counted as not used. A
complex as the substrate of an `enzsub` row is not used (a site belongs to one protein). The manifest records
`sources.omnipath.complexes`: rows expanded, edges from complexes, and edges that come *only* from complexes. Format
v1 has no column marking an edge as complex-derived, so those counts are the record. `complexes="drop"` leaves such
rows out (counted).

Rows giving the same (source, target, edge type) are merged into one edge: resources and references are united, the
score recomputed, and the sign kept if all rows agree, else `0`.

Rows not used, counted by reason (`df.attrs["dropped"]`, the manifest's `rows_not_used`): no resource allowing
commercial use (default mode), a complex with a member that does not map (or any complex with `complexes="drop"`), a non-protein id (e.g. `CHEBI:`), an accession not in the
mapping table, a site whose residue does not match the canonical sequence or lies beyond it, an unknown modification,
and `omnipath` rows whose `type` is not `post_translational`.

## Known limits

- The licence filter is only as good as the resources table: a resource that is in `sources` but not in the table is
  treated as not confirmed (dropped by default).
- In the default mode a composite resource such as `CollecTRI` is not kept, so its references are left out; many
  CollecTRI edges are kept only through their commercially licensed constituent resources, and some are dropped.
- An edge from a complex member means "this protein is part of a complex reported to regulate the target", not
  that the member alone does; check `complexes` in the manifest, or build with `complexes="drop"` to compare.
- The score counts references, not their quality; it is comparable only within OmniPath.
- `sites` and `proteins` are not used to restrict the download: the whole human datasets are fetched and filtered locally.
- The evidence classes for MIMP and PhosphoNetworks are ptmweave's decision; all other resources are taken as curated,
  including text-mining resources that OmniPath imports.

## What was not run

The tests (`tests/test_omnipath.py`) use small invented fixtures under `tests/fixtures/omnipath/` that copy only the file
formats (column names, separators, the JSON structure); every resource name, licence, identifier and PMID in them is
made up. They say nothing about the real data. The live test (`uv run pytest -m live tests/test_omnipath.py`) fetches
the real service and was not run when this page was written. The headers, the `license` parameter's behaviour, the
`type` value `post_translational` and the server version were checked with small `curl` requests on 2026-12-20.
