# Changelog
All notable changes are listed here, newest first.

## [Unreleased]

## [0.5.0] - 2026-12-24

### Added
- `ptmweave map --isoforms window` (`pw.map(..., isoforms="window")`, opt-in, #12): a site on a numbered isoform
  (`ACC-1` included) gets the canonical id when its 15-residue window occurs exactly once in the canonical sequence,
  with the new status `mapped_from_isoform` and two more columns, `source_accession` and `source_position`. Usable ids
  stay unique: a canonical row keeps its id, and isoform rows that share an id with no canonical row are none mapped
  (owner's decision, 2026-12-24). With this option an optional `peptide` input column requires every peptide to occur
  in the canonical sequence. **Without the option the output is unchanged**; `build` does not use it.
- New source `uniprot_isoforms` (UniProt REST, `includeIsoform=true`; CC BY 4.0, read 2026-12-24), read only by that
  option.

## [0.4.0] - 2026-12-24

### Changed
- **Breaking:** `build` rejects unknown entity columns, unknown connector options and `source_options` for sources
  not in the build. `fetch` also rejects unknown connector options. Previously these were silently ignored; errors
  now name the misspelt field and list the known fields or options.
- `read` and `check` reject extra node or edge columns instead of silently dropping them. Format 1 itself is unchanged.
### Added
- `build(..., tf_sites=True)` (`ptmweave build --tf-sites`) adds the kinases of the TFs' sites: the `enzyme->site`
  edges into the sites of the network's TFs, with the build's filters; `manifest["tf_sites"]` says which TFs and sites
  got edges and how many edges the filters left out (#22, phoskintime#87). Opt-in; uses the existing edge type and
  `source_db`.
- OmniPath option `min_curated_resources=N`: keep an edge only if at least N of its resources are primary (no `_` in
  the name) and curated. No threshold by default (#22).
- **Network format 2** (`ptmweave-network/2`), written only by `build(..., context={...})` (`--context-*` flags):
  format 1 plus five edge columns of ptmlink's context (`context_omnipath`, `context_omnipath_dc`, `context_string`,
  `context_string_dc`, `gate`) and a manifest `context` block (#15, owner's decision of 2026-12-24). The walk
  parameters have no defaults. The OmniPath context network is the whole protein-protein layer; STRING uses the
  user's own files. **Every other build is format 1, unchanged.** `read` and `check` accept both formats, strictly;
  `schema/network-v2.schema.json` is new. The `kinase` extra now needs `ptmlink>=0.2`.
- `build(..., edge_resources=True)` (`ptmweave build --edge-resources`) keeps the resources behind each edge as
  `Network.edge_resources`, written beside the network as `edge_resources.parquet` and named in the manifest (#16,
  ptmlink#10). Opt-in. The edges and their `source_db` do not change, so network format 1 and every reader are as they
  were. The manifest records the file's sha256 (and `csv_sha256`) and the option; `ptmweave check` reports an unnamed
  or changed file, a row there twice and a row that is not an edge.
- The identifier rules as a data file, `schema/id-rules-v1.json` (also in the package; `ptmweave.ids.rules()`), so
  that other tools can test their copy of the rules against it (#14). The release check keeps its two copies equal.

### Fixed
- Gene symbols that have the shape of a UniProt accession (R3HDM1, P2RY12, H2BC11 and others) map to their gene
  instead of being reported as an unknown accession (#19). In the reviewed human UniProt table cached on 2026-12-20,
  this concerns 37 primary symbols and 98 synonyms. **Studies rebuilt with this version may map more genes**, so their
  ids, networks and models can differ. A text that is an accession in the mapping table still wins over a symbol.

## [0.3.1] - 2026-12-24

### Added
- `Network.regulators(id)`: the `enzyme->site` and `tf->gene` edges into one site or protein, strongest evidence class
  first.
- `Network.around(id, depth=1)`: a new network of a node's neighbourhood, recorded in `manifest["filters"]["after_build"]`
  as `filter` records its own.
- `Network.unmapped()`, `Network.licences()` and `Network.reported()`: the manifest's unmapped entities, per-source
  terms and dbPTM site references as tables.
- `Network.cytoscape(path)` and `Network.graph()`, names for `to_cytoscape` and `to_networkx` (which stay).
- A docs page, "Use it from Python", whose example is run by the tests.

## [0.3.0] - 2026-12-22

### Changed
- **A site on `ACC-1` is no longer mapped.** It gets status `isoform` (in `build`: `unmapped`), like a site on any other
  numbered isoform, because UniProt's canonical sequence can be another isoform. ptmcurve 0.5.0 and phoskintime treat it
  the same way. Proteins are unchanged: `ACC-1` is still the protein `ACC`. The columns and statuses of `map` are
  unchanged.
- dbPTM entries on `ACC-1` are counted, not reported (20 sites of the file read on 2026-12-20).

### Fixed
- dbPTM: rows not used were counted under about 1,500 reasons, one per accession pattern, in the manifest. They are now
  grouped.

### Documentation
- A proposal for mapping isoform sites by sequence window (`docs/proposals/isoform-sites.md`); not implemented.

## [0.2.1] - 2026-12-22

### Added
- The `kinase` extra: `pip install "ptmweave[kinase]"` installs ptmlink (`>=0.1`, now on PyPI). CI runs the Kinase
  Library tests with it.
- `ptmweave map --key <col>` and `pw.map(..., key=)`: a column of your own, copied to the output as written, to join on.
- OmniPath: `sources.omnipath.no_redistribution_resources` names each resource behind the `no_redistribution` flag
  and the edges it supports; `ptmweave licences` and `summary()` print them.
- OmniPath option `exclude_no_redistribution`: build without those resources; `excluded_resources` records them.

## [0.2.0] - 2026-12-21

### Added
- `ptmweave map` and `pw.map`: canonical ids for genes, accessions and sites, one row per input row, with a status.
- `score_kind` and `score_range` in every manifest source entry (optional keys; the format stays 1).
- An invented example network in `tests/fixtures/example_network/` for other repositories' tests.

### Fixed
- `pw.build` stopped working (`'module' object is not callable`) once the `ptmweave.build` submodule was imported.
- A site in a DataFrame whose `position` column holds floats (`8.0`) was reported as unmapped.

### Changed
- The Kinase Library source is scored by [ptmlink](https://github.com/bibymaths/ptmlink) instead of the
  `kinase-library` package: Python 3.11–3.14, no old numpy/pandas/pyarrow pins. `ptmweave fetch kinase_library` now
  downloads the library. Its edges carry the two papers' DOIs in `reference`, and unknown options are an error.
- `docs/INTEGRATION.md` rewritten for the current ecosystem; the ptmlink context plan is in `docs/proposals/`.

## [0.1.0] - 2026-12-20
First release.

### Added
- Network format v1 (`ptmweave-network/1`): nodes and edges as parquet (or CSV) and a manifest with provenance,
  filters, unmapped entities and a licence summary; JSON Schema `schema/network-v1.schema.json`; `ptmweave check`.
- Identifier resolution to UniProt accessions and site ids `UNIPROT-RESIDUE-POSITION-PTM`, from gene symbols, entry
  names, synonyms and isoforms; residues checked against the canonical sequence; unmapped entities reported.
- `build`: the subgraph on your entities, `expand="upstream:1"`, filters by evidence class, per-source score and
  expression (ProteomicsDB).
- Connectors: OmniPath (on; filtered per original resource's licence; complexes expanded into members), UniProt (on,
  mapping), PTMcode 2, Kinase Library, KiNet and ProteomicsDB (opt-in, non-commercial terms), dbPTM (opt-in by the
  owner's decision: no licence stated; research use, no redistribution; sites only, reported in the manifest).
- `Network`: `summary`, `filter`, `plot`, `to_networkx`, `to_cytoscape`, `write`; `read`.
- CLI: `sources`, `fetch`, `build`, `show`, `check`, `licences`, `clear-index`, `cache-dir`.
- A per-source index in the cache: after the first build, builds read only the rows they need.
- A bidirectional CSR graph index per edge source (`ptmweave.graph`), memory-mapped from the cache and built from
  the parquet index. It answers upstream and downstream queries (`in_edges`, `out_edges`) and is verified by sha256 on
  every open. Used by `build` by default (same network); `use_graph=False` or `PTMWEAVE_GRAPH=0` reads the parquet
  index. Benchmarks in `BENCHMARKS.md`.
- An API reference in the docs, generated from the docstrings (mkdocstrings).
