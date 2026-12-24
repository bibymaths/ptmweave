# Integration proposals

ptmweave depends on none of the ecosystem's repositories, and none of them imports it. They share canonical ids
([identifiers](identifiers.md)) and network format v1 ([reference](format.md)). This page says how each tool meets
ptmweave. **Nothing here has been applied in another repository**: each proposal is for that repository's owner to
accept, change or refuse.

"Today" statements were read from the local checkouts on 2026-12-21; those on phoskintime and ptmcurve on 2026-12-22.

## What ptmweave offers every consumer

| what | how |
|---|---|
| canonical ids for genes, accessions and sites | `ptmweave map entities.csv -o idmap.csv` / `pw.map(...)` |
| a network | a directory of format v1: `nodes.parquet`, `edges.parquet`, `manifest.json` |
| what a score means | `score_kind` and `score_range` in each manifest source entry |
| a test network | `tests/fixtures/example_network/`: invented, stable; copy it into your tests |

A consumer needs pandas (or `write(csv=True)` and the standard library), not ptmweave:

```python
import json, pandas as pd

def read_network(d):
    m = json.load(open(f"{d}/manifest.json"))
    if m["format"] != "ptmweave-network/1":
        raise ValueError(f"{d}: unknown format {m['format']!r}")
    return pd.read_parquet(f"{d}/nodes.parquet"), pd.read_parquet(f"{d}/edges.parquet"), m
```

Join on ids, never on gene names. `gene` is a readable column beside the id.

## phoskintime

A study folder holds `network/`, a format v1 directory used as it is, and `ids.csv`, the output of `ptmweave map`
(`phoskintime study map` runs it). Today (`develop`, local): `phoskintime.study.run(path)` reads both. The contract is
phoskintime's `docs/ecosystem/CONTRACTS.md`, sections 1 and 5. phoskintime refuses a `status` it does not list, so the
statuses and columns of `map` change only by agreement.

**P-1. Edge sets from `network/`.** phoskintime (or a script in phoskintime-models) derives its edge sets:

| format v1 `edge_type` | phoskintime edge set | columns |
|---|---|---|
| `enzyme->site`, `ptm = phospho`, `sign = +1` | `site_kinases` | `source`, `protein`, `site`, `weight` |
| `tf->gene` | `regulators` | `source`, `target`, `weight` |
| `protein-protein` | a declared protein set | `source`, `target`, `weight` |

Weights are not ptmweave's: the adapter writes a prior (1, or the sign) and the fit gives the weight. **Phosphatase
edges (`sign = -1`) are reported, not used**, until phoskintime has a set for them. Every skipped edge is counted.

**P-2. PTMcode as candidate crosstalk rules.** `ptm<->ptm` edges are associations, not mechanisms. An adapter may list
them as commented-out `[[crosstalk]]` candidates with their evidence class; the modeller chooses `requires` or `forbid`
and the direction.

**P-4. Format 2 (proposal, for the owner of phoskintime; nothing needed now).** phoskintime refuses
`ptmweave-network/2`, which is right until it decides what to do with context. Format 2 is format 1 plus the five
context columns and the manifest `context` block, so a reader that wants only format 1 can drop those columns (and the
key) and read the rest as format 1. A study that needs no context should build without `context` and stays format 1.
CONTRACTS.md section 5 (only `enzyme->site` edges with sign +1, weight 1) is unchanged either way.

**P-3. Licence summary in the run bundle.** A run built from a network carries the manifest's `licences` block and
`input.sha256`, under a key such as `network_provenance`.

## KinOpt and TFOpt

They read format v1 directly:

- KinOpt takes the `enzyme->site` edges (kinase id → site id);
- TFOpt takes the `tf->gene` edges (TF id → protein id).

`build(..., expand="upstream:1")` adds the regulators one step upstream of the measured entities.

Today: neither repository's local checkout has a format v1 reader. A detailed proposal is in phoskintime,
`docs/Documentation/decisions/study/kinopt_tfopt.md`. Converting to KinOpt `input2` (`GeneID`, `Psite`, `Kinase`) and
TFOpt `input4` (`Source`, `Target`) stays only as a legacy path for existing configurations.

**KT-2.** Both record the sha256 of `edges.parquet` and the manifest's licence summary in their results.

## phoskintime-models

One study folder per model (`config.toml`, `mechanism.toml`, data, `network/`), built through phoskintime's API. The
network directory holds the sources' data, so it stays private unless its licences allow publishing.

**M-2. Refuse public registration when the network forbids it.** Registration reads `network/manifest.json` and
refuses when `licences.no_redistribution` is true, or when `licences.non_commercial` is true and the study's licence
record does not accept non-commercial share-alike data.

## ptmlink

**I-1. `kinase_library` through `ptmlink.score`. Applied in ptmweave** (2026-12-21), after ptmlink reported its two
checks. ptmlink's edges are used as they arrive (`source_db = "kinase_library"`, one per kinase and site), a kinase
without an accession is resolved here by gene name, and `sources.kinase_library` records ptmlink's version and commit
and the Kinase Library sha256. ptmlink 0.1.0 is on PyPI; ptmweave installs it with the `kinase` extra.

ptmlink's `score_kind` edge column is checked and not kept: ptmweave records `score_kind` per source in the manifest, so
format v1 keeps its columns.

**I-2. Network context and the expression gate (ptmlink v0.2). Applied in ptmweave** (2026-12-24, not released): the
owner chose context columns in a format 2 over a bundle beside the network. `build(context=...)` passes the whole
OmniPath protein-protein layer (and/or STRING's files) and the walk parameters to `ptmlink.score`, and writes
[format 2](format.md#format-2-ptmweave-network2-format-1-plus-ptmlinks-context). Without `context` nothing changes.
`score` stays the percentile; `score_kind = probability` edges are still refused. The plan it came from:
[proposals/ptmlink-context](proposals/ptmlink-context.md).

## ptmcurve and chronosptm

They resolve ids once with `ptmweave map --key <col>` and join its rows back on that key, then across tables on `id`.
ptmcurve reads the table with `--id-map` (0.5.0). chronosptm has no local checkout here, so nothing about it was checked.

**W-4. `-1` is not always canonical. Applied in ptmweave 0.3.0:** a site on `ACC-1` has status `isoform`, as in
ptmcurve and phoskintime (owner's decision, 2026-12-22).

**W-3. Map isoform sites by their sequence window. Built in ptmweave, opt-in** (2026-12-24, not released; owner's
decisions of that day): `ptmweave map --isoforms window`, status `mapped_from_isoform`, columns `source_accession` and
`source_position`, an optional `peptide` input column, and usable ids kept unique (see
[identifiers](identifiers.md#sites-on-isoforms-by-sequence-window-opt-in)). Without the option the output is as before.
**Proposal for ptmcurve (`--id-map`) and phoskintime (`study map`):** accept `mapped_from_isoform` as a usable id, like
`ok`, and allow (or ignore) the two extra columns. The rule that two entities with one id are an error can stay: `map`
never gives two usable rows one id, except for the same isoform site given twice, as with `ok` rows. Until they add
it, both refuse such a table, which is correct. Issues: bibymaths/phoskintime#123, bibymaths/ptmcurve#24. The plan: [proposals/isoform-sites](proposals/isoform-sites.md).

## phoskintime-vis and phoskintime-ude

No change is proposed. With P-3, phoskintime-vis could show the licence summary of a run's network.

## Retired

pynetphorest and pynetworkin are retired: ptmlink (scores) and ptmweave (networks) replace them.
