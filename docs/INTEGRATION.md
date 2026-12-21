# Integration proposals

ptmweave depends on none of the ecosystem's repositories, and none of them imports it. They share canonical ids
([identifiers](identifiers.md)) and network format v1 ([reference](format.md)). This page says how each tool meets
ptmweave. **Nothing here has been applied in another repository**: each proposal is for that repository's owner to
accept, change or refuse.

"Today" statements were read from the local checkouts on 2026-12-21.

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

A study folder holds `network/`, a format v1 directory used as it is. Today: no `phoskintime.study.run` was found in
the local checkout.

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

**I-1. `kinase_library` through `ptmlink.score`.** Accepted in principle, **not applied**. ptmweave waits for ptmlink
to report two checks: that the package's `predict(...)` gives the values of `.score`/`.percentile`, and that
`get_kinase_list` equals ptmlink's canonical sets. When they are reported:

- the `kinase-library` import and its pins go, and with them the Python ≤ 3.13 limit;
- ptmlink writes `source_db = "kinase_library"` and one edge per (kinase, site); ptmweave checks this and does not
  rewrite or deduplicate the edges;
- ptmweave resolves a kinase with no accession by its gene name, with its own resolver, and counts what fails;
- `sources.kinase_library` records ptmlink's version and commit and the Kinase Library sha256. Format v1 already
  allows extra keys in a source entry (tested).

**I-2. Network context and the expression gate (ptmlink v0.2).** Plan only:
[proposals/ptmlink-context](proposals/ptmlink-context.md).

## ptmcurve and chronosptm

They resolve ids once with `ptmweave map` and join on `id`. ptmcurve would read the table with `--id-map`; today its
checkout has no such option. chronosptm has no local checkout here, so nothing about it was checked.

## phoskintime-vis and phoskintime-ude

No change is proposed. With P-3, phoskintime-vis could show the licence summary of a run's network.

## Retired

pynetphorest and pynetworkin are retired: ptmlink (scores) and ptmweave (networks) replace them.
