# Kinase Library

**Status: opt-in (non-commercial).** A build uses it only when it is named (`sources=["kinase_library"]`), and then
warns (`NonCommercialWarning`) and marks the network non-commercial in the manifest's licence summary.

| | |
|---|---|
| Homepage | <https://github.com/TheKinaseLibrary/kinase-library> |
| Data | the `databases/` folder of `kinase-library` 1.8.0 on PyPI, <https://pypi.org/project/kinase-library/> (uploaded 2026-09-03) |
| Scored by | [ptmlink](https://github.com/bibymaths/ptmlink) |
| Kind | edges (`enzyme->site`, predicted) |
| Licence | CC BY-NC-SA 3.0 |
| Checked | 2026-12-20 |
| Citation | Johnson JL et al. (2023) Nature 613:759-766, doi:10.1038/s41586-022-05575-3; Yaron-Barir TM et al. (2024) Nature 629:1174-1181, doi:10.1038/s41586-024-07407-y |

## What it gives

Predicted kinase -> phosphosite edges for the S/T/Y phosphosites of your table. The Kinase Library's
position-specific matrices of 303 serine/threonine and 78 tyrosine kinases (plus 15 non-canonical tyrosine matrices,
not used) score each site's sequence window; the score is converted to a percentile against the package's own
reference phosphoproteome. Nothing is a measured or curated interaction: every edge is a sequence-based prediction.

## Licence

The package metadata on PyPI (`info.license`) and the `LICENSE` file in the 1.8.0 sdist both state:

> Creative Commons Attribution-NonCommercial-ShareAlike 3.0 Unported

read on 2026-12-20. Non-commercial and share-alike: a network that contains these edges inherits both terms.
Commercial terms are offered on kinase-library.phosphosite.org, but that page sits behind a login and could not be
read. This is not legal advice.

## Install and fetch

Scoring is ptmlink's. It is not a ptmweave dependency; its only runtime dependency is `pyarrow`, and it runs on
Python 3.11 and newer. ptmlink is not on PyPI yet, so build it from a checkout (needs Rust):

```bash
git clone https://github.com/bibymaths/ptmlink && pip install ./ptmlink/ptmlink-py    # or: pip install ptmlink, once released
ptmweave fetch kinase_library
```

`ptmweave fetch kinase_library` calls `ptmlink.fetch(version="1.8.0")`, which downloads the package's source
distribution from PyPI (about 70 MB), checks its sha256 and keeps only `databases/` in your cache. The package is never
installed or imported. With an installed copy, nothing is downloaded:
`ptmweave fetch kinase_library -o from_installed=/path/to/kinase_library`. Its sha256 is then recorded as null.

`sources.kinase_library` in the manifest records `version` (of the Kinase Library), `ptmlink_version`,
`ptmlink_commit`, `kinase_library_sha256` and `parity_library_verified`.

## How rows map to format v1

For each input site that is phospho on S, T or Y, and whose protein has a canonical sequence in the mapping table,
`ptmlink.score` cuts the 15-mer and scores it against the canonical Ser/Thr or tyrosine matrices. ptmlink's edges are
taken as they are: one per (kinase, site), the matrix with the highest percentile. ptmweave checks that they have
`source_db = "kinase_library"` and no repeated pair, and refuses them otherwise.

| column | value |
|---|---|
| `source_id` | the kinase's UniProt accession (below) |
| `target_id` | the site id, e.g. `P04637-S-15-phospho` |
| `edge_type` | `enzyme->site` |
| `sign` | `+1` |
| `score` | the kinase's percentile for the site, 0-100 (`score_kind = "percentile"`) |
| `evidence_class` | `predicted` |
| `reference` | the two Kinase Library papers (`doi:…`) |
| `db_version` | the Kinase Library version (null for a folder without version metadata) |
| `licence` | `CC BY-NC-SA 3.0` |

An edge is kept when the percentile is at least `min_percentile` (default **90**, the package's own default
`percentile_promiscuity_threshold`). This default is a convenience for a readable network, **not a recommendation**:
choose the threshold for your question, e.g.
`build(..., sources=["kinase_library"], source_options={"kinase_library": {"min_percentile": 95}})`, or set it to 0
and filter with `min_score={"kinase_library": ...}`.

### Kinase names to UniProt

The accession is the one in the library's kinome table. In 1.8.0 every one of its 404 matrices has an accession. Where a
matrix has none, ptmlink gives no edge, and ptmweave resolves the kinase by its gene name with its own resolver; what
it cannot resolve is counted.

## Rows not used

Counted by reason in the manifest (`sources.kinase_library.rows_not_used`), never dropped silently:

- `site: not a phosphosite`, `site: residue is not S, T or Y`;
- `site: no canonical sequence for its protein`, `site: residue does not match the canonical sequence`;
- `site: not on the canonical isoform`, and `site: <ptmlink reason code>` for any other refusal of ptmlink's;
- `kinase: matrix not mapped to UniProt (<reason>)`: a kinase without an accession whose gene name the mapping table
  cannot resolve.

## Known limits

- Predictions only, from sequence alone: no information on expression, localisation or co-occurrence. A site gets an
  edge from every kinase above the threshold, often dozens; use a strict threshold or `min_evidence`.
- Only sites in the input are scored (`read` with no sites returns no edges), so `expand="upstream:1"` adds the
  predicted kinases of the input sites, nothing further.
- Sites on non-canonical isoforms are not mapped (see identifier resolution) and so not scored.
- Phospho-priming (`pp=True`) is not used: neighbouring phosphosites are scored as unmodified residues.
- ptmlink reproduces the package's batch scores; cells that fall half-way at the third decimal can differ by 0.001
  (ptmlink's `docs/method.md`).

## What was run

The tests score an **invented** library through ptmlink's API; CI skips them until ptmlink is on PyPI. On 2026-12-21,
with ptmlink 0.1.0 (commit `604dc15`): the live test passed, and on 18 real input sites the connector gave the same 843
(kinase, site) pairs with the same percentiles as ptmweave 0.1.0's connector with `kinase-library` 1.8.0. No kinase
without an accession occurs in the real library, so that path is tested on invented data only.
