# Plan: network context and the expression gate through ptmlink (I-2)

**Status: built (2026-12-24, not released), as format 2.** Open question 3 was decided by the owner on 2026-12-24:
context columns in a format 2, not a bundle beside the network. See [format 2](../format.md#format-2-ptmweave-network2-format-1-plus-ptmlinks-context).
The plan below is kept as it was written; ptmlink answered questions 1 and 2 in its `docs/INTEGRATION.md` (I-2), and the
build follows those answers (the expression list is an argument; the whole protein-protein layer). The ptmlink facts
below were read on 2026-12-21 from its unreleased `feat/v0.2` branch.

ptmweave writes no context code of its own. It hands ptmlink two inputs and records what comes back.

## What ptmlink's branch accepts

- `ptmlink.score(..., omnipath=<format v1 folder>, rwr=(restart, tol, max_iter))`, or `ptmlink.context(bundle, ...)`
  on an existing bundle. `rwr` has no default.
- It returns extra link columns (`context_omnipath`, `context_omnipath_dc`), null where a protein is not in the network.
- No argument for an expressed-protein list was found in its Python page.

## What ptmweave would pass

1. **The OmniPath protein-protein network**, as a format v1 folder in the cache. It is the whole `protein-protein`
   layer of the licence mode in use, **not** the built subgraph: a random walk on a network cut down to the input
   entities would give other probabilities. ptmlink should confirm it wants the whole layer.
2. **The expressed proteins**, a CSV with one column `uniprot`, only when ProteomicsDB is used. ProteomicsDB is asked
   per protein, so the order is: score, take the candidate kinases, fetch their expression, then gate. A protein with no
   data is not the same as one not expressed: it stays in the list and is recorded in the manifest.

## The build option

- `build(..., context={"restart": …, "tol": …, "max_iter": …})`, needing `kinase_library` in `sources`. No defaults,
  and an unknown key is an error. A CLI flag would be decided separately.
- It runs after I-1, on the input sites.

## Where the values go

Format v1 fixes the edge columns, so context columns cannot be added to `edges.parquet` without format 2. The plan:

- keep ptmlink's bundle beside the network (`<network>/ptmlink/`), and record its manifest's sha256, the parameters and
  the input networks' sha256 in `sources.kinase_library`;
- leave `score` as the percentile. Only if ptmlink 0.2 gives a calibrated probability, and only when asked, would
  `score` hold it, with `score_kind = "probability"`.

## Licences

The context network carries OmniPath's per-resource licences and ProteomicsDB is non-commercial. Both are merged into
the network's `licences` block.

## Tests

Invented OmniPath and ProteomicsDB fixtures through ptmlink's Python API: the folder passed is the whole layer, the
list separates "not expressed" from "no data", the parameters and hashes reach the manifest, and the network still
passes `ptmweave check`. No Kinase Library value in a fixture.

## Open questions

1. For ptmlink: how does the expression list enter (an argument, a file)?
2. For ptmlink: the whole protein-protein layer, or another cut?
3. For the owner: is a bundle beside the network acceptable, or is format 2 wanted for context columns?
