# Sources

ptmweave reads each source into a local cache with a **connector**: one module per source that fetches, reads and
describes it. Before a connector was written, ptmweave read the source's terms. Each status follows from them, and
`src/ptmweave/sources.toml` records the licence, the URL and the date read.

| source | gives | status | licence | read |
|---|---|---|---|---|
| [OmniPath](omnipath.md) | enzyme–PTM pairs, TF–target (CollecTRI), signalling interactions | **on** | per original resource | 2026-12-20 |
| [UniProt](uniprot.md) | identifier mapping, canonical sequences | **on** | CC BY 4.0 | 2026-12-20 |
| [UniProt isoform sequences](uniprot_isoforms.md) | isoform sequences, for `map --isoforms window` only | **on** | CC BY 4.0 | 2026-12-24 |
| [PTMcode 2](ptmcode.md) | PTM–PTM associations | opt-in | CC BY-NC-SA 3.0 | 2026-12-20 |
| [Kinase Library](kinase_library.md) | predicted kinase–site scores, through ptmlink | opt-in | CC BY-NC-SA 3.0 | 2026-12-20 |
| [ProteomicsDB](proteomicsdb.md) | protein expression (filter only) | opt-in | CC BY 2.5 data; service for research purposes | 2026-12-20 |
| [dbPTM](dbptm.md) | PTM sites (reported in the manifest) | opt-in | none stated; research use (owner's decision) | 2026-12-20 |
| [KiNet](kinet.md) | kinase–substrate pairs | opt-in | deposit CC BY 4.0; data CC BY-NC-SA 3.0 / 4.0 | 2026-12-20 |

The statuses:

- **on**: used by default.
- **opt-in**: the terms are non-commercial or restrict use. The source is used only when you name it, and a build that
  uses it warns and records it in the network's licence summary.
- **off**: the terms could not be found or confirmed, or there is no documented access. The connector exists, but
  refuses to fetch until the terms are confirmed.

`ptmweave sources -v` prints the same with the quoted terms. A licence recorded here is ptmweave's reading of a
source's page on the date given, not legal advice. Terms change, so re-read them before you rely on them.

## What every connector does

- `fetch(cache)`: downloads into the cache and records URL, version or date, retrieval time, sha256 and licence.
  This is the only code that uses the network.
- `read(cache, resolver)`: returns the format v1 edge columns with canonical ids. A row that cannot be resolved is
  counted by reason, never dropped silently.
- `meta()`: the source's entry in the network manifest.

## What was not run

The connectors are tested on small, **invented** fixtures that copy each source's file format. Those tests say nothing
about the real sources. Each connector has a live test (`uv run pytest -m live`). Which of them were run, and with
what result, is in the release notes.
