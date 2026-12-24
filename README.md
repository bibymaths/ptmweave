<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/bibymaths/ptmweave/main/docs/assets/brand/wordmark-dark.svg">
    <img alt="ptmweave" src="https://raw.githubusercontent.com/bibymaths/ptmweave/main/docs/assets/brand/wordmark-light.svg" width="620">
  </picture>
</p>

[![ci](https://github.com/bibymaths/ptmweave/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/bibymaths/ptmweave/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25448467.svg)](https://doi.org/10.5281/zenodo.25448467)
[![licence: BSD-3-Clause](https://img.shields.io/badge/licence-BSD--3--Clause-1f2a44)](https://github.com/bibymaths/ptmweave/blob/main/LICENSE)

<!-- --8<-- [start:body] -->
ptmweave builds post-translational modification (PTM) and regulatory networks from public databases, **restricted to
the proteins and sites you measured**. It writes them in a versioned file format, network format v1
(`ptmweave-network/1`), that records where every edge came from and under which licence. A build that asks for
ptmlink's network context writes format 2, which is format 1 plus five context columns.

**Status: 0.5.0, alpha.** Everything is tested automatically on small **invented** fixtures, offline. Tests on fixtures
say nothing about the real sources; what was run against them is in the
[release notes](https://github.com/bibymaths/ptmweave/blob/main/release-notes/v0.5.0.md).

**Data statement.** ptmweave redistributes no data. Nothing downloaded from a source is in this repository or in the
package: each user downloads it into a local cache. A network you build contains data under each source's own terms. Its
`manifest.json` lists them and says whether any is non-commercial or forbids redistribution. See
[DATA_LICENSE.md](https://github.com/bibymaths/ptmweave/blob/main/DATA_LICENSE.md). This is not legal advice.

## Sources

| source | gives | status | licence (as read on 2026-12-20) |
|---|---|---|---|
| [OmniPath](https://omnipathdb.org/) | enzyme–PTM pairs, TF–target (CollecTRI), protein interactions | **on** (evidence from resources that allow commercial use; all resources opt-in) | per original resource |
| [UniProt](https://www.uniprot.org/) | identifier mapping, canonical sequences | **on** | CC BY 4.0 |
| [UniProt isoform sequences](https://www.uniprot.org/help/canonical_and_isoforms) | isoform sequences, only for `map --isoforms window` | **on** | CC BY 4.0 |
| [PTMcode 2](https://ptmcode.embl.de/) | PTM–PTM associations | opt-in | CC BY-NC-SA 3.0 |
| [Kinase Library](https://github.com/TheKinaseLibrary/kinase-library) | predicted kinase–site scores (scored by [ptmlink](https://github.com/bibymaths/ptmlink)) | opt-in | CC BY-NC-SA 3.0 |
| [ProteomicsDB](https://www.proteomicsdb.org/) | protein expression, for filtering | opt-in | CC BY 2.5 data; service for research purposes |
| [dbPTM](https://biomics.lab.nycu.edu.tw/dbPTM/) | PTM sites (reported, with PMIDs; no edges) | opt-in (non-commercial, not redistributed) | none stated: research use, by the owner's decision |
| [KiNet](https://kinet.kinametrix.com/) | kinase–substrate pairs | opt-in (non-commercial) | Zenodo deposit CC BY 4.0; its data PhosphoSitePlus CC BY-NC-SA 3.0, iPTMNet CC BY-NC-SA 4.0 |

`ptmweave sources` prints this table with the reasons. Non-commercial sources are used only when you name them, and a
build that uses one says so.

## Install

```bash
pip install ptmweave                    # pandas, pyarrow, networkx, platformdirs, requests, jsonschema
pip install "ptmweave[plot]"            # + matplotlib, for net.plot()
pip install "ptmweave[kinase]"           # + ptmlink, for the Kinase Library source (its data: CC BY-NC-SA 3.0)
```

Python 3.11 to 3.14.

## Quick start

The input is a table of what you measured: at least `uniprot` or `gene`, and `residue`, `position`, `ptm` for sites.

```text
gene,uniprot,residue,position,ptm
TP53,,S,15,phospho
,P04637,,,
MDM2,,,,
```

```python
import ptmweave as pw

net = pw.build(entities="sites.csv", sources=["omnipath"], min_evidence="curated", expand="upstream:1")
net.summary()                                    # counts per edge type and source; unmapped entities; licences
kin = net.filter(edge_type="enzyme->site")
kin.plot()                                       # needs ptmweave[plot]
net.to_networkx(); net.to_cytoscape("net.cyjs")
net.write("network/")                            # format v1
same = pw.read("network/")
```

```bash
ptmweave fetch uniprot && ptmweave fetch omnipath
ptmweave build sites.csv -o network/ --sources omnipath --min-evidence curated --expand upstream:1
ptmweave show network/ ; ptmweave check network/ ; ptmweave licences network/
ptmweave map sites.csv -o idmap.csv              # canonical ids, one row per input row (--key COL to join on)
```

Downloads go to the user cache folder (`ptmweave cache-dir` shows it); `--offline` uses only what is cached.

## Ecosystem

ptmweave depends on none of these, and none imports it. They share only the file format.

| repository | role |
|---|---|
| [chronosptm](https://github.com/bibymaths/chronosptm) | stores curated PTM time series |
| **ptmweave** | builds the network and maps ids |
| [ptmlink](https://github.com/bibymaths/ptmlink) | predicts enzyme–site links |
| [ptmcurve](https://github.com/bibymaths/ptmcurve) | fits curves to sparse PTM time series |
| [KinOpt](https://github.com/bibymaths/KinOpt) / [TFOpt](https://github.com/bibymaths/TFOpt) | weight it |
| [phoskintime](https://github.com/bibymaths/phoskintime) | models it |
| [phoskintime-ude](https://github.com/bibymaths/phoskintime-ude) ([doi](https://doi.org/10.5281/zenodo.25448816)) | finds what a fitted model misses, with its parameters frozen |
| [phoskintime-vis](https://github.com/BioVisForge/phoskintime-vis) | shows it |
| [phoskintime-models](https://github.com/bibymaths/phoskintime-models) | keeps fitted results |

How each of them meets ptmweave is proposed in
[INTEGRATION.md](https://github.com/bibymaths/ptmweave/blob/main/docs/INTEGRATION.md).

## Documentation

<https://bibymaths.github.io/ptmweave/>: quick start, the format reference, identifiers, one page per source.

## Licence and citation

Code: BSD-3-Clause. Data in a network you build: each source's own terms. If you use ptmweave, cite it
**and** the sources in your network (`ptmweave licences <dir>` lists their citations):

> Mishra, A. ptmweave: PTM and regulatory networks from public databases, restricted to the entities in your data.
> Zenodo. <https://doi.org/10.5281/zenodo.25448467>

That DOI always resolves to the latest version. To cite one version, use its own DOI:

- 0.5.0: [10.5281/zenodo.25614397](https://doi.org/10.5281/zenodo.25614397)
- 0.4.0: [10.5281/zenodo.25612454](https://doi.org/10.5281/zenodo.25612454)
- 0.3.1: [10.5281/zenodo.25586194](https://doi.org/10.5281/zenodo.25586194)
- 0.3.0: [10.5281/zenodo.25526416](https://doi.org/10.5281/zenodo.25526416)
- 0.2.1: [10.5281/zenodo.25508332](https://doi.org/10.5281/zenodo.25508332)
- 0.2.0: [10.5281/zenodo.25507439](https://doi.org/10.5281/zenodo.25507439)
- 0.1.0: [10.5281/zenodo.25448468](https://doi.org/10.5281/zenodo.25448468)

All versions, and the metadata, are in
[CITATION.cff](https://github.com/bibymaths/ptmweave/blob/main/CITATION.cff) and on
[Zenodo](https://doi.org/10.5281/zenodo.25448467).
<!-- --8<-- [end:body] -->
