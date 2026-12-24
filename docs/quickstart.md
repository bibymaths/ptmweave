# Quick start

## 1. Install

```bash
pip install "ptmweave[plot]"
```

Python 3.11 to 3.14. The Kinase Library source also needs [ptmlink](https://github.com/bibymaths/ptmlink):
`pip install "ptmweave[kinase]"`.

## 2. Describe what you measured

A CSV or TSV with one row per entity. Proteins need `uniprot` or `gene` (or `protein`). Sites also need
`residue`, `position` and `ptm`, or a `site` column such as `S15` together with `ptm`.

```text
gene,uniprot,residue,position,ptm
TP53,,S,15,phospho
,P04637,,,
MDM2,,,,
```

These values are only an illustration. Gene symbols, entry names (`P53_HUMAN`) and isoforms (`P04637-2`) are
mapped to UniProt accessions. Each site is checked against the canonical sequence. Every row that cannot be mapped is
reported, with its reason, in the manifest and by `net.summary()`.

## 3. Fetch the sources

```bash
ptmweave sources            # what is available, its status and licence
ptmweave fetch uniprot      # identifier mapping (CC BY 4.0)
ptmweave fetch omnipath     # enzyme-PTM, CollecTRI, signalling interactions
```

Files go to the user cache folder (`ptmweave cache-dir`), each with a record of its URL, version or date, sha256 and
licence. `build` fetches a missing source by itself, unless it runs with `--offline`.

## 4. Build

```python
import ptmweave as pw

net = pw.build(entities="sites.csv", sources=["omnipath"], min_evidence="curated", expand="upstream:1")
net.summary()
```

- **The subgraph:** an edge is kept when both ends are in your data. A site end must be a listed site. A protein end
  must be a listed protein, or the protein of a listed site.
- **`expand="upstream:1"`** also keeps `enzyme->site` and `tf->gene` edges from regulators that are *not* in your data
  into entities that are. Those regulators are added as nodes with `in_input = false`.
- **`min_evidence`** keeps an evidence class and every stronger one. The order is curated > high-throughput >
  predicted > co-evolution.
- **`min_score={"kinase_library": 95}`** sets a threshold on one source's own score. Scores of different sources are
  not comparable, so the threshold is always per source. What a source's score is, and its scale, is its
  [`score_kind`](format.md#what-a-score-means-score_kind).
- **`expressed_in="liver"`** keeps an added regulator only if ProteomicsDB reports it in that tissue or cell line.
  ProteomicsDB is opt-in and non-commercial.
- **`tf_sites=True`** (`--tf-sites`) also adds the kinases of the TFs' sites: every `enzyme->site` edge into a site of
  a TF of the network (the source of a `tf->gene` edge). The filters above apply to them, `expressed_in` included, and
  `manifest["tf_sites"]` lists the TFs, the sites and the edges left out. Off by default.
- **No evidence threshold by default.** To choose one: `min_evidence`, `min_score={"omnipath": 2}` (at least two
  references), or OmniPath's option `min_curated_resources`
  ([OmniPath](sources/omnipath.md#an-evidence-threshold-min_curated_resources)).

Non-commercial sources are used only when you name them, for example `sources=["omnipath", "ptmcode"]`. The build
then warns and records it in the manifest's licence summary.

## 5. Use and keep the network

```python
kin = net.filter(edge_type="enzyme->site", min_score=1)
kin.plot(path="kinases.png")
g = net.to_networkx()
net.to_cytoscape("net.cyjs")
net.write("network/")          # format v1; net.write("network/", csv=True) adds CSV tables
same = pw.read("network/")
```

```bash
ptmweave show network/
ptmweave check network/        # against the JSON Schema of format v1
ptmweave licences network/     # every source, its licence, files and citation
```

Before you share a network, read `ptmweave licences`. A network contains the sources' data under their terms.


### Input validation

`build` accepts entity columns `uniprot`, `protein`, `gene`, `residue`, `position`, `ptm` and `site` (case and surrounding
whitespace are normalized). Remove unrelated columns before building; unknown columns raise an error naming the
column and the accepted names. Unknown connector options are also errors in `build` and `fetch`, including when
source data is already cached. Every key in `source_options` must name a source selected for that build.
