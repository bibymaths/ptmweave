# Use it from Python

Build a network once, then work with it in Python. Everything below uses ptmweave's own ids: a protein is its UniProt
accession (`P04637`), a site is `ACCESSION-RESIDUE-POSITION-PTM` (`P04637-S-15-phospho`). Tables are pandas
DataFrames and figures are matplotlib Figures.

## Build

```python
import ptmweave as pw

net = pw.build("entities.csv", expand="upstream:1")              # the default sources: OmniPath
net = pw.build("entities.csv", sources=["omnipath", "kinase_library"], expand="upstream:1")
net.write("network")
```

The first build downloads its sources into the cache. The Kinase Library needs `pip install "ptmweave[kinase]"`, and
its first build downloads it (about 70 MB). It predicts kinases for the sites of your table. Its licence is
**CC BY-NC-SA 3.0**: the build warns (`NonCommercialWarning`), and `net.summary()` and `ptmweave licences network`
say that the data may not be used commercially.

## Read and ask

This example runs as it is written on the invented example network of the tests
(`tests/fixtures/example_network`, copied to `network/`):

```python
import ptmweave as pw

net = pw.read("network")
text = net.summary(print_it=False)                      # counts, unmapped entities, licences

regs = net.regulators("Q9ZZB2-S-8-phospho")              # edges into one site, strongest evidence first
print(regs[["source_id", "edge_type", "evidence_class", "source_db", "score"]])

near = net.around("Q9ZZA1", depth=1)                     # a new Network: the kinase and its neighbours
print(near)
print(near.manifest["filters"]["after_build"])           # [{'around': 'Q9ZZA1', 'depth': 1}]

fig = near.plot()                                        # a matplotlib Figure (the plot extra)
fig.savefig("around_KINA.png")

print(net.unmapped())                                    # input entities not resolved, and why
print(net.licences()[["source", "licence", "non_commercial"]])
net.cytoscape("network.cyjs")                            # a file for Cytoscape; returns its Path
g = net.graph()                                          # a networkx MultiDiGraph
```

- `regulators(id)` returns the `enzyme->site` and `tf->gene` edges into `id`. `ptm<->ptm` and `protein-protein` edges
  have no direction, so they are not regulators. A protein and its sites are separate nodes: ask for each site.
- `around(id, depth=1)` follows edges of every type, in both directions, and keeps every edge between the nodes it
  reaches. Chain `filter(...)` on the result to keep some edge types only.
- An id that is not in the network raises `KeyError` naming the closest ids. For a gene name it lists that gene's ids.
- `unmapped()` and `licences()` are the manifest's `unmapped` and per-source terms as tables; `licences()` says what
  `ptmweave licences network` prints. Not legal advice.
- `reported()` lists the input sites that dbPTM reports, with their references. It needs dbPTM in the build
  (`sources=[..., "dbptm"]`, opt-in and non-commercial) and raises without it.
- `cytoscape(path)` and `graph()` are `to_cytoscape(path)` and `to_networkx()`, which stay.
- `ptmweave.connectors.sources()` gives every source ptmweave knows, with its status and terms (`ptmweave sources`).
