# dbPTM

**Status: opt-in, non-commercial, not redistributed.** dbPTM's experimentally reported PTM sites, with PMIDs. dbPTM
offers no regulator–site pairs, so it **adds no edges**. A build reports which sites it has as reported, in the
manifest.

| | |
|---|---|
| Homepage | <https://biomics.lab.nycu.edu.tw/dbPTM/> |
| Download page | <https://biomics.lab.nycu.edu.tw/dbPTM/download.php> (72 PTM types, read 2026-12-20) |
| Licence | **none stated**; used for research, cited, not redistributed (the owner's decision, 2026-12-20) |
| Citation | Chung CR et al. (2025) dbPTM 2025 update: comprehensive integration of PTMs and proteomic data for advanced insights into cancer research. Nucleic Acids Res 53:D377-D386. doi:10.1093/nar/gkae1005 |

## Terms, and why opt-in

No licence or terms of use for the data were found on dbPTM's pages: home, download, kinase, tutorial, statistics and
portal. The dbPTM 2025 paper says the resource is "freely accessed" and that "all the PTM sites could be downloaded in
text format". The paper's Creative Commons licence covers the article, not the data. **There is no licence.** On
2026-12-20 the owner decided to enable dbPTM opt-in on these terms: research use (treated as non-commercial),
citation, and no redistribution. `sources.toml` and every manifest that uses dbPTM record that decision.

dbPTM also aggregates resources with their own terms, which still apply. Its own portal lists HPRD ("COMMERCIAL
ENTITIES MAY NOT USE THIS SITE WITHOUT PRIOR LICENSING AUTHORIZATION"), and PhosphoSitePlus is non-commercial. A
build with dbPTM warns that it is non-commercial and is marked no-redistribution. Before you publish or share a
network or its manifest (which lists dbPTM's PMIDs for your sites), check the terms with the maintainers.

## Files and format

One file per PTM type: `https://biomics.lab.nycu.edu.tw/dbPTM/download/experiment/<Type>.gz`, with the type
URL-encoded (`N-linked%20Glycosylation.gz`). Each is a gzip-compressed tar with one tab-separated member, no header,
and six columns:
1. UniProt entry name;
2. accession;
3. position;
4. PTM type;
5. PMIDs, separated by `;`;
6. a 21-residue window centred on the site.

The residue is the window's centre, checked against the canonical UniProt sequence. All species are included;
accessions outside the mapping table are counted, not used. The `Last-Modified` header is recorded as the version
(Phosphorylation: 2021-09-11).

ptmweave maps 16 of the 72 types to its PTM names (`ptmweave.connectors.dbptm.TYPE_PTM`): Phosphorylation, Acetylation,
Methylation, Ubiquitination, Sumoylation, N-linked Glycosylation, and others. It leaves out "Dephosphorylation" (the
removal of a mark) and "O-linked Glycosylation" (wider than O-GlcNAc) on purpose.

## In a build

```python
net = pw.build("entities.csv", sources=["omnipath", "dbptm"], expand="upstream:1")
net.manifest["sources"]["dbptm"]["sites"]
# {"input_sites": 18, "input_reported": 18, "input_not_reported": [], "network_sites": 18,
#  "network_reported": 18, "references": {"P04637-S-15-phospho": "PMID:1406679;...", ...}}
```

The build fetches the files for the PTMs of the network's sites (`source_options={"dbptm": {"types": [...]}}` to
choose). The site table is indexed by site id, so later builds read only your sites. On 2026-12-20, Phosphorylation
gave 418,620 human sites. The first build took 21.6 s, the next 1.2 s. `net.summary()` prints one line:
`sites reported by dbptm: 18 of 18 input sites, ...`.

## Known limits

- No licence: the owner's decision is the basis for using it, and it may need revisiting.
- Format v1 has no node column for "reported in dbPTM", so the report lives in the manifest.
- Sites on numbered isoforms, `-1` included, are counted, not used.
- The offline tests use an invented file in dbPTM's format. The live test reads the real Phosphorylation file
  (`uv run pytest -m live -k dbptm`).
