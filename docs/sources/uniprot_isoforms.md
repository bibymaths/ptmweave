# UniProt isoform sequences

**Status: on, but read only by `ptmweave map --isoforms window`.** `build` never uses it, and it contributes no edges.

## What it gives

The canonical sequence and every manually reviewed isoform sequence of the human reviewed entries (Swiss-Prot), and
for each entry which isoform the canonical sequence is (UniProt "displays" it). `map --isoforms window` uses them to
place a site on an isoform onto the canonical sequence by its 15-residue window (see
[identifiers](../identifiers.md#sites-on-isoforms-by-sequence-window-opt-in)).

What UniProt says, read through its REST help endpoint on 2026-12-24:

- [help/retrieve_sets](https://www.uniprot.org/help/retrieve_sets) (last modified 2026-06-12): "Choosing the option
  `FASTA (canonical and isoform)` allows retrieval of all canonical sequences plus all manually reviewed isoform
  sequences described within UniProtKB/Swiss-Prot."
- [help/api_queries](https://www.uniprot.org/help/api_queries) (last modified 2022-12-01): `includeIsoform`, "Whether
  or not to include isoforms in the search results. Note: Only applies to UniProtKB searches."
- [help/alternative_products](https://www.uniprot.org/help/alternative_products) (last modified 2023-11-24): "Each
  isoform is characterized by a unique identifier, which is composed of the primary accession number of the entry,
  followed by a dash and a number."
- [help/canonical_and_isoforms](https://www.uniprot.org/help/canonical_and_isoforms) (last modified 2022-12-23): the
  canonical sequence is chosen by function, expression, conservation, consensus (CCDS, MANE), or else length. It need
  not be isoform 1: for 481 of the 10,683 human entries with named isoforms (release 2026_04) it is another one.

## Licence

> We have chosen to apply the Creative Commons Attribution 4.0 International (CC BY 4.0) License to all copyrightable
> parts of our databases.

<https://www.uniprot.org/help/license> (last modified 2024-12-18), read again on 2026-12-24. Cite: The UniProt Consortium
(2025), *Nucleic Acids Res* 53:D609–D617, doi:10.1093/nar/gkae1010.

## How it is fetched

```text
https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606 AND reviewed:true
    &fields=accession,sequence,cc_alternative_products&format=tsv&includeIsoform=true&compressed=true
```

A gzip TSV with the columns `Entry`, `Sequence` and `Alternative products (isoforms)`, checked on 2026-12-24 (release
2026_04, about 12 MB): 20,429 canonical rows under the bare accession and 22,131 isoform rows (`ACC-n`), the same ids
and sequences as UniProt's "canonical and isoform" FASTA of the same query. The displayed isoform is read from the
canonical row's comment (`IsoId=ACC-n; Sequence=Displayed`) and has no row of its own. The release comes from the
`X-UniProt-Release` response header and is recorded as the file's version.

## What was not run

The tests use an invented table with UniProt's column format. `ptmweave fetch uniprot_isoforms` against the real API is
part of the live tests (run 2026-12-24).
