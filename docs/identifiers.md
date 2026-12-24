# Identifiers

| entity | canonical id | example |
|---|---|---|
| protein | UniProt accession | `P04637` |
| site | `UNIPROT-RESIDUE-POSITION-PTM` | `P04637-S-15-phospho` |

The mapping table is the UniProt table of human reviewed entries (`ptmweave fetch uniprot`, CC BY 4.0), or your own
table passed as `mapping=` (columns `uniprot`, `gene`, optionally `entry_name`, `synonyms`, `sequence`).

| input | mapped by |
|---|---|
| `P04637` | accession; must be in the table |
| `P04637-2` | isoform → its protein `P04637` (a protein only; a **site** on a numbered isoform is not mapped) |
| `P53_HUMAN` | UniProt entry name |
| `TP53` | primary gene symbol |
| a synonym | only if it names one entry and is not another entry's primary symbol |

## `ptmweave map`: ids for the whole ecosystem

```bash
ptmweave map entities.csv -o idmap.csv      # uses the cached UniProt table; --mapping for your own
```

```python
table = pw.map("entities.csv")              # or a DataFrame
```

To join the table back to your data, name a column of your own as the key (a row or sample id) instead of relying on
row order:

```bash
ptmweave map entities.csv --key sample_id -o idmap.csv      # or pw.map(entities, key="sample_id")
```

The key is the first output column, under its own name, with its values as written. It may not be empty, it need not be
unique, and it cannot be one of the input or output columns below.

Input columns: `uniprot`, `protein` or `gene`; for a site `residue`, `position` and `ptm`, or `site` (such as `S15`)
with `ptm`. **Any other column than these and the key is an error.**

One output row per input row, in order:

| column | meaning |
|---|---|
| `input_row`, `input` | the input row's number (from 1) and what it named |
| `id` | the canonical id; empty unless `status` is `ok` |
| `accession`, `gene` | the protein, where it could be resolved |
| `residue`, `position`, `ptm` | the site, for a site row |
| `status` | `ok`, `unknown`, `isoform`, `ambiguous_gene` or `residue_mismatch` |
| `reason` | why it is not `ok`; on an `ok` row, a note (an isoform mapped to its protein, a residue not checked) |

- An ambiguous gene symbol or synonym gets no accession. Nothing is guessed.
- `uniprot` and `gene` that name different proteins give `unknown`.
- `isoform` is a site on any numbered isoform, `-1` included.
- `unknown` covers everything else: a name not in the table, a missing or unknown PTM, a site without a position.

## Sites on isoforms, by sequence window (opt-in)

```bash
ptmweave fetch uniprot_isoforms                               # once: UniProt's isoform sequences, about 12 MB
ptmweave map entities.csv --isoforms window -o idmap.csv      # or pw.map(entities, isoforms="window")
```

Without `--isoforms` nothing on this page changes. With it, a site on a numbered isoform (`ACC-n`, `-1` included) is
mapped when it can be placed on the canonical sequence without doubt:

1. Its residue must be the residue at that position of the isoform's sequence. That sequence is the isoform's own, or
   the canonical sequence when UniProt displays that isoform (for 481 human entries the displayed isoform is not `-1`).
2. The 15 residues centred on the site (padded with `-` at the ends) must occur **exactly once** in the canonical
   sequence. The site then gets the id at that position, with the status **`mapped_from_isoform`**.
3. If the input has a `peptide` column (read only with this option; several peptides separated by `;`, modified
   residues in any case), **every** peptide of the row must also occur in the canonical sequence. Otherwise the
   peptide may be from the isoform only, and the site is not mapped. A row with an empty `peptide` is not mapped.
4. **Two rows, one id.** Usable ids stay unique. A row measured on the canonical sequence keeps its id, and an isoform
   row whose window reaches it is not mapped. Isoform rows that reach one id with no canonical row are none mapped,
   because none of them can be chosen. The same isoform site given twice is one site. (Owner's decision,
   2026-12-24.)

Every other isoform site keeps the status `isoform`, and its reason says why: the window does not occur or occurs
more than once, the residue is not on the isoform, UniProt has no sequence for the isoform, a peptide is not in the
canonical sequence, or another row has the id. The canonical sequences must be the same in the mapping table and in
UniProt's isoform table; if they differ (another release), the site is not mapped.

The output has two more columns, only with the option:

| column | meaning |
|---|---|
| `source_accession` | the isoform as given (`P04637-2`), on every row that names one, mapped or not |
| `source_position` | the site's position on that isoform, as given |

On a `mapped_from_isoform` row, `id`, `accession` and `position` are the canonical ones. **`build` does not use this
option**: its input sites on isoforms stay in `unmapped`. A tool that accepts only the statuses above refuses a table
with `mapped_from_isoform` until it adds that status (phoskintime and ptmcurve, as of 2026-12-24).

**On real data** (PXD054441, 25,098 phospho sites, 10,085 of them on isoforms; UniProt 2026_04; 2026-12-24): 9,489
sites get `mapped_from_isoform`. Of the 596 that stay `isoform`, 458 have a window that does not occur in the canonical
sequence, 83 reach an id of another row (25 a canonical row's, 58 only other isoform rows'), 46 have a residue that is
not on the isoform, 3 a window that repeats and 6 no isoform sequence. With the dataset's peptides, 9,427 are mapped. For
94.6 % of the sites on isoforms other than `-1`, every peptide also occurs in the canonical sequence.

## Unmapped, with reasons

An input row is not used, and is listed in the manifest's `unmapped` with its reason, when:

- the name is not in the table, or names several entries (`ambiguous gene symbol: A, B`);
- a site's residue is not the residue at that position of the canonical sequence;
- the position lies beyond the sequence;
- a site is on a numbered isoform (`P04637-2`, and since 0.3.0 also `P04637-1`). Its position refers to that isoform's
  sequence, so it is not moved to the canonical one. `-1` is no exception: UniProt's canonical sequence can be another
  isoform. If you know that your positions are on the canonical sequence, write the accession without a suffix;
- the residue is not a one-letter amino acid, or the position is not a positive integer;
- the PTM is not known, or a site has no `ptm`.

A source's own rows that cannot be resolved are counted by reason in the manifest (`sources.<name>.rows_not_used`).

## PTM names

| id | spellings accepted (any case) |
|---|---|
| `phospho` | phospho, phosphorylation, p, ph, phosphorylated, dephosphorylation |
| `acetyl` | acetyl, acetylation, ac, deacetylation |
| `ubiquitin` | ubiquitin, ubiquitination, ubiquitylation, ub, ubi, deubiquitination |
| `sumo` | sumo, sumoylation, desumoylation |
| `methyl` | methyl, methylation, me, demethylation |
| `glcnac` | glcnac, o-glcnac, o-glcnac glycosylation, o-linked glycosylation |
| `nglyco` | nglyco, n-linked glycosylation |
| others | `nitrosyl`, `palmitoyl`, `hydroxyl`, `succinyl`, `sulfation`, `crotonyl`, `malonyl`, `neddyl`, `citrullin`, `adpribosyl`, `carbonyl`, `cleavage` |

The full table is `ptmweave.ids.PTM_ALIASES`. The removing spellings (dephosphorylation…) name the same site. A
source's edge that removes a mark gets `sign = -1`.

## The rules as a data file

The rules on this page are also published as data: `schema/id-rules-v1.json`, the same file inside the package
(`ptmweave.ids.rules()` returns it). It holds the accession pattern, the isoform pattern and rule, the form and pattern
of a site id, the residues, and every PTM spelling. The patterns use only syntax that Python, Rust and JavaScript
regular expressions share, so another tool can test its own copy of the rules against the file. ptmcurve
(`src/identifiers.rs`), ptmlink and PhosKinTime keep such copies.

Read the file of the ptmweave version you follow, at its tag:
`https://raw.githubusercontent.com/bibymaths/ptmweave/v<version>/schema/id-rules-v1.json`. Its `format` is
`ptmweave-id-rules/1`. A new PTM spelling keeps it at 1; a rule that changes meaning would make it 2.
