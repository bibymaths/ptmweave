# Isoform sites by sequence window (W-3)

**Status: built, opt-in** (2026-12-24, not released). The owner asked for it on 2026-12-24 and decided the two open
points: two rows with one id are settled in `map` (a canonical row keeps its id; isoform rows that share one with no
canonical row are none mapped), and an optional `peptide` column must occur in the canonical sequence. The isoform
sequences are UniProt's (`uniprot_isoforms`). What was built: [identifiers](../identifiers.md#sites-on-isoforms-by-sequence-window-opt-in).
phoskintime and ptmcurve refuse the new status until they add it. The plan below is kept as it was written.

## The problem

A site on a numbered isoform gets status `isoform` and no id, because its position refers to another sequence.
ptmcurve measured the 9,901 sites on isoforms other than `-1` in PXD054441 (its `docs/INTEGRATION.md`, W-3; not
repeated here): for 94.9 % the 15-residue window around the site occurs exactly once in the canonical sequence, and
5,379 of those have another position there.

## Proposal

- **Opt-in:** `ptmweave map --isoforms window` (`pw.map(..., isoforms="window")`). Without it the output keeps
  today's columns and statuses, so no reader breaks.
- **Rule:** take the 15 residues centred on the site in the isoform's sequence, padded at the termini. If the residue
  matches the isoform's sequence and the window occurs exactly once in the canonical sequence, the site gets the id at
  that position with status `mapped_from_isoform`. Otherwise it stays `isoform`, with the reason: window differs,
  window repeated, or no isoform sequence.
- **`-1` sites** follow the same rule, with the `ACC-1` sequence. Without that sequence they stay `isoform`.
- **Two columns, only with the option:** `source_accession` and `source_position`, as given in the input.
- **`build` does not use it.** Its input sites on isoforms stay in `unmapped`.

## Needed first

1. **Isoform sequences.** The cached UniProt table has canonical sequences only. The download that gives isoforms, its
   size and its licence have to be read in UniProt's documentation and recorded in `sources.toml`; not done yet.
2. **Two rows, one id.** ptmcurve counted 25 such sites that reach the id of a canonical row and 62 that share one with
   another isoform row. ptmweave would keep every row. phoskintime treats two entities with one id as an error.

## Questions

- **phoskintime, ptmcurve:** is `mapped_from_isoform` accepted as a usable id, and are the two columns?
- **phoskintime:** what happens to two rows with one id: refuse, keep the canonical row, or let the study choose?
- **ptmcurve:** does `--id-map` read the two extra columns, or ignore them?
