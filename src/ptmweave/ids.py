"""Identifier resolution: one canonical key per entity.

- a protein is its UniProt accession, e.g. ``P04637``;
- a site is ``UNIPROT-RESIDUE-POSITION-PTM``, e.g. ``P04637-S-15-phospho``.

Gene symbols, UniProt entry names and isoform accessions are mapped to the canonical accession with a mapping table
(columns ``uniprot``, ``entry_name``, ``gene``, ``synonyms``, optionally ``sequence``), normally the UniProt table that
``ptmweave fetch uniprot`` downloads. Whatever cannot be mapped is returned with its reason; nothing is dropped silently.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import pandas as pd

# Canonical PTM names used in site ids, and the spellings the sources use for them (lower-cased before lookup).
PTM_ALIASES = {
    "phospho": ("phospho", "phosphorylation", "p", "ph", "phosphorylated", "dephosphorylation"),
    "acetyl": ("acetyl", "acetylation", "ac", "deacetylation"),
    "ubiquitin": ("ubiquitin", "ubiquitination", "ubiquitylation", "ub", "ubi", "deubiquitination"),
    "sumo": ("sumo", "sumoylation", "desumoylation"),
    "methyl": ("methyl", "methylation", "me", "demethylation"),
    "glcnac": ("glcnac", "o-glcnac", "o-glcnac glycosylation", "o-linked glycosylation"),
    "nglyco": ("nglyco", "n-linked glycosylation"),
    "nitrosyl": ("nitrosyl", "nitrosylation", "s-nitrosylation"),
    "palmitoyl": ("palmitoyl", "palmitoylation", "s-palmitoylation"),
    "hydroxyl": ("hydroxyl", "hydroxylation"),
    "succinyl": ("succinyl", "succinylation"),
    "sulfation": ("sulfation", "sulfo", "sulfonation"),
    "crotonyl": ("crotonyl", "crotonylation"),
    "malonyl": ("malonyl", "malonylation"),
    "neddyl": ("neddyl", "neddylation"),
    "citrullin": ("citrullin", "citrullination"),
    "adpribosyl": ("adpribosyl", "adp-ribosylation"),
    "carbonyl": ("carbonyl", "carbonylation"),
    "cleavage": ("cleavage", "proteolytic cleavage"),
}
_PTM = {alias: name for name, aliases in PTM_ALIASES.items() for alias in aliases}
RESIDUES = set("ACDEFGHIKLMNPQRSTVWY")
ACCESSION = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")
ACCESSION_IN_TEXT = re.compile(r"\b(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?\b")
ISOFORM = re.compile(r"^(?P<acc>.+)-(?P<iso>\d+)$")
SITE_TEXT = re.compile(r"^(?P<residue>[A-Z])(?P<position>\d+)$")


RULES_FORMAT = "ptmweave-id-rules/1"


def rules() -> dict:
    """The identifier rules of this version as plain data: what ``schema/id-rules-v1.json`` holds. Other tools test
    their own copy of the rules against that file. The patterns use only syntax common to Python, Rust and
    JavaScript regular expressions (no named groups)."""
    return {
        "format": RULES_FORMAT,
        "protein_id": "the UniProt accession of the canonical isoform, e.g. P04637",
        "accession": {
            "pattern": ACCESSION.pattern,
            "rule": "a text of this shape is an accession if it is in the mapping table, or if it is not a gene symbol "
                    "or synonym there; otherwise it is looked up as a gene (R3HDM1, P2RY12, H2BC11)",
        },
        "isoform": {
            "pattern": "^(.+)-([0-9]+)$",
            "groups": ["accession", "isoform number"],
            "rule": "a protein ACC-n is the protein ACC; a site on ACC-n, ACC-1 included, is not mapped (status "
                    "isoform): its position may not be on the canonical sequence",
        },
        "site_id": {
            "template": "{uniprot}-{residue}-{position}-{ptm}",
            "pattern": "^([^-]*)-([" + "".join(sorted(RESIDUES)) + "])-([0-9]+)-("
                       + "|".join(sorted(PTM_ALIASES)) + ")$",
            "groups": ["uniprot", "residue", "position", "ptm"],
            "example": "P04637-S-15-phospho",
        },
        "residues": "".join(sorted(RESIDUES)),
        "ptm": {
            "rule": "a spelling is compared lower-cased, with surrounding space removed",
            "names": {name: list(aliases) for name, aliases in PTM_ALIASES.items()},
        },
    }


def ptm_name(text) -> str | None:
    """The canonical PTM name for a source's spelling, or None if it is not known."""
    if text is None or (isinstance(text, float) and pd.isna(text)):
        return None
    return _PTM.get(str(text).strip().lower())


def isoform_site(protein) -> str | None:
    """Why a site on this protein name is not mapped, or None. A position on a numbered isoform refers to that
    isoform's sequence. ``-1`` is no exception: UniProt's canonical sequence can be another isoform."""
    text = "" if protein is None or (isinstance(protein, float) and pd.isna(protein)) else str(protein).strip()
    m = ISOFORM.match(text)
    if m and ACCESSION.match(m["acc"]):
        return f"site on isoform {text}: its position may not be on the canonical sequence"
    return None


def site_id(uniprot: str, residue: str, position: int, ptm: str) -> str:
    return f"{uniprot}-{residue}-{int(position)}-{ptm}"


def parse_id(node_id: str) -> dict:
    """Split a canonical id into its parts: kind, uniprot, residue, position, ptm."""
    parts = node_id.split("-")
    if len(parts) == 4:
        uniprot, residue, position, ptm = parts
        if residue in RESIDUES and position.isdigit() and ptm in PTM_ALIASES:
            return {"kind": "site", "uniprot": uniprot, "residue": residue, "position": int(position), "ptm": ptm}
    if len(parts) == 1:
        return {"kind": "protein", "uniprot": node_id, "residue": None, "position": None, "ptm": None}
    raise ValueError(f"not a canonical ptmweave id: {node_id!r}")


@dataclass
class Unmapped:
    entity: str
    reason: str

    def as_dict(self) -> dict:
        return {"entity": self.entity, "reason": self.reason}


@dataclass
class Resolver:
    """Maps protein names to UniProt accessions with one mapping table. Built with :meth:`from_table`."""

    accessions: set = field(default_factory=set)
    by_entry: dict = field(default_factory=dict)
    by_gene: dict = field(default_factory=dict)          # primary symbol (upper case) -> accessions
    by_synonym: dict = field(default_factory=dict)       # synonym (upper case) -> accessions
    gene_of: dict = field(default_factory=dict)          # accession -> primary symbol
    sequence_of: dict = field(default_factory=dict)      # accession -> canonical sequence, if the table has one

    @classmethod
    def from_table(cls, table: pd.DataFrame | None) -> Resolver:
        r = cls()
        if table is None:
            return r
        n = len(table)

        def col(name):
            return table[name].astype(object).tolist() if name in table else [None] * n

        split = re.compile(r"[\s;,]+").split
        for acc, entry, gene, syn, seq in zip(col("uniprot"), col("entry_name"), col("gene"), col("synonyms"),
                                              col("sequence")):
            acc = str(acc).strip()
            r.accessions.add(acc)
            if isinstance(entry, str) and entry:
                r.by_entry[entry.upper()] = acc
            if isinstance(gene, str) and gene:
                r.by_gene.setdefault(gene.upper(), set()).add(acc)
                r.gene_of[acc] = gene
            if isinstance(syn, str) and syn:
                for x in split(syn):
                    if x:
                        r.by_synonym.setdefault(x.upper(), set()).add(acc)
            if isinstance(seq, str) and seq:
                r.sequence_of[acc] = seq
        return r

    def protein(self, name) -> tuple[str | None, str | None]:
        """(accession, None) or (None, reason). Accepts an accession, an isoform, an entry name or a gene symbol."""
        if name is None or (isinstance(name, float) and pd.isna(name)) or not str(name).strip():
            return None, "empty identifier"
        text = str(name).strip()
        iso = ISOFORM.match(text)
        if iso and self._as_accession(iso["acc"]):
            text = iso["acc"]          # isoform of a protein: the protein is its canonical accession
        if self._as_accession(text):
            if self.accessions and text not in self.accessions:
                return None, "accession not in the mapping table (obsolete, secondary, or another species?)"
            return text, None
        up = text.upper()
        if up in self.by_entry:
            return self.by_entry[up], None
        hits = self.by_gene.get(up)
        if not hits:
            hits = self.by_synonym.get(up)
            if hits and len(hits) > 1:
                return None, f"ambiguous synonym: {', '.join(sorted(hits))}"
        if hits and len(hits) > 1:
            return None, f"ambiguous gene symbol: {', '.join(sorted(hits))}"
        if hits:
            return next(iter(hits)), None
        if not self.accessions:
            return None, "no mapping table (run `ptmweave fetch uniprot`, or pass a mapping file)"
        return None, "not found in the mapping table"

    def _as_accession(self, text: str) -> bool:
        """Whether ``text`` is read as an accession: it has the shape of one, and it is in the table or is not a gene
        symbol or synonym of it. Some symbols have that shape (R3HDM1, P2RY12, H2BC11); they are looked up as genes."""
        if not ACCESSION.match(text):
            return False
        if text in self.accessions or not self.accessions:
            return True
        up = text.upper()
        return up not in self.by_gene and up not in self.by_synonym

    def site(self, protein, residue, position, ptm) -> tuple[str | None, str | None]:
        """(site id, None) or (None, reason). A site on a numbered isoform (``ACC-1`` included) is not mapped: see
        :func:`isoform_site`."""
        why = isoform_site(protein)
        if why:
            return None, why
        acc, why = self.protein(protein)
        if acc is None:
            return None, why
        res = str(residue).strip().upper() if isinstance(residue, str) else None
        if not res or res not in RESIDUES:
            return None, f"residue {residue!r} is not a one-letter amino acid"
        try:
            pos = int(position)
        except (TypeError, ValueError):
            return None, f"position {position!r} is not an integer"
        if pos < 1:
            return None, f"position {pos} is not positive"
        name = ptm_name(ptm)
        if name is None:
            return None, f"PTM {ptm!r} is not known (see ptmweave.ids.PTM_ALIASES)"
        seq = self.sequence_of.get(acc)
        if seq is not None:
            if pos > len(seq):
                return None, f"position {pos} is beyond the canonical sequence of {acc} ({len(seq)} residues)"
            if seq[pos - 1] != res:
                return None, f"residue {res}{pos} does not match the canonical sequence of {acc} ({seq[pos - 1]}{pos})"
        return site_id(acc, res, pos, name), None
