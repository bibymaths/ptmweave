"""UniProt isoform sequences: the canonical sequence and every manually reviewed isoform of the human reviewed entries.

Used only by ``map(..., isoforms="window")`` (#12); ``build`` never reads it. Fetched from the UniProt REST API (stream
endpoint, TSV, gzip) with ``includeIsoform=true``, which "Only applies to UniProtKB searches"
(https://www.uniprot.org/help/api_queries, last modified 2022-12-01, read 2026-12-24). The result has one row per
canonical entry, with the entry's ``Alternative products`` comment, and one row per other isoform (``ACC-n``). The
canonical sequence comes under the bare accession; the comment names the isoform it is (``IsoId=ACC-n;
Sequence=Displayed``), which then has no row of its own. Checked on 2026-12-24 (UniProt 2026_04): 20,429 canonical
and 22,131 isoform rows, the same ids and sequences as the "canonical and isoform" FASTA. Licence: CC BY 4.0."""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import pandas as pd

from . import info, source_meta, validate_options

NAME = "uniprot_isoforms"
FILE = "uniprot_human_reviewed_isoforms.tsv.gz"
URL = "https://rest.uniprot.org/uniprotkb/stream"
PARAMS = {"query": "organism_id:9606 AND reviewed:true", "fields": "accession,sequence,cc_alternative_products",
          "format": "tsv", "includeIsoform": "true", "compressed": "true"}
COLUMNS = {"Entry": "isoform", "Sequence": "sequence", "Alternative products (isoforms)": "alternative_products"}
_DISPLAYED = re.compile(r"IsoId=([^;]+); Sequence=Displayed")


def meta(cache=None, **options) -> dict:
    return source_meta(NAME, cache)


def fetch(cache, **options) -> list[dict]:
    validate_options(NAME, options)
    return [cache.download(NAME, URL, FILE, params=PARAMS, licence=info(NAME)["licence"],
                           version_header="X-UniProt-Release")]


def read(cache, resolver=None, **options) -> pd.DataFrame:
    """The table: ``isoform`` (``ACC`` for the canonical sequence, ``ACC-n`` for another isoform), ``sequence`` and
    ``displayed`` (on a canonical row: the isoform id(s) UniProt displays, that is, which isoform the canonical sequence
    is)."""
    validate_options(NAME, options)
    from ..index import table

    return table(cache, NAME, FILE, _parse)


def _parse(path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, compression="gzip", keep_default_na=False)
    missing = set(COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(f"uniprot_isoforms: the cached table lacks the columns {sorted(missing)}")
    df = df.rename(columns=COLUMNS)[list(COLUMNS.values())]
    df["displayed"] = [" ".join(x.strip() for m in _DISPLAYED.findall(text) for x in m.split(",")) or None
                       for text in df["alternative_products"]]
    return df[["isoform", "sequence", "displayed"]]


@dataclass
class Sequences:
    """Isoform sequences by id. ``sequence("ACC-n")`` is the sequence an ``ACC-n`` position refers to: its own row, or
    the canonical sequence when ``ACC-n`` is the displayed isoform. None when UniProt has neither."""

    canonical: dict = field(default_factory=dict)        # accession -> canonical sequence
    isoforms: dict = field(default_factory=dict)         # ACC-n -> sequence, for isoforms that are not displayed
    displayed: dict = field(default_factory=dict)        # ACC-n -> accession, for the displayed isoforms

    def sequence(self, isoform: str) -> str | None:
        if isoform in self.displayed:
            return self.canonical.get(self.displayed[isoform])
        return self.isoforms.get(isoform)


def sequences(cache) -> Sequences:
    out = Sequences()
    for iso, seq, disp in read(cache).itertuples(index=False):
        if "-" in iso:
            out.isoforms[iso] = seq
        else:
            out.canonical[iso] = seq
            for d in (disp if isinstance(disp, str) else "").split():
                out.displayed[d] = iso
    return out
