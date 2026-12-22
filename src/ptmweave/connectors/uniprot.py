"""UniProt: the identifier mapping table (human reviewed entries) and canonical sequences.

Fetched from the UniProt REST API (stream endpoint, TSV, gzip); the release is read from the ``X-UniProt-Release``
response header. Licence: CC BY 4.0 (https://www.uniprot.org/help/license, read 2026-12-20)."""
from __future__ import annotations

import pandas as pd

from . import info, source_meta, validate_options

NAME = "uniprot"
FILE = "uniprot_human_reviewed.tsv.gz"
URL = "https://rest.uniprot.org/uniprotkb/stream"
PARAMS = {"query": "organism_id:9606 AND reviewed:true", "fields": "accession,id,gene_primary,gene_synonym,sequence",
          "format": "tsv", "compressed": "true"}
COLUMNS = {"Entry": "uniprot", "Entry Name": "entry_name", "Gene Names (primary)": "gene",
           "Gene Names (synonym)": "synonyms", "Sequence": "sequence"}


def meta(cache=None, **options) -> dict:
    return source_meta(NAME, cache)


def fetch(cache, **options) -> list[dict]:
    validate_options(NAME, options)
    return [cache.download(NAME, URL, FILE, params=PARAMS, licence=info(NAME)["licence"],
                           version_header="X-UniProt-Release")]


def read(cache, resolver=None, **options) -> pd.DataFrame:
    """The mapping table: uniprot, entry_name, gene, synonyms, sequence. An entry with several primary gene names
    keeps the first as ``gene`` and the others as synonyms."""
    validate_options(NAME, options)
    from ..index import table

    return table(cache, NAME, FILE, _parse)


def _parse(path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, compression="gzip")
    missing = set(COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(f"uniprot: the cached table lacks the columns {sorted(missing)}")
    df = df.rename(columns=COLUMNS)[list(COLUMNS.values())]
    genes = df["gene"].fillna("").str.split(r"\s*;\s*")
    df["gene"] = genes.str[0].replace("", None)
    extra = genes.str[1:].str.join(" ")
    df["synonyms"] = (df["synonyms"].fillna("") + " " + extra).str.strip().replace("", None)
    return df
