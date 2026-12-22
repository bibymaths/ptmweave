"""Map a user's entities to canonical ids, one output row per input row, so that the tools of the ecosystem resolve ids
once and the same way. An ambiguous or unknown name gets no accession; nothing is guessed."""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from .build import _cell, _read_entities, _separator, load_resolver
from .cache import Cache
from .ids import ACCESSION, ISOFORM, ptm_name, site_id

INPUT_COLUMNS = ("uniprot", "protein", "gene", "residue", "position", "ptm", "site")
COLUMNS = ["input_row", "input", "id", "accession", "gene", "residue", "position", "ptm", "status", "reason"]
STATUSES = ("ok", "unknown", "isoform", "ambiguous_gene", "residue_mismatch")


def _status(reason: str) -> str:
    """The status of a resolver's refusal."""
    if reason.startswith("ambiguous"):
        return "ambiguous_gene"
    if reason.startswith("site on isoform"):
        return "isoform"
    if "canonical sequence of" in reason:
        return "residue_mismatch"
    return "unknown"


def _conflict(resolver, accession: str, gene: str | None) -> str | None:
    """Why a gene column contradicts the row's accession, or None. A symbol the table does not know is no conflict."""
    if not gene:
        return None
    hits = resolver.by_gene.get(gene.upper(), set()) | resolver.by_synonym.get(gene.upper(), set())
    if hits and accession not in hits:
        return f"gene {gene} names {', '.join(sorted(hits))}, not {accession}"
    return None


def _map_row(row: dict, resolver) -> dict:
    accession_text, gene = _cell(row, "uniprot"), _cell(row, "gene")
    name = accession_text or _cell(row, "protein") or gene
    residue, position, ptm = _cell(row, "residue"), _cell(row, "position"), _cell(row, "ptm")
    site_text = _cell(row, "site")
    if site_text and not residue:
        m = re.fullmatch(r"([A-Za-z])(\d+)", site_text)
        residue, position = (m[1], m[2]) if m else (site_text, position)
    residue = residue.upper() if residue else None
    label = " ".join(x for x in (name, f"{residue or ''}{position or ''}", ptm) if x)
    out = {"input": label, "id": None, "accession": None, "gene": None, "residue": residue,
           "position": int(position) if position and position.isdigit() else None, "ptm": ptm_name(ptm) or ptm,
           "status": "ok", "reason": None}

    def refuse(reason, status=None):
        out.update(status=status or _status(reason), reason=reason)
        return out

    iso = ISOFORM.match(name or "")
    isoform = bool(iso and ACCESSION.match(iso["acc"]))
    accession, why = resolver.protein(name)
    is_site = bool(residue or position or ptm)
    if isoform and is_site and iso["iso"] != "1":
        return refuse(f"site on isoform {name}: its position is not on the canonical sequence")
    if accession is None:
        return refuse(why)
    conflict = _conflict(resolver, accession, gene) if name != gene else None
    if conflict:
        return refuse(conflict, "unknown")
    out.update(accession=accession, gene=resolver.gene_of.get(accession))
    if not is_site:
        out["id"] = accession
        if isoform:
            out["reason"] = f"isoform {name} mapped to its protein {accession}"
        return out
    if not (residue and position):
        return refuse("a site needs a residue and a position")
    if ptm is None:
        return refuse("site without a ptm value")
    sid, why = resolver.site(accession, residue, position, ptm)
    if sid is None:
        return refuse(why)
    out.update(id=sid, position=int(position), ptm=ptm_name(ptm))
    if resolver.sequence_of.get(accession) is None:
        out["reason"] = f"residue not checked: the mapping table has no sequence for {accession}"
    assert sid == site_id(accession, residue, int(position), out["ptm"])
    return out


def _key_column(entities, key: str) -> tuple[str, list]:
    """(the key column's name as written, its values as written)."""
    if key.strip().lower() in (*INPUT_COLUMNS, *COLUMNS):
        raise ValueError(f"column {key!r} cannot be the key: it is an input or output column of map")
    if isinstance(entities, pd.DataFrame):
        table = entities
    else:
        path = Path(entities)
        table = pd.read_csv(path, sep=_separator(path), dtype=str, keep_default_na=False)   # "NA" is a key, not a gap
    found = [c for c in table.columns if str(c).strip().lower() == key.strip().lower()]
    if not found:
        raise ValueError(f"the entity table has no column {key!r} (the key)")
    values = table[found[0]].tolist()
    empty = [i for i, v in enumerate(values, 1) if pd.isna(v) or not str(v).strip()]
    if empty:
        raise ValueError(f"the key column {key!r} is empty in row(s) {', '.join(map(str, empty[:10]))}")
    return str(found[0]).strip(), values


def map_entities(entities, *, key: str | None = None, mapping=None, cache: Cache | str | Path | None = None,
                 offline: bool = False) -> pd.DataFrame:
    """Canonical ids for a table of entities (a path to CSV/TSV, or a DataFrame). Exported as ``ptmweave.map``.

    Input columns: ``uniprot``, ``protein`` or ``gene``; for a site ``residue``, ``position`` and ``ptm``, or ``site``
    such as ``S15`` with ``ptm``. Any other column is an error, except the ``key`` column.

    ``key`` names an input column of your own (a row or sample id). It is the first output column, under its own name
    and with its values as written, so that you can join on it instead of on row order. It may not be empty; it need
    not be unique.

    One row per input row, in input order, with the columns ``input_row`` (from 1), ``input``, ``id``, ``accession``,
    ``gene``, ``residue``, ``position``, ``ptm``, ``status`` and ``reason``. ``status`` is ``ok``, ``unknown``,
    ``isoform``, ``ambiguous_gene`` or ``residue_mismatch``; ``id`` is filled only when it is ``ok``."""
    cache = cache if isinstance(cache, Cache) else Cache(cache, offline=offline)
    name, values = _key_column(entities, key) if key is not None else (None, None)
    df, _ = _read_entities(entities)
    if name is not None:
        df = df.drop(columns=name.lower())
    extra = [c for c in df.columns if c not in INPUT_COLUMNS]
    if extra:
        raise ValueError(f"unknown column(s) {', '.join(extra)}; known: {', '.join(INPUT_COLUMNS)}")
    if not {"uniprot", "gene", "protein"} & set(df.columns):
        raise ValueError("the entity table needs a column uniprot, gene or protein")
    resolver = load_resolver(cache, mapping)[0]
    rows = [{"input_row": i, **_map_row(r, resolver)} for i, r in enumerate(df.to_dict("records"), 1)]
    out = pd.DataFrame(rows, columns=COLUMNS)
    out["position"] = pd.array(out["position"], dtype="Int64")
    if name is not None:
        out.insert(0, name, values)
    return out
