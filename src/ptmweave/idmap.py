"""Map a user's entities to canonical ids, one output row per input row, so that the tools of the ecosystem resolve ids
once and the same way. An ambiguous or unknown name gets no accession; nothing is guessed."""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from .build import INPUT_COLUMNS, _cell, _ensure_cached, _read_entities, _separator, load_resolver
from .cache import Cache
from .ids import ISOFORM, RESIDUES, isoform_site, ptm_name, site_id

COLUMNS = ["input_row", "input", "id", "accession", "gene", "residue", "position", "ptm", "status", "reason"]
STATUSES = ("ok", "unknown", "isoform", "ambiguous_gene", "residue_mismatch")
# isoforms="window" (#12): one more status and two more columns, only with the option.
WINDOW_STATUSES = (*STATUSES, "mapped_from_isoform")
SOURCE_COLUMNS = ["source_accession", "source_position"]
ISOFORM_MODES = ("window",)
HALF_WINDOW = 7                    # residues on each side of the site: a 15-residue window, padded with "-"
_PEPTIDE = re.compile(r"[A-Za-z]+")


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

    on_isoform = isoform_site(name)
    accession, why = resolver.protein(name)
    is_site = bool(residue or position or ptm)
    if on_isoform and is_site:
        return refuse(on_isoform)
    if accession is None:
        return refuse(why)
    conflict = _conflict(resolver, accession, gene) if name != gene else None
    if conflict:
        return refuse(conflict, "unknown")
    out.update(accession=accession, gene=resolver.gene_of.get(accession))
    if not is_site:
        out["id"] = accession
        if on_isoform:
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


def _window(sequence: str, position: int) -> str:
    pad = "-" * HALF_WINDOW + sequence + "-" * HALF_WINDOW
    return pad[position - 1:position + 2 * HALF_WINDOW]


def _found(window: str, sequence: str) -> list[int]:
    """The 1-based positions of the canonical residues whose window is ``window``."""
    pad = "-" * HALF_WINDOW + sequence + "-" * HALF_WINDOW
    return [m.start() + 1 for m in re.finditer(f"(?={re.escape(window)})", pad)]


def _by_window(row: dict, out: dict, resolver, isoforms, peptides: bool) -> tuple[dict | None, str | None]:
    """For a site that stays ``isoform`` without the option: (the row as mapped, None), or (None, why not)."""
    name = _cell(row, "uniprot") or _cell(row, "protein") or _cell(row, "gene")
    residue, position, ptm = out["residue"], out["position"], ptm_name(out["ptm"])
    if residue not in RESIDUES or position is None or ptm is None:
        return None, None                                   # not a complete site: the reason without the option
    iso = ISOFORM.match(name)
    accession, why = resolver.protein(name)
    if accession is None:
        return None, f"site on isoform {name}: {why}"
    conflict = _conflict(resolver, accession, _cell(row, "gene"))
    if conflict:
        return None, f"site on isoform {name}: {conflict}"
    isoform = f"{accession}-{iso['iso']}"
    canonical = resolver.sequence_of.get(accession)
    if canonical is None:
        return None, f"site on isoform {name}: the mapping table has no canonical sequence for {accession}"
    theirs = isoforms.canonical.get(accession)
    if theirs is not None and theirs != canonical:
        return None, (f"site on isoform {name}: UniProt's isoform table has another canonical sequence of {accession}; "
                      "it differs from the mapping table's (another release? fetch uniprot and uniprot_isoforms again)")
    sequence = isoforms.sequence(isoform)
    if sequence is None:
        return None, f"site on isoform {name}: UniProt's isoform table has no sequence for {isoform}"
    if position > len(sequence):
        return None, f"site on isoform {name}: position {position} is beyond {isoform} ({len(sequence)} residues)"
    if sequence[position - 1] != residue:
        return None, (f"site on isoform {name}: residue {residue}{position} is not on {isoform} "
                      f"({sequence[position - 1]}{position})")
    window = _window(sequence, position)
    found = _found(window, canonical)
    if not found:
        return None, f"site on isoform {name}: its window {window} does not occur in the canonical sequence of {accession}"
    if len(found) > 1:
        return None, (f"site on isoform {name}: its window {window} occurs {len(found)} times in the canonical sequence "
                      f"of {accession}")
    if peptides:
        text = _cell(row, "peptide")
        if text is None:
            return None, f"site on isoform {name}: no peptide given (with a peptide column, every isoform site needs one)"
        for p in (x.strip() for x in text.split(";")):
            if not _PEPTIDE.fullmatch(p):
                return None, f"site on isoform {name}: peptide {p!r} is not a sequence of amino acid letters"
            if p.upper() not in canonical:
                return None, (f"site on isoform {name}: peptide {p.upper()} does not occur in the canonical sequence "
                              f"of {accession}; it may be from the isoform only")
    sid, why = resolver.site(accession, residue, found[0], ptm)
    if sid is None:                                         # cannot happen: the window's centre is the residue
        return None, f"site on isoform {name}: {why}"
    mapped = {**out, "id": sid, "accession": accession, "gene": resolver.gene_of.get(accession), "position": found[0],
              "ptm": ptm, "status": "mapped_from_isoform",
              "reason": f"the window of {isoform} {residue}{position} occurs once in the canonical sequence, at "
                        f"{residue}{found[0]}"}
    return mapped, None


def _one_id_each(rows: list[dict], before: dict) -> None:
    """Two rows, one id (owner's decision of 2026-12-24). A row on the canonical sequence keeps its id, and an isoform
    row that reaches it is not mapped. Isoform rows that share an id, with no canonical row, are none mapped: none can
    be chosen. The same isoform site given twice is one site. Every row stays, with the reason."""
    by_id: dict[str, list[dict]] = {}
    for r in rows:
        if r["status"] in ("ok", "mapped_from_isoform"):
            by_id.setdefault(r["id"], []).append(r)
    for sid, group in by_id.items():
        carried = [r for r in group if r["status"] == "mapped_from_isoform"]
        if not carried:
            continue
        direct = [r for r in group if r["status"] == "ok"]
        sites = {(r["source_accession"].upper(), r["source_position"]) for r in carried}
        if not direct and len(sites) == 1:
            continue
        for r in carried:
            if direct:
                why = (f"its window maps to {sid}, which input row {direct[0]['input_row']} has on the canonical "
                       "sequence: not mapped")
            else:
                others = ", ".join(str(o["input_row"]) for o in carried if o is not r)
                why = f"its window maps to {sid}, as does input row {others}: none of them is mapped"
            r.update({**before[r["input_row"]], "reason": f"site on isoform {r['source_accession']}: {why}"})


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
                 offline: bool = False, isoforms: str | None = None) -> pd.DataFrame:
    """Canonical ids for a table of entities (a path to CSV/TSV, or a DataFrame). Exported as ``ptmweave.map``.

    Input columns: ``uniprot``, ``protein`` or ``gene``; for a site ``residue``, ``position`` and ``ptm``, or ``site``
    such as ``S15`` with ``ptm``. Any other column is an error, except the ``key`` column.

    ``key`` names an input column of your own (a row or sample id). It is the first output column, under its own name
    and with its values as written, so that you can join on it instead of on row order. It may not be empty; it need
    not be unique.

    One row per input row, in input order, with the columns ``input_row`` (from 1), ``input``, ``id``, ``accession``,
    ``gene``, ``residue``, ``position``, ``ptm``, ``status`` and ``reason``. ``status`` is ``ok``, ``unknown``,
    ``isoform``, ``ambiguous_gene`` or ``residue_mismatch``; ``id`` is filled only when it is ``ok``.

    ``isoforms="window"`` (opt-in) maps a site on a numbered isoform (``ACC-n``, ``ACC-1`` included) when the 15
    residues around it in the isoform's sequence occur exactly once in the canonical sequence: it gets the id at that
    position and the status ``mapped_from_isoform``. Two more columns, ``source_accession`` and ``source_position``,
    keep the isoform and position as given. A site whose window differs or repeats stays ``isoform``, with the reason.
    If two rows reach one id, a row on the canonical sequence keeps it, and isoform rows that share one with no
    canonical row are none mapped. The isoform sequences are UniProt's (source ``uniprot_isoforms``). With this
    option the input may have a ``peptide`` column (several peptides separated by ``;``): an isoform site then maps
    only if every one of its peptides occurs in the canonical sequence. Without the option, nothing changes."""
    if isoforms is not None and isoforms not in ISOFORM_MODES:
        raise ValueError(f"isoforms={isoforms!r}; known: {', '.join(ISOFORM_MODES)} (default: not mapped)")
    cache = cache if isinstance(cache, Cache) else Cache(cache, offline=offline)
    name, values = _key_column(entities, key) if key is not None else (None, None)
    df, _ = _read_entities(entities)
    if name is not None:
        df = df.drop(columns=name.lower())
    known = (*INPUT_COLUMNS, "peptide") if isoforms else INPUT_COLUMNS
    extra = [c for c in df.columns if c not in known]
    if extra:
        hint = " (peptide is read only with isoforms='window')" if "peptide" in extra else ""
        raise ValueError(f"unknown column(s) {', '.join(extra)}; known: {', '.join(known)}{hint}")
    if not {"uniprot", "gene", "protein"} & set(df.columns):
        raise ValueError("the entity table needs a column uniprot, gene or protein")
    resolver = load_resolver(cache, mapping)[0]
    records = df.to_dict("records")
    rows = [{"input_row": i, **_map_row(r, resolver)} for i, r in enumerate(records, 1)]
    columns = COLUMNS
    if isoforms:
        from .connectors import module

        mod = module("uniprot_isoforms")
        _ensure_cached(cache, "uniprot_isoforms", mod)
        sequences = mod.sequences(cache)
        before = {}
        for row, out in zip(records, rows):
            given = _cell(row, "uniprot") or _cell(row, "protein") or _cell(row, "gene")
            on_isoform = given is not None and isoform_site(given) is not None
            out["source_accession"] = given if on_isoform else None
            out["source_position"] = out["position"] if on_isoform and out["status"] == "isoform" else None
            if on_isoform and out["status"] == "isoform":
                before[out["input_row"]] = dict(out)
                mapped, why = _by_window(row, out, resolver, sequences, "peptide" in df.columns)
                if mapped is not None:
                    out.update(mapped)
                elif why:
                    out["reason"] = why
                    before[out["input_row"]]["reason"] = why
        _one_id_each(rows, before)
        columns = COLUMNS + SOURCE_COLUMNS
    out = pd.DataFrame(rows, columns=columns)
    out["position"] = pd.array(out["position"], dtype="Int64")
    if isoforms:
        out["source_position"] = pd.array(out["source_position"], dtype="Int64")
    if name is not None:
        out.insert(0, name, values)
    return out
