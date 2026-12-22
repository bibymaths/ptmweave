"""PTMcode 2: functional associations between PTMs, within proteins and between interacting proteins.

Two gzip TSV files from https://ptmcode.embl.de/data.cgi (read 2026-12-20). Each starts with ``##`` comment lines (the
first names the release, e.g. "Sept 17, 2014; PTMcode v2"), a blank line, and the column header as a ``##`` line.
Licence: CC BY-NC-SA 3.0 ("For commercial use, please contact biobyte solutions GmbH"), so the source is opt-in.

Mapping to format v1 (ptmweave's own choices, not statements of PTMcode):

- every association is an undirected ``ptm<->ptm`` edge, sign 0, no score (PTMcode gives no combined association
  score; rRCS is a per-residue conservation percentile and is not used);
- evidence class from the 0/1 evidence flags, strongest wins: Manual -> curated; Structure_distance or same_residue
  (competition) -> predicted; Coevolution -> co-evolution. A row with no flag set is not used;
- only ``Species == "Homo sapiens"``; human protein ids are gene symbols, resolved with the UniProt table;
- rows with a propagated PTM (a site transferred from an experimentally verified PTM in an ortholog) are not used
  unless ``include_propagated=True``;
- each pair is listed in both orders; it is stored once, with ``source_id < target_id``.
"""
from __future__ import annotations

import gzip
import re

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
from pyarrow import csv as pacsv

from ..network import EDGE_COLUMNS
from . import info, source_meta, validate_options

NAME = "ptmcode"
INDEXABLE = True      # proteins only skips rows early; the rows kept for an entity do not depend on it
BASE = "https://ptmcode.embl.de/data/"
FILES = {"within": "PTMcode2_associations_within_proteins.txt.gz",
         "between": "PTMcode2_associations_between_proteins.txt.gz"}
URLS = {k: BASE + f for k, f in FILES.items()}
SPECIES = "Homo sapiens"

WITHIN_COLUMNS = ["Protein", "Species", "PTM1", "Residue1", "rRCS1", "Propagated1", "PTM2", "Residue2", "rRCS2",
                  "Propagated2", "Coevolution_evidence", "same_residue(competition)_evidence", "Manual_evidence",
                  "Structure_distance_evidence"]
BETWEEN_COLUMNS = ["Protein1", "Protein2", "Species", "PTM1", "Residue1", "rRCS1", "Propagated1", "PTM2", "Residue2",
                   "rRCS2", "Propagated2", "Coevolution_evidence", "Manual_evidence", "Structure_distance_evidence"]
COLUMNS = {"within": WITHIN_COLUMNS, "between": BETWEEN_COLUMNS}
EVIDENCE_RANK = {"curated": 0, "predicted": 1, "co-evolution": 2}
_RESIDUE = re.compile(r"^([A-Za-z])(\d+)$")
_VERSION = re.compile(r"PTMcode v\d", re.IGNORECASE)


def _files(files) -> list[str]:
    files = ["within", "between"] if files is None else [files] if isinstance(files, str) else list(files)
    bad = [f for f in files if f not in FILES]
    if bad or not files:
        raise ValueError(f"ptmcode: files={files!r}; choose from {list(FILES)}")
    return files


def _header(path) -> tuple[str | None, list[str], int]:
    """(release text, column names, number of lines before the first data row) of a PTMcode file."""
    version, columns, skip = None, None, 0
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            text = line.rstrip("\r\n")
            if text and not text.startswith("#"):
                break
            skip += 1
            body = text.lstrip("#").strip()
            if "\t" in body:
                columns = [c.strip() for c in body.split("\t")]
            elif version is None and _VERSION.search(body):
                version = "; ".join(p.strip() for p in body.split(";")[:2])
    if columns is None:
        raise ValueError(f"ptmcode: no '## column' header line in {path}")
    return version, columns, skip


def meta(cache=None, **options) -> dict:
    return source_meta(NAME, cache)


def fetch(cache, files=None, **options) -> list[dict]:
    """Download the association files. The version is the release named in the file's first comment line
    (e.g. "Sept 17, 2014; PTMcode v2"), otherwise the Last-Modified header."""
    validate_options(NAME, options)
    licence = info(NAME)["licence"]
    records = []
    for key in _files(files):
        rec = cache.download(NAME, URLS[key], FILES[key], licence=licence)
        version, _, _ = _header(cache.folder(NAME) / FILES[key])
        version = version or rec.get("last-modified")
        if version != rec.get("version"):
            extra = {k: rec[k] for k in ("last-modified", "etag") if k in rec}
            rec = cache.add(NAME, FILES[key], url=rec["url"], licence=licence, version=version, **extra)
        records.append(rec)
    return records


def _reason(why: str) -> str:
    """A resolver reason without the per-site details, so that the counts stay readable."""
    if "does not match the canonical sequence" in why:
        return "site residue does not match the canonical UniProt sequence"
    if "beyond the canonical sequence" in why:
        return "site position beyond the canonical UniProt sequence"
    if why.startswith("ambiguous gene symbol"):
        return "ambiguous gene symbol"
    if why.startswith("ambiguous synonym"):
        return "ambiguous synonym"
    return why


def read(cache, resolver, sites=None, proteins=None, files=None, include_propagated: bool = False,
         **options) -> pd.DataFrame:
    """The human associations as format v1 ``ptm<->ptm`` edges (plus ``source_gene`` and ``target_gene``).

    ``files``: ``["within", "between"]`` (default) or one of them. ``include_propagated``: also use associations in
    which a PTM was propagated from an ortholog (default False). ``proteins``: if given, rows whose two proteins are
    not both among them are skipped (the build would drop them). Rows not used are counted by reason in
    ``df.attrs["dropped"]``."""
    validate_options(NAME, options)
    wanted = set(proteins) if proteins is not None else None
    licence = info(NAME)["licence"]
    dropped: dict[str, int] = {}
    protein_cache: dict[str, tuple] = {}
    site_cache: dict[tuple, tuple] = {}

    def drop(reason: str, n: int):
        if n:
            dropped[reason] = dropped.get(reason, 0) + int(n)

    def protein(gene):
        if gene not in protein_cache:
            protein_cache[gene] = resolver.protein(gene)
        return protein_cache[gene]

    def site(gene, residue, ptm):
        key = (gene, residue, ptm)
        if key not in site_cache:
            m = _RESIDUE.match(residue.strip())
            if m is None:
                site_cache[key] = (None, f"residue {residue!r} is not of the form S379")
            else:
                sid, why = resolver.site(gene, m[1].upper(), int(m[2]), ptm.strip())
                site_cache[key] = (sid, None if sid else _reason(why))
        return site_cache[key]

    frames = []
    for key in _files(files):
        path = cache.path(NAME, FILES[key])
        rec = cache.record(NAME, FILES[key]) or {}
        version, columns, skip = _header(path)
        version = rec.get("version") or version
        if columns != COLUMNS[key]:
            raise ValueError(f"ptmcode: {FILES[key]} has the columns {columns}, expected {COLUMNS[key]}")
        g1, g2 = ("Protein", "Protein") if key == "within" else ("Protein1", "Protein2")
        malformed: list[int] = []
        reader = pacsv.open_csv(
            pa.input_stream(str(path), compression="gzip"),
            read_options=pacsv.ReadOptions(column_names=columns, skip_rows=skip, block_size=32 << 20),
            parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False,
                                             invalid_row_handler=lambda row, seen=malformed: seen.append(1) or "skip"),
            convert_options=pacsv.ConvertOptions(column_types={col: pa.string() for col in columns}))
        for batch in reader:
            is_human = pc.fill_null(pc.equal(batch.column("Species"), SPECIES), False)
            n_human = pc.sum(is_human).as_py() or 0
            drop(f"species other than {SPECIES}", batch.num_rows - n_human)
            if not n_human:
                continue
            c = pa.Table.from_batches([batch]).filter(is_human).to_pandas()
            flag = {col: c[col].str.strip() == "1" for col in
                    ("Manual_evidence", "Structure_distance_evidence", "Coevolution_evidence",
                     "same_residue(competition)_evidence", "Propagated1", "Propagated2") if col in c}
            same = flag.get("same_residue(competition)_evidence", pd.Series(False, index=c.index))
            evidence = pd.Series(np.select(
                [flag["Manual_evidence"], flag["Structure_distance_evidence"] | same, flag["Coevolution_evidence"]],
                ["curated", "predicted", "co-evolution"], default=""), index=c.index)
            none = evidence == ""
            drop("no evidence flag set", none.sum())
            propagated = (flag["Propagated1"] | flag["Propagated2"]) & ~none
            if not include_propagated:
                drop("propagated PTM (from an ortholog; include_propagated=False)", propagated.sum())
                keep = ~none & ~propagated
            else:
                keep = ~none
            c, evidence = c[keep], evidence[keep]
            if c.empty:
                continue
            # proteins: each distinct name is resolved once, then mapped column-wise
            for g in pd.unique(pd.concat([c[g1], c[g2]])):
                protein(g)
            acc_of = {g: v[0] for g, v in protein_cache.items()}
            why_of = {g: v[1] for g, v in protein_cache.items()}
            a1, a2 = c[g1].map(acc_of), c[g2].map(acc_of)
            bad = a1.isna() | a2.isna()
            if bad.any():
                why = c[g1].map(why_of).where(a1.isna(), c[g2].map(why_of))[bad]
                for reason, n in why.map(_reason).value_counts().items():
                    drop(f"protein not resolved: {reason}", n)
            ok = ~bad
            if wanted is not None:
                outside = ok & ~(a1.isin(wanted) & a2.isin(wanted))
                drop("outside the requested proteins", outside.sum())
                ok &= ~outside
            c, evidence, a1, a2 = c[ok], evidence[ok], a1[ok], a2[ok]
            if c.empty:
                continue
            # sites, likewise
            k1 = c[g1] + "\t" + c["Residue1"] + "\t" + c["PTM1"]
            k2 = c[g2] + "\t" + c["Residue2"] + "\t" + c["PTM2"]
            for k in pd.unique(pd.concat([k1, k2])):
                site(*k.split("\t"))
            sid_of = {"\t".join(k): v[0] for k, v in site_cache.items()}
            swhy_of = {"\t".join(k): v[1] for k, v in site_cache.items()}
            s1, s2 = k1.map(sid_of), k2.map(sid_of)
            bad = s1.isna() | s2.isna()
            if bad.any():
                why = k1.map(swhy_of).where(s1.isna(), k2.map(swhy_of))[bad]
                for reason, n in why.value_counts().items():
                    drop(f"site not resolved: {reason}", n)
            same_id = ~bad & (s1 == s2)
            drop("both PTMs map to the same site id", same_id.sum())
            ok = ~bad & ~same_id
            if not ok.any():
                continue
            c, evidence, a1, a2, s1, s2 = c[ok], evidence[ok], a1[ok], a2[ok], s1[ok], s2[ok]
            n1 = a1.map(resolver.gene_of).fillna(c[g1])
            n2 = a2.map(resolver.gene_of).fillna(c[g2])
            swap = (s1 > s2).to_numpy()
            f = pd.DataFrame({
                "source_id": np.where(swap, s2, s1), "target_id": np.where(swap, s1, s2),
                "source_gene": np.where(swap, n2, n1), "target_gene": np.where(swap, n1, n2),
                "evidence_class": evidence.to_numpy()})
            f["db_version"] = version
            frames.append(f)
        drop("malformed line", len(malformed))

    cols = [*EDGE_COLUMNS, "source_gene", "target_gene"]
    if not frames:
        out = pd.DataFrame(columns=cols)
    else:
        out = pd.concat(frames, ignore_index=True)
        out["_rank"] = out["evidence_class"].map(EVIDENCE_RANK)
        n = len(out)
        out = (out.sort_values(["source_id", "target_id", "_rank"], kind="stable")
                  .drop_duplicates(["source_id", "target_id"]).drop(columns="_rank").reset_index(drop=True))
        drop("duplicate pair (both orders, or listed again)", n - len(out))
        out["edge_type"] = "ptm<->ptm"
        out["sign"] = 0
        out["score"] = None
        out["source_db"] = NAME
        out["reference"] = None
        out["licence"] = licence
        out = out[cols]
    out.attrs["dropped"] = dropped
    return out
