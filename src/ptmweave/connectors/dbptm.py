"""dbPTM: experimentally reported PTM sites (kind "sites"). **Opt-in, non-commercial, not redistributed**: no licence
is stated; the owner decided on 2026-12-20 to use it for research only (see ``notes`` in sources.toml). It adds no
edges: a build reports which sites dbPTM has as experimentally reported, with their PMIDs, in the manifest.

Files (download page https://biomics.lab.nycu.edu.tw/dbPTM/download.php): one per PTM type,
``https://biomics.lab.nycu.edu.tw/dbPTM/download/experiment/<Type>.gz`` (the type name URL-encoded, e.g.
``N-linked%20Glycosylation.gz``). Each is a gzip-compressed tar with one member named like the type: tab-separated, no
header, six columns: UniProt entry name, UniProt accession, position (1-based), PTM type, PMIDs separated by ``;``, and
a 21-residue window centred on the site (``-`` padding at the termini). The residue is the window's centre. All species
are included; accessions not in the mapping table (human reviewed UniProt) are not used and are counted.
"""
from __future__ import annotations

import re
import tarfile
from collections import Counter
from urllib.parse import quote

import pandas as pd

from ..ids import ACCESSION_IN_TEXT
from . import info, require_enabled, source_meta, validate_options

NAME = "dbptm"
BASE_URL = "https://biomics.lab.nycu.edu.tw/dbPTM/download/experiment/"
TYPES = ("Phosphorylation",)       # the default for fetch and read
INDEXABLE = True                   # read() gives the same row for a site whatever sites/proteins it is passed
# dbPTM type -> ptmweave PTM name, for the types whose meaning is one ptmweave PTM. The 72 types were read from the
# download page on 2026-12-20; "Dephosphorylation" (the removal of a mark) and "O-linked Glycosylation" (wider than
# O-GlcNAc) are left out on purpose.
TYPE_PTM = {
    "ADP-ribosylation": "adpribosyl", "Acetylation": "acetyl", "Citrullination": "citrullin",
    "Crotonylation": "crotonyl", "Hydroxylation": "hydroxyl", "Malonylation": "malonyl", "Methylation": "methyl",
    "N-linked Glycosylation": "nglyco", "Neddylation": "neddyl", "Phosphorylation": "phospho",
    "S-nitrosylation": "nitrosyl", "S-palmitoylation": "palmitoyl", "Succinylation": "succinyl",
    "Sulfation": "sulfation", "Sumoylation": "sumo", "Ubiquitination": "ubiquitin",
}
PTM_TYPE = {v: k for k, v in TYPE_PTM.items()}


def types_for(ptms) -> list[str]:
    """The dbPTM files that hold sites of these ptmweave PTMs (PTMs dbPTM has no file for are left out)."""
    return sorted({PTM_TYPE[p] for p in ptms if p in PTM_TYPE})


def _types(types) -> list[str]:
    found = [types] if isinstance(types, str) else list(types or TYPES)
    bad = [t for t in found if t not in TYPE_PTM]
    if bad:
        raise ValueError(f"dbptm: types {bad} are not ones ptmweave maps; known: {', '.join(TYPE_PTM)}")
    return sorted(found)
WINDOW = 21
COLUMNS = ["id", "uniprot", "residue", "position", "ptm", "reference"]


def url(ptm_type: str) -> str:
    return BASE_URL + quote(f"{ptm_type}.gz")


def file(ptm_type: str) -> str:
    """The cached file name of one PTM type."""
    return ptm_type.replace(" ", "_") + ".tar.gz"


def meta(cache=None, **options) -> dict:
    return source_meta(NAME, cache)


def fetch(cache, types=TYPES, **options) -> list[dict]:
    validate_options(NAME, options)
    require_enabled(NAME)
    return [cache.download(NAME, url(t), file(t), licence=info(NAME)["licence"], version_header="Last-Modified")
            for t in _types(types)]


def _reason_key(why: str) -> str:
    """A reason without its row-specific parts, so that the counts stay few."""
    why = ACCESSION_IN_TEXT.sub("<accession>", why)          # before the digits, which an accession also has
    return re.sub(r"\d+", "n", re.sub(r"'[^']*'", "'…'", why))


def _rows(path):
    with tarfile.open(path, mode="r|gz") as tar:
        for member in tar:
            if not member.isfile():
                continue
            with tar.extractfile(member) as raw:   # a stream: read in order, no seeking
                for line in raw:
                    yield line.decode("utf-8", errors="replace")


def read(cache, resolver, sites=None, proteins=None, types=TYPES, **options) -> pd.DataFrame:
    """The cached sites: id, uniprot, residue, position, ptm, reference. Rows not used are counted by reason in
    ``attrs["dropped"]``. With ``proteins``, only sites on those accessions are kept (the others are counted)."""
    validate_options(NAME, options)
    require_enabled(NAME)
    wanted = set(proteins) if proteins is not None else None
    out, dropped = {}, Counter()
    for t in _types(types):
        for line in _rows(cache.path(NAME, file(t))):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) != 6:
                dropped["not 6 tab-separated columns"] += 1
                continue
            _entry, acc, position, kind, pmids, window = (p.strip() for p in parts)
            ptm = TYPE_PTM.get(kind)
            if ptm is None or kind != t:
                dropped[f"PTM type {kind!r} in the file of {t!r}"] += 1
                continue
            if len(window) != WINDOW:
                dropped[f"sequence window is not {WINDOW} residues"] += 1
                continue
            sid, why = resolver.site(acc, window[WINDOW // 2], position, ptm)
            if sid is None:
                dropped[_reason_key(why)] += 1
                continue
            uniprot = sid.split("-")[0]
            if wanted is not None and uniprot not in wanted:
                dropped["protein not among the requested proteins"] += 1
                continue
            refs = {f"PMID:{p.strip()}" for p in pmids.split(";") if p.strip().isdigit()}
            if sid in out:
                dropped["duplicate site (references merged)"] += 1
                out[sid] |= refs
            else:
                out[sid] = refs
    rows = []
    for sid, refs in sorted(out.items()):
        acc, residue, pos, ptm = sid.split("-")
        rows.append({"id": sid, "uniprot": acc, "residue": residue, "position": int(pos), "ptm": ptm,
                     "reference": ";".join(sorted(refs, key=lambda r: int(r[5:]))) or None})
    df = pd.DataFrame(rows, columns=COLUMNS)
    df.attrs["dropped"] = dict(dropped)
    return df
