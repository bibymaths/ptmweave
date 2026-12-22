"""KiNet (formerly KinAce): human kinase-substrate interactions aggregated from PhosphoSitePlus, iPTMNet and EPSD.

**Opt-in, non-commercial.** ptmweave reads the dataset the KiNet paper itself names as its deposit (Sekar et al.
2024, npj Syst Biol Appl 10:113, "Data availability"): Zenodo record 10212986, ``KinAce.zip`` (2023-11-28), released
under CC BY 4.0. The live GitHub copy (GauravPandeyLab/KiNet) has no licence and is not used. The deposit's licence
cannot lift the terms of the resources it aggregates, all read 2026-12-20:

- PhosphoSitePlus: CC BY-NC-SA 3.0 (as recorded in OmniPath's resource table; phosphosite.org itself could not be read);
- iPTMNet: CC BY-NC-SA 4.0 (https://research.bioinformatics.udel.edu/iptmnet/license);
- EPSD: no licence stated; its pages say "All Rights Reserved". Rows whose primary source is EPSD are therefore left
  out unless ``include_unlicensed=True`` (counted either way), and a network with them is marked no-redistribution.

File: ``KinAce/data/ksi_source.csv`` inside the zip, columns ``Kinase, Substrate, Site, PrimarySource,
SecondarySource`` (UniProt accessions; site as ``S52``), checked on the downloaded file. The zip's md5 is checked
against the one Zenodo publishes.
"""
from __future__ import annotations

import hashlib
import io
import re
import zipfile

import pandas as pd

from . import info, require_enabled, source_meta, validate_options

NAME = "kinet"
INDEXABLE = True      # read() ignores sites and proteins
RECORD = "10212986"
URL = f"https://zenodo.org/records/{RECORD}/files/KinAce.zip?download=1"
FILE = "KinAce.zip"
MD5 = "9e84ecabe9e33c4700b1a0e582700acd"            # as published by Zenodo for this file
VERSION = "KinAce dataset 2023-11-28 (Zenodo record 10212986)"
MEMBER = "KinAce/data/ksi_source.csv"
COLUMNS = ["Kinase", "Substrate", "Site", "PrimarySource", "SecondarySource"]
# licence of each primary source, as read 2026-12-20 (see the module docstring); None: not stated
SOURCE_LICENCE = {"PhosphoSitePlus": "CC BY-NC-SA 3.0", "iPTMNet": "CC BY-NC-SA 4.0", "EPSD": None}
_SITE = re.compile(r"^([A-Z])(\d+)$")


def meta(cache=None, include_unlicensed: bool = False, **options) -> dict:
    m = source_meta(NAME, cache)
    if include_unlicensed:
        m["licence"] += "; include_unlicensed=True: also rows from EPSD, whose terms are not stated"
    return m


def fetch(cache, **options) -> list[dict]:
    validate_options(NAME, options)
    require_enabled(NAME)
    rec = cache.download(NAME, URL, FILE, licence=info(NAME)["licence"], version=VERSION)
    md5 = hashlib.md5(cache.path(NAME, FILE).read_bytes(), usedforsecurity=False).hexdigest()
    if md5 != MD5:
        raise ValueError(f"kinet: {FILE} has md5 {md5}, Zenodo publishes {MD5}; not the deposited file")
    return [rec]


def _table(cache) -> pd.DataFrame:
    with zipfile.ZipFile(cache.path(NAME, FILE)) as z:
        if MEMBER not in z.namelist():
            raise ValueError(f"kinet: {FILE} has no {MEMBER}")
        data = z.read(MEMBER)
    df = pd.read_csv(io.BytesIO(data), dtype=object, keep_default_na=False)
    if list(df.columns) != COLUMNS:
        raise ValueError(f"kinet: {MEMBER} has the columns {list(df.columns)}, expected {COLUMNS}")
    return df


def read(cache, resolver, sites=None, proteins=None, include_unlicensed: bool = False, **options) -> pd.DataFrame:
    """The interactions as format v1 ``enzyme->site`` edges (phosphorylation), plus source_gene and target_gene."""
    validate_options(NAME, options)
    require_enabled(NAME)
    version = (cache.record(NAME, FILE) or {}).get("version") or VERSION
    dropped: dict[str, int] = {}
    merged: dict[tuple, dict] = {}

    def drop(reason):
        dropped[reason] = dropped.get(reason, 0) + 1

    for kinase, substrate, site, primary, secondary in _table(cache).itertuples(index=False):
        primary, secondary = primary.strip(), secondary.strip()
        if primary not in SOURCE_LICENCE:
            drop(f"primary source {primary or '(none)'!r} is not one ptmweave has read the terms of")
            continue
        if SOURCE_LICENCE[primary] is None and not include_unlicensed:
            drop(f"primary source {primary} states no licence (include_unlicensed=False)")
            continue
        acc, why = resolver.protein(kinase)
        if acc is None:
            drop(f"kinase: {why}")
            continue
        m = _SITE.match(site.strip())
        if m is None:
            drop(f"site {site!r} is not of the form S52")
            continue
        sid, why = resolver.site(substrate, m[1], int(m[2]), "phospho")
        if sid is None:
            drop(f"substrate: {why}")
            continue
        e = merged.setdefault((acc, sid), {"primary": set(), "resources": set()})
        e["primary"].add(primary)
        e["resources"].update(x for x in (primary, secondary) if x)

    rows = []
    for (acc, sid), e in merged.items():
        target = sid.split("-", 1)[0]
        rows.append({
            "source_id": acc, "target_id": sid, "edge_type": "enzyme->site", "sign": 1, "score": None,
            "evidence_class": "curated", "source_db": NAME, "db_version": version, "reference": None,
            "licence": "; ".join(sorted(SOURCE_LICENCE[p] or f"{p}: licence not stated" for p in e["primary"])),
            "resources": ";".join(sorted(e["resources"])),
            "source_gene": resolver.gene_of.get(acc), "target_gene": resolver.gene_of.get(target),
        })
    cols = ["source_id", "target_id", "edge_type", "sign", "score", "evidence_class", "source_db", "db_version",
            "reference", "licence", "resources", "source_gene", "target_gene"]
    out = pd.DataFrame(rows, columns=cols).sort_values(["source_id", "target_id"], ignore_index=True)
    used = set().union(*(e["primary"] for e in merged.values())) if merged else set()
    out.attrs["dropped"] = dict(sorted(dropped.items()))
    out.attrs["licence_flags"] = {"non_commercial": True,
                                  "no_redistribution": any(SOURCE_LICENCE[p] is None for p in used)}
    return out
