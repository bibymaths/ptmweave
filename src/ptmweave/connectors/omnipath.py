"""OmniPath: enzyme-substrate relations (``enzsub``), TF-target relations (CollecTRI) and post-translational
signalling interactions (the ``omnipath`` dataset), from the OmniPath web service (TSV with a header line).

OmniPath has no licence of its own: "each original resource carries over its license" (https://omnipathdb.org/, read
2026-12-20). The licence of every resource is read from ``/resources?format=json`` and applied row by row, because the
service's ``license`` parameter did not filter rows on 2026-12-20. Option ``licence``:

- ``"commercial"`` (default): a row is kept only if at least one of its resources has purpose ``commercial``, and only
  those resources' names and references stay in the row;
- ``"academic"`` (opt-in, non-commercial): every row is kept, with all its resources; resources whose licence is
  composite or unknown are kept and listed in ``df.attrs["unconfirmed_resources"]``.

Complexes (``COMPLEX:P1_P2``) are expanded into their member proteins (option ``complexes``, default ``"members"``).
"""
from __future__ import annotations

import json
import re

import pandas as pd

from . import info, source_meta, validate_options

NAME = "omnipath"
INDEXABLE = True      # read() ignores sites and proteins: its table does not depend on the entities
BASE = "https://omnipathdb.org"
URLS = {"about": f"{BASE}/about", "resources": f"{BASE}/resources", "enzsub": f"{BASE}/enzsub",
        "collectri": f"{BASE}/interactions", "omnipath": f"{BASE}/interactions"}
FILES = {"about": "about.txt", "resources": "resources.json", "enzsub": "enzsub.tsv", "collectri": "collectri.tsv",
         "omnipath": "omnipath.tsv"}
_COMMON = {"genesymbols": "yes", "organisms": "9606"}
PARAMS = {
    "about": None,
    "resources": {"format": "json"},
    "enzsub": {**_COMMON, "fields": "sources,references,curation_effort"},
    "collectri": {**_COMMON, "datasets": "collectri", "fields": "sources,references,curation_effort,type"},
    "omnipath": {**_COMMON, "datasets": "omnipath", "fields": "sources,references,curation_effort,type"},
}
DATASETS = ("enzsub", "collectri", "omnipath")
EDGE_TYPE = {"enzsub": "enzyme->site", "collectri": "tf->gene", "omnipath": "protein-protein"}
LICENCE_MODES = ("commercial", "academic")
NON_COMMERCIAL_PURPOSES = {"academic", "non_profit", "nonprofit"}
EVIDENCE_ORDER = ("curated", "high-throughput", "predicted")      # strongest first
VERSION = re.compile(r"omnipath-server\s+([0-9][\w.\-]*)")


# ---------- options ----------

def _mode(licence) -> str:
    licence = licence or "commercial"
    if licence not in LICENCE_MODES:
        raise ValueError(f"omnipath: licence={licence!r}; one of {', '.join(LICENCE_MODES)}")
    return licence


def _datasets(datasets) -> list[str]:
    found = [datasets] if isinstance(datasets, str) else list(datasets or DATASETS)
    bad = set(found) - set(DATASETS)
    if bad:
        raise ValueError(f"omnipath: unknown datasets {sorted(bad)}; known: {', '.join(DATASETS)}")
    return found


# ---------- meta / fetch ----------

def meta(cache=None, licence: str = "commercial", **options) -> dict:
    mode = _mode(licence)
    base = info(NAME)["licence"]
    if mode == "academic":
        return source_meta(NAME, cache, non_commercial=True, licence=(
            f"{base}; licence='academic': includes resources whose terms allow only academic or non-profit use "
            "(non-commercial), and resources whose licence is composite or not confirmed"))
    return source_meta(NAME, cache, licence=f"{base}; only evidence from resources whose licence allows commercial use")


def fetch(cache, datasets=None, **options) -> list[dict]:
    """Download the server version, the resource licences and the requested datasets (default: all three)."""
    validate_options(NAME, options)
    lic = info(NAME)["licence"]
    about = cache.download(NAME, URLS["about"], FILES["about"], licence=lic)
    m = VERSION.search(cache.path(NAME, FILES["about"]).read_text(errors="replace"))
    version = m[0].rstrip(".") if m else None
    if version and about.get("version") != version:
        about = cache.add(NAME, FILES["about"], url=about["url"], licence=lic, version=version)
    out = [about]
    for key in ("resources", *_datasets(datasets)):
        out.append(cache.download(NAME, URLS[key], FILES[key], params=PARAMS[key], licence=lic, version=version))
    return out


# ---------- read ----------

def _licences(cache) -> dict:
    """Resource name -> its ``license`` entry (name, purpose, sharing, ...)."""
    data = json.loads(cache.path(NAME, FILES["resources"]).read_text())
    return {k: (v.get("license") or {}) for k, v in data.items() if isinstance(v, dict)}


def _purpose(lic: dict | None) -> str:
    """"commercial", "non-commercial" or "unconfirmed" (composite, missing or unknown)."""
    p = (lic or {}).get("purpose")
    if p == "commercial":
        return "commercial"
    if p in NON_COMMERCIAL_PURPOSES:
        return "non-commercial"
    return "unconfirmed"


def _sharing(lic: dict | None) -> str:
    """The licence's ``sharing`` value as OmniPath gives it, or "unknown"."""
    return (lic or {}).get("sharing") or "unknown"


def _may_redistribute(lic: dict | None) -> bool:
    return _sharing(lic) in ("free", "alike")


def _switch(name: str, value) -> bool:
    """True or False, as a bool or as the text the command line gives; anything else is an error."""
    if isinstance(value, bool):
        return value
    if isinstance(value, str) and value.lower() in ("true", "false"):
        return value.lower() == "true"
    raise ValueError(f"omnipath: {name}={value!r}; true or false")


def evidence_class(resource: str) -> str:
    """ptmweave's own classification of an OmniPath resource (OmniPath gives none for these): MIMP and its derived
    resources (``*_MIMP``) are kinase-specificity predictions; PhosphoNetworks is a high-throughput protein-microarray
    screen; every other resource is taken as curated."""
    if resource == "MIMP" or resource.endswith("_MIMP"):
        return "predicted"
    if resource == "PhosphoNetworks":
        return "high-throughput"
    return "curated"


def _threshold(value) -> int | None:
    """None, or a whole number of at least 1 (also as text, the form ``--option`` gives)."""
    if value is None:
        return None
    if isinstance(value, str) and value.strip().isdigit():
        value = int(value)
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError(f"omnipath: min_curated_resources={value!r}; a whole number of at least 1, or None")
    return value


def _curated_primary(resources) -> int:
    """How many of these resources are primary (no ``_`` in the name) and curated."""
    return sum("_" not in r and evidence_class(r) == "curated" for r in resources)


def _split(text) -> list[str]:
    if text is None or (isinstance(text, float) and pd.isna(text)):
        return []
    return [x.strip() for x in str(text).split(";") if x.strip()]


def _flag(value) -> bool:
    return str(value).strip().lower() in ("true", "1", "yes")


def _proteins(resolver, value, role, complexes: str = "members") -> tuple[list[tuple[str, str | None]], str | None]:
    """([(accession, gene), ...], None) or ([], reason). A complex ``COMPLEX:P1_P2`` gives its members (option
    ``complexes="members"``, the default) only if every member maps; ``complexes="drop"`` does not use it."""
    text = "" if value is None or (isinstance(value, float) and pd.isna(value)) else str(value).strip()
    if text.startswith("COMPLEX:"):
        if complexes == "drop":
            return [], f"{role} is a complex (complexes='drop')"
        members = []
        for m in text[len("COMPLEX:"):].split("_"):
            acc, why = resolver.protein(m)
            if acc is None:
                return [], f"{role} is a complex with a member that does not map: {why}"
            members.append((acc, resolver.gene_of.get(acc)))
        return sorted(set(members)), None
    if ":" in text:
        return [], f"{role} is not a protein ({text.split(':', 1)[0]} id)"
    acc, why = resolver.protein(text)
    return ([(acc, None)], None) if acc else ([], f"{role}: {why}")


def _table(cache, key) -> pd.DataFrame:
    return pd.read_csv(cache.path(NAME, FILES[key]), sep="\t", dtype=object, keep_default_na=False)  # object: fast row iteration


def read(cache, resolver, sites=None, proteins=None, licence: str = "commercial", datasets=None,
         complexes: str = "members", exclude_no_redistribution: bool | str = False,
         min_curated_resources: int | None = None, **options) -> pd.DataFrame:
    """The edges of the requested datasets in format v1 columns, plus source_gene and target_gene.

    A complex (``COMPLEX:P1_P2``, e.g. AP-1 as a TF in CollecTRI) is expanded into one edge per member protein when
    ``complexes="members"`` (default); ``"drop"`` leaves such rows out. ``df.attrs["complexes"]`` counts them.

    ``df.attrs["no_redistribution_resources"]`` names the used resources whose licence does not allow redistribution
    (or is composite or unknown), with their ``sharing`` value. ``exclude_no_redistribution=True`` leaves their evidence
    out; ``df.attrs["excluded_resources"]`` then names them.

    ``min_curated_resources=N`` keeps an edge only if at least N of its kept resources are primary and curated: a name
    without ``_`` (the OmniPath client's rule for a primary resource, which leaves out derived ones such as
    ``SIGNOR_ProtMapper``) whose ``evidence_class`` is curated (so not MIMP, a prediction, nor PhosphoNetworks). The
    count is taken after the licence mode and the exclusions above. Default None: no threshold."""
    validate_options(NAME, options)
    mode = _mode(licence)
    threshold = _threshold(min_curated_resources)
    exclude = _switch("exclude_no_redistribution", exclude_no_redistribution)
    excluded: dict[str, str] = {}
    if complexes not in ("members", "drop"):
        raise ValueError(f"omnipath: complexes={complexes!r}; members or drop")
    complex_rows = 0
    licences = _licences(cache)
    dropped: dict[str, int] = {}
    unconfirmed: set[str] = set()
    merged: dict[tuple, dict] = {}

    def drop(reason):
        dropped[reason] = dropped.get(reason, 0) + 1

    for key in _datasets(datasets):
        df = _table(cache, key)
        version = (cache.record(NAME, FILES[key]) or {}).get("version")
        if key == "enzsub":
            src_col, tgt_col, src_gene, tgt_gene = "enzyme", "substrate", "enzyme_genesymbol", "substrate_genesymbol"
        else:
            src_col, tgt_col, src_gene, tgt_gene = "source", "target", "source_genesymbol", "target_genesymbol"
        need = {src_col, tgt_col, "sources", "references"} | ({"residue_type", "residue_offset", "modification"}
                                                              if key == "enzsub" else {"is_stimulation", "is_inhibition", "type"})
        missing = need - set(df.columns)
        if missing:
            raise ValueError(f"omnipath: {FILES[key]} lacks the columns {sorted(missing)}")
        for row in df.to_dict("records"):
            if key == "omnipath" and row["type"] != "post_translational":
                drop(f"{key}: interaction type {row['type'] or '(none)'!r} is not post_translational")
                continue
            # licences, per resource
            resources = sorted(set(_split(row["sources"])))
            if mode == "commercial":
                kept = [r for r in resources if _purpose(licences.get(r)) == "commercial"]
                if not kept:
                    drop(f"{key}: no resource whose licence allows commercial use")
                    continue
            else:
                kept = resources
                if not kept:
                    drop(f"{key}: no resource named")
                    continue
            if exclude:
                excluded.update({r: _sharing(licences.get(r)) for r in kept if not _may_redistribute(licences.get(r))})
                kept = [r for r in kept if _may_redistribute(licences.get(r))]
                if not kept:
                    drop(f"{key}: every resource excluded (no redistribution)")
                    continue
            if mode == "academic":
                unconfirmed.update(r for r in kept if _purpose(licences.get(r)) == "unconfirmed")
            # identifiers
            sources, why = _proteins(resolver, row[src_col], src_col, complexes)
            if not sources:
                drop(f"{key}: {why}")
                continue
            if key == "enzsub":
                if row[tgt_col].startswith("COMPLEX:"):
                    targets, why = [], "substrate is a complex (a site needs one protein)"
                else:
                    target_id, why = resolver.site(row[tgt_col], row["residue_type"], row["residue_offset"],
                                                   row["modification"])
                    targets, why = ([(target_id, None)], None) if target_id else ([], f"substrate: {why}")
                sign = -1 if row["modification"].strip().lower().startswith("de") else 1
            else:
                targets, why = _proteins(resolver, row[tgt_col], tgt_col, complexes)
                stim, inh = _flag(row["is_stimulation"]), _flag(row["is_inhibition"])
                sign = 1 if stim and not inh else -1 if inh and not stim else 0
            if not targets:
                drop(f"{key}: {why}")
                continue
            from_complex = str(row[src_col]).startswith("COMPLEX:") or str(row[tgt_col]).startswith("COMPLEX:")
            complex_rows += from_complex
            kept_set = set(kept)
            refs = set()
            for ref in _split(row["references"]):
                res, _, pmid = ref.partition(":")
                if res in kept_set and pmid.strip():
                    refs.add((res, pmid.strip()))
            single_src = len(sources) == 1 and not str(row[src_col]).startswith("COMPLEX:")
            single_tgt = len(targets) == 1 and not str(row[tgt_col]).startswith("COMPLEX:")
            for source_id, s_gene in sources:
                for target_id, t_gene in targets:
                    if source_id == target_id and key != "enzsub":
                        continue                     # a complex member does not regulate itself through the complex
                    k = (source_id, target_id, EDGE_TYPE[key])
                    e = merged.setdefault(k, {"resources": set(), "refs": set(), "signs": set(), "versions": set(),
                                              "source_gene": None, "target_gene": None, "direct": False,
                                              "via_complex": False})
                    e["resources"] |= kept_set
                    e["refs"] |= refs
                    e["signs"].add(sign)
                    if version:
                        e["versions"].add(version)
                    e["direct"] |= not from_complex
                    e["via_complex"] |= from_complex
                    e["source_gene"] = e["source_gene"] or s_gene or ((row.get(src_gene) or None) if single_src else None)
                    e["target_gene"] = e["target_gene"] or t_gene or ((row.get(tgt_gene) or None) if single_tgt else None)

    if threshold:
        for k in [k for k, e in merged.items() if _curated_primary(e["resources"]) < threshold]:
            del merged[k]
            drop(f"edge: fewer than {threshold} curated primary resources")
    rows = []
    for (source_id, target_id, edge_type), e in merged.items():
        pmids = sorted({p for _, p in e["refs"]}, key=lambda p: (len(p), p))
        names = {(licences.get(r) or {}).get("name") or f"{r}: licence not confirmed" for r in e["resources"]}
        rows.append({
            "source_id": source_id, "target_id": target_id, "edge_type": edge_type,
            "sign": e["signs"].pop() if len(e["signs"]) == 1 else 0,
            "score": float(len(e["refs"])),
            "evidence_class": min((evidence_class(r) for r in e["resources"]), key=EVIDENCE_ORDER.index),
            "source_db": NAME, "db_version": "; ".join(sorted(e["versions"])) or None,
            "reference": ";".join(f"PMID:{p}" for p in pmids) or None,
            "licence": "; ".join(sorted(names)),
            "resources": ";".join(sorted(e["resources"])),
            "source_gene": e["source_gene"], "target_gene": e["target_gene"],
        })
    cols = ["source_id", "target_id", "edge_type", "sign", "score", "evidence_class", "source_db", "db_version",
            "reference", "licence", "resources", "source_gene", "target_gene"]
    out = pd.DataFrame(rows, columns=cols).sort_values(["edge_type", "source_id", "target_id"], ignore_index=True)
    used = set().union(*(e["resources"] for e in merged.values())) if merged else set()
    out.attrs["dropped"] = dict(sorted(dropped.items()))
    out.attrs["unconfirmed_resources"] = sorted(unconfirmed & used)
    out.attrs["complexes"] = {
        "mode": complexes, "rows_expanded": int(complex_rows),
        "edges_from_complexes": sum(e["via_complex"] for e in merged.values()),
        "edges_only_from_complexes": sum(e["via_complex"] and not e["direct"] for e in merged.values())}
    blocking = {r: _sharing(licences.get(r)) for r in sorted(used) if not _may_redistribute(licences.get(r))}
    out.attrs["no_redistribution_resources"] = blocking
    if exclude:
        out.attrs["excluded_resources"] = dict(sorted(excluded.items()))
    out.attrs["licence_flags"] = {
        "non_commercial": any(_purpose(licences.get(r)) != "commercial" for r in used),
        "no_redistribution": bool(blocking),
    }
    return out
