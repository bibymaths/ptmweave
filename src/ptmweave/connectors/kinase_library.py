"""Kinase Library: predicted kinase -> phosphosite edges, scored by ptmlink (``ptmlink.score``).

ptmlink reads the Kinase Library's matrices and reference phosphoproteome from the source distribution of the
``kinase-library`` package, which it downloads into the cache (``fetch``; the package itself is never installed or
imported). ptmlink comes with the ``kinase`` extra: ``pip install "ptmweave[kinase]"``. Licence of the data: CC BY-NC-SA 3.0: opt-in,
non-commercial.

The edges are ptmlink's own rows (``source_db = "kinase_library"``, one per kinase and site): they are checked, not
rewritten or deduplicated. Each kinase whose percentile is ``>= min_percentile`` (default 90) gives an edge with that
percentile (0-100) as its score. A kinase the library gives no accession is resolved here by its gene name.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import pandas as pd

from ..cache import OfflineError
from ..ids import parse_id
from ..network import EDGE_COLUMNS
from . import info, source_meta

NAME = "kinase_library"
FILE = "kinase_library.json"
LIBRARY_VERSION = "1.8.0"      # the version ptmlink's parity with the package is verified against
INSTALL_HINT = ('the Kinase Library source needs ptmlink: `pip install "ptmweave[kinase]"` '
                "(https://github.com/bibymaths/ptmlink)")
MIN_PERCENTILE = 90.0          # the package's own default percentile_promiscuity_threshold; a convenience only
LABELS = ["source_gene", "target_gene"]
# ptmlink's reason codes -> the reasons counted in the manifest; a code not listed is counted under its own name
REASONS = {
    "not_phospho": "site: not a phosphosite", "ptm_unknown": "site: not a phosphosite",
    "residue_not_STY": "site: residue is not S, T or Y",
    "no_sequence": "site: no canonical sequence for its protein",
    "unknown_protein": "site: no canonical sequence for its protein",
    "residue_mismatch": "site: residue does not match the canonical sequence",
    "position_beyond_sequence": "site: residue does not match the canonical sequence",
    "isoform_not_canonical": "site: not on the canonical isoform",
}


def _import():
    try:
        import ptmlink
    except ImportError as e:
        raise ImportError(INSTALL_HINT) from e
    return ptmlink


def _known(options: dict) -> None:
    if options:
        raise ValueError(f"kinase_library: unknown option(s) {', '.join(sorted(options))}; "
                         "known: min_percentile, from_installed")


def meta(cache=None, **options) -> dict:
    return source_meta(NAME, cache)


SCORES_GIVEN_SITES = True   # predicts for the sites a build passes; it has no list of edges of its own


def fetch(cache, from_installed: str | None = None, min_percentile: float | None = None, **options) -> list[dict]:
    """Download the Kinase Library into the cache with ``ptmlink.fetch`` (about 70 MB, from PyPI), or use an installed
    copy (``from_installed``: a ``kinase_library`` package folder or its ``databases/``; no network)."""
    _known(options)
    ptmlink = _import()
    if from_installed is None and cache.offline:
        raise OfflineError("kinase_library: the library is not cached and offline; run `ptmweave fetch kinase_library`")
    folder = cache.folder(NAME)
    folder.mkdir(parents=True, exist_ok=True)
    got = ptmlink.fetch(version=LIBRARY_VERSION, cache=folder, from_installed=from_installed)
    record = {k: got.get(k) for k in ("databases", "package", "version", "url", "sha256", "retrieved", "licence",
                                      "ptmlink_version")}
    (folder / FILE).write_text(json.dumps(record, indent=1, default=str) + "\n")
    url = record["url"] or f"file://{record['databases']}"
    return [cache.add(NAME, FILE, url=url, licence=info(NAME)["licence"], version=record["version"])]


def _library(cache, from_installed) -> str:
    """The ``databases`` folder to score against, fetching it if needed."""
    if from_installed is not None:
        return str(_import().fetch(version=LIBRARY_VERSION, cache=cache.folder(NAME),
                                   from_installed=from_installed)["databases"])
    path = Path(cache.folder(NAME)) / FILE
    found = json.loads(path.read_text()).get("databases") if path.is_file() else None
    if not found or not Path(found).is_dir():
        fetch(cache)                                     # raises OfflineError when offline
        found = json.loads(path.read_text())["databases"]
    return str(found)


def _empty(dropped: dict, provenance: dict | None = None) -> pd.DataFrame:
    df = pd.DataFrame(columns=EDGE_COLUMNS + LABELS)
    df.attrs["dropped"] = dropped
    if provenance:
        df.attrs["provenance"] = provenance
    return df


def _checked(edges: pd.DataFrame) -> pd.DataFrame:
    """ptmlink's edges as agreed: format v1 columns plus ``score_kind``, source_db ``kinase_library``, one edge per
    (kinase, site). Anything else is an error: nothing is rewritten, deduplicated or silently left out."""
    extra = sorted(set(edges.columns) - set(EDGE_COLUMNS) - {"score_kind"})
    missing = sorted(set(EDGE_COLUMNS) - set(edges.columns))
    if extra or missing:
        raise ValueError(f"ptmlink's edges have unknown column(s) {extra} or lack {missing}")
    if "score_kind" in edges and set(edges["score_kind"].dropna()) - {"percentile"}:
        raise ValueError(f"ptmlink's edges have score_kind {sorted(set(edges['score_kind']))}, expected percentile")
    if set(edges["source_db"]) - {NAME}:
        raise ValueError(f"ptmlink's edges have source_db {sorted(set(edges['source_db']))}, expected {NAME!r}")
    if edges.duplicated(["source_id", "target_id"]).any():
        raise ValueError("ptmlink's edges have more than one edge for a (kinase, site) pair")
    return edges[EDGE_COLUMNS]


def _by_gene(links: pd.DataFrame, edges: pd.DataFrame, resolver, constants: dict, drop) -> list[dict]:
    """Edges for the kinases ptmlink gives no accession: resolved by gene name with ptmweave's resolver. Where two
    matrices of such a kinase hit a site, the higher percentile is kept (ptmlink's own rule)."""
    orphans = links[links["enzyme_id"].isna() & links["site_id"].notna()]
    orphans = orphans.sort_values(["percentile", "log2_score", "matrix"], ascending=[False, False, True])
    have = set(zip(edges["source_id"], edges["target_id"]))
    rows, unmapped = [], {}
    for link in orphans.itertuples(index=False):
        accession, why = resolver.protein(link.enzyme_gene)
        if accession is None:
            unmapped[link.matrix] = why
        elif (accession, link.site_id) not in have:
            have.add((accession, link.site_id))
            rows.append({**constants, "source_id": accession, "target_id": link.site_id,
                         "score": float(link.percentile)})
    for why in unmapped.values():                          # counted once per matrix
        drop(f"kinase: matrix not mapped to UniProt ({why})")
    return rows


def read(cache, resolver, sites=None, proteins=None, min_percentile: float = MIN_PERCENTILE,
         from_installed: str | None = None, **options) -> pd.DataFrame:
    """Kinase -> site edges predicted for ``sites`` (canonical site ids). Without ``sites`` nothing is scored: the
    source predicts, it has no list of edges of its own. ``df.attrs["provenance"]`` records ptmlink's version and
    commit and the sha256 of the Kinase Library download (null for an installed copy)."""
    _known(options)
    ptmlink = _import()
    wanted = [s for s in sites or () if parse_id(s)["kind"] == "site"]
    if not wanted:
        return _empty({})
    library = _library(cache, from_installed)
    dropped: dict[str, int] = {}

    def drop(reason, n=1):
        dropped[reason] = dropped.get(reason, 0) + n

    if not resolver.sequence_of:
        drop("site: no canonical sequence for its protein", len(wanted))
        return _empty(dropped)
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "links"
        ptmlink.score(pd.DataFrame({"site_id": wanted}), sequences=dict(resolver.sequence_of), library=library,
                      min_percentile=float(min_percentile), out=out, cache=cache.folder(NAME))
        report = ptmlink.check(out)
        if not report.ok:
            raise ValueError("ptmlink's bundle does not pass its own check: "
                             + "; ".join(f.message for f in report.findings[:5]))
        bundle = ptmlink.read(out)
        links, sites_table = bundle.links.to_pandas(), bundle.sites.to_pandas()
        edges, manifest = bundle.edges.to_pandas(), bundle.manifest

    edges = _checked(edges)
    for code in sites_table.loc[sites_table["status"] == "unused", "reason"]:
        drop(REASONS.get(code, f"site: {code}"))
    lib = manifest["inputs"]["library"]
    provenance = {"ptmlink_version": manifest["generator"]["version"],
                  "ptmlink_commit": manifest["generator"]["git_commit"],
                  "kinase_library_sha256": lib.get("sdist_sha256"),
                  "parity_library_verified": manifest["options"]["parity_library_verified"]}
    constants = {"edge_type": "enzyme->site", "sign": 1, "evidence_class": "predicted", "source_db": NAME,
                 "db_version": lib.get("version"), "licence": info(NAME)["licence"],
                 "reference": ";".join(f"doi:{c['doi']}" for c in manifest["citations"])}
    added = _by_gene(links, edges, resolver, constants, drop)
    if added:
        edges = pd.concat([edges, pd.DataFrame(added, columns=EDGE_COLUMNS)], ignore_index=True)
    if edges.empty:
        return _empty(dropped, provenance)

    labels = dict(zip(links["enzyme_id"], links["enzyme_gene"]))
    df = edges.sort_values(["target_id", "source_id"]).reset_index(drop=True)
    df["source_gene"] = [resolver.gene_of.get(a) or labels.get(a) for a in df["source_id"]]
    df["target_gene"] = [resolver.gene_of.get(parse_id(s)["uniprot"]) for s in df["target_id"]]
    df.attrs["dropped"] = dropped
    df.attrs["provenance"] = provenance
    return df
