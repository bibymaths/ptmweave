"""Invented connectors for the build tests, plugged into the registry with monkeypatch."""
import types

import pandas as pd

from ptmweave import connectors
from ptmweave.connectors import source_meta

NO_DATA: list = []        # proteins the fake expression source has no data for (set by a test)

FAKE_EDGES = [
    # source, target, type, sign, score, evidence, genes
    ("Q9ZZA1", "Q9ZZB2-S-8-phospho", "enzyme->site", 1, 0.9, "curated", "KINA", "SUBB"),
    ("Q9ZZD4", "Q9ZZB2-S-8-phospho", "enzyme->site", -1, 0.4, "curated", "REGD", "SUBB"),
    ("Q9ZZD4", "Q9ZZB2-T-12-phospho", "enzyme->site", 1, 0.8, "predicted", "REGD", "SUBB"),
    ("Q9ZZC3", "Q9ZZB2", "tf->gene", 1, 0.7, "curated", "TFC", "SUBB"),
    ("Q9ZZB2-S-8-phospho", "Q9ZZA1-S-15-phospho", "ptm<->ptm", 0, 0.6, "co-evolution", "SUBB", "KINA"),
    ("Q9ZZA1", "Q9ZZB2", "protein-protein", 0, None, "high-throughput", "KINA", "SUBB"),
    ("X0ZZF6", "Q9ZZA1-S-15-phospho", "enzyme->site", 1, 0.95, "curated", "DUPF", "KINA"),
]

ENTRIES = {
    "fake": {"score_kind": "none", "status": "on", "kind": "edges", "title": "Fake", "homepage": "https://example.org", "licence": "CC BY 4.0",
             "licence_url": "https://example.org/terms", "checked": "2026-01-01", "non_commercial": False,
             "redistribution": "yes"},
    "fakenc": {"score_kind": "none", "status": "opt-in", "kind": "edges", "title": "Fake NC", "homepage": "https://example.org",
               "licence": "CC BY-NC 4.0", "licence_url": "https://example.org/terms", "checked": "2026-01-01",
               "non_commercial": True, "redistribution": "share-alike"},
    "fakeexpr": {"score_kind": "none", "status": "opt-in", "kind": "expression", "title": "Fake expression", "homepage": "https://example.org",
                 "licence": "CC BY 2.5", "licence_url": "https://example.org/terms", "checked": "2026-01-01",
                 "non_commercial": True, "redistribution": "yes"},
    "fakeoff": {"score_kind": "none", "status": "off", "kind": "edges", "title": "Fake off", "homepage": "https://example.org",
                "licence": "not stated", "licence_url": "https://example.org/terms", "checked": "2026-01-01",
                "non_commercial": False, "redistribution": "unknown", "reason": "No terms found (invented source)."},
}


def _edge_module(name, rows):
    def fetch(cache, **o):
        folder = cache.folder(name)
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "edges.txt").write_text("invented\n")
        return [cache.add(name, "edges.txt", url=f"fixture://{name}", licence=ENTRIES[name]["licence"], version="v-test")]

    def read(cache, resolver, **o):
        cache.path(name, "edges.txt")
        df = pd.DataFrame(rows, columns=["source_id", "target_id", "edge_type", "sign", "score", "evidence_class",
                                         "source_gene", "target_gene"])
        df["source_db"] = name
        df["db_version"] = "v-test"
        df["reference"] = "PMID:1"
        df["licence"] = ENTRIES[name]["licence"]
        return df

    return types.SimpleNamespace(fetch=fetch, read=read, meta=lambda cache=None, **o: source_meta(name, cache))


def _expr_module():
    name = "fakeexpr"

    def fetch(cache, proteins=(), **o):
        folder = cache.folder(name)
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "expr.txt").write_text("invented\n")
        cache.add(name, "expr.txt", url="fixture://expr", licence="CC BY 2.5")
        return []

    def read(cache, resolver, proteins=(), **o):
        df = pd.DataFrame({"uniprot": ["Q9ZZD4", "Q9ZZC3", "X0ZZF6"], "tissue": ["liver", "liver", "brain"],
                             "tissue_id": ["BTO:X1", "BTO:X1", "BTO:X2"], "expressed": [True, False, True]})
        df = df[~df["uniprot"].isin(NO_DATA)].copy()
        df.attrs["no_data"] = list(NO_DATA)
        return df

    return types.SimpleNamespace(fetch=fetch, read=read, meta=lambda cache=None, **o: source_meta(name, cache))


def install(monkeypatch):
    real_sources, real_module = connectors.sources, connectors.module
    fakes = {"fake": _edge_module("fake", FAKE_EDGES), "fakenc": _edge_module("fakenc", FAKE_EDGES[:1]),
             "fakeexpr": _expr_module(), "fakeoff": _edge_module("fakeoff", FAKE_EDGES)}
    monkeypatch.setattr(connectors, "sources", lambda: {**real_sources(), **ENTRIES})
    monkeypatch.setattr(connectors, "module", lambda n: fakes[n] if n in fakes else real_module(n))
