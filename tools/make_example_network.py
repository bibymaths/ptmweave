#!/usr/bin/env python3
"""Write the shared example network, tests/fixtures/example_network (format v1). Everything in it is invented: the
accessions, genes, sites, scores and references. The licence names are real ones, so that consumers can test their
licence handling. Other repositories copy the folder into their tests; change it only with the format.

    uv run python tools/make_example_network.py
"""
import hashlib
from pathlib import Path

import pandas as pd

import ptmweave as pw
from ptmweave.connectors import source_meta

OUT = Path(__file__).resolve().parents[1] / "tests/fixtures/example_network"
KINA, SUBB, TFC, PHOD = "Q9ZZA1", "Q9ZZB2", "Q9ZZC3", "Q9ZZD4"
S8, T13, S20 = f"{SUBB}-S-8-phospho", f"{SUBB}-T-13-phospho", f"{TFC}-S-20-phospho"
ENTITIES = "gene,residue,position,ptm\nSUBB,S,8,phospho\nSUBB,T,13,phospho\nTFC,S,20,phospho\nNOPE1,,,\n"


def _node(i, gene, in_input, residue=None, position=None, ptm=None):
    return {"id": i, "kind": "site" if residue else "protein", "uniprot": i.split("-")[0], "gene": gene,
            "residue": residue, "position": position, "ptm": ptm, "in_input": in_input}


def _edge(source, target, edge_type, sign, score, evidence, db, reference, licence):
    return {"source_id": source, "target_id": target, "edge_type": edge_type, "sign": sign, "score": score,
            "evidence_class": evidence, "source_db": db, "db_version": "example-1", "reference": reference,
            "licence": licence}


def _source(name, title, licence):
    meta = source_meta(name)
    return {**meta, "title": title, "version": "example-1", "licence": licence, "files": [],
            "citation": "invented example data; cite nothing"}


def example() -> pw.Network:
    by, nc = "CC BY 4.0", "CC BY-NC-SA 3.0"
    nodes = pd.DataFrame([
        _node(KINA, "KINA", False), _node(SUBB, "SUBB", True), _node(TFC, "TFC", True), _node(PHOD, "PHOD", False),
        _node(S8, "SUBB", True, "S", 8, "phospho"), _node(T13, "SUBB", True, "T", 13, "phospho"),
        _node(S20, "TFC", True, "S", 20, "phospho")])
    edges = pd.DataFrame([
        _edge(KINA, S8, "enzyme->site", 1, 3, "curated", "omnipath", "PMID:1;PMID:2", by),
        _edge(PHOD, S8, "enzyme->site", -1, 1, "curated", "omnipath", "PMID:3", by),
        _edge(KINA, T13, "enzyme->site", 1, 0, "predicted", "omnipath", None, by),
        _edge(TFC, SUBB, "tf->gene", -1, 2, "curated", "omnipath", "PMID:4", by),
        _edge(KINA, TFC, "protein-protein", 0, 1, "high-throughput", "omnipath", "PMID:5", by),
        _edge(SUBB, PHOD, "protein-protein", 0, 0, "predicted", "omnipath", None, by),
        _edge(S8, T13, "ptm<->ptm", 0, None, "co-evolution", "ptmcode", None, nc)])
    manifest = {
        "format": pw.FORMAT, "ptmweave_version": "0.2.0", "created": "2026-01-01T00:00:00+00:00",
        "input": {"file": "entities.csv", "sha256": hashlib.sha256(ENTITIES.encode()).hexdigest(), "rows": 4},
        "sources": {"omnipath": _source("omnipath", "OmniPath (invented example rows)", by),
                    "ptmcode": _source("ptmcode", "PTMcode 2 (invented example rows)", nc)},
        "filters": {"sources": ["omnipath", "ptmcode"], "expand": "upstream:1"},
        "unmapped": [{"entity": "NOPE1", "reason": "not found in the mapping table"}],
        "licences": {"licences": [by, nc], "non_commercial": True, "no_redistribution": False,
                     "notes": ["Invented example network. The licence entries exist to test licence handling."]},
        "counts": {}}
    return pw.Network(nodes, edges, manifest)


if __name__ == "__main__":
    example().write(OUT, csv=True)
    (OUT / "entities.csv").write_text(ENTITIES)
    print(f"written to {OUT}")
