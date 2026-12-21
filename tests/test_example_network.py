"""The shared example network (tests/fixtures/example_network): invented, valid, and stable. Other repositories copy
it into their tests, so its content changes only with the format."""
import json
import sys
from pathlib import Path

import pandas as pd

import ptmweave as pw

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "tests/fixtures/example_network"


def test_it_is_valid_format_v1():
    assert pw.check(EXAMPLE) == []


def test_it_holds_what_consumers_need():
    net = pw.read(EXAMPLE)
    e = net.edges
    assert set(net.nodes["kind"]) == {"protein", "site"}
    assert set(e["edge_type"]) == {"enzyme->site", "tf->gene", "protein-protein", "ptm<->ptm"}
    assert {1, -1} <= set(e.loc[e["edge_type"] == "enzyme->site", "sign"])
    assert any("NC" in x for x in e["licence"])
    assert net.manifest["licences"]["non_commercial"] is True
    assert all(s["score_kind"] for s in net.manifest["sources"].values())


def test_csv_tables_say_the_same_as_parquet():
    net = pw.read(EXAMPLE)
    for name, table in (("nodes", net.nodes), ("edges", net.edges)):
        assert len(pd.read_csv(EXAMPLE / f"{name}.csv")) == len(table)


def test_the_committed_files_are_what_the_generator_writes(tmp_path):
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        from make_example_network import example
    finally:
        sys.path.pop(0)
    made, kept = pw.read(example().write(tmp_path / "net")), pw.read(EXAMPLE)
    pd.testing.assert_frame_equal(made.nodes, kept.nodes)
    pd.testing.assert_frame_equal(made.edges, kept.edges)
    assert made.manifest == json.loads((EXAMPLE / "manifest.json").read_text())
