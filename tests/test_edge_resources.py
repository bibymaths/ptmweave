"""The OmniPath resource names of each edge, an opt-in table beside the network (issues #16 and ptmlink#10).
Invented fixtures (tests/fixtures/omnipath): every resource name is made up."""
import pandas as pd
import pytest

import ptmweave as pw
from ptmweave.build import build
from ptmweave.cache import Cache
from ptmweave.cli import main
from ptmweave.connectors import omnipath, uniprot
from ptmweave.ids import Resolver
from ptmweave.network import RESOURCE_COLUMNS, FormatError

from .helpers import seed_uniprot
from .test_omnipath import seed_omnipath

ENTITIES = pd.DataFrame({"gene": ["REGD", "KINA", "SUBB", "SUBB"], "residue": [None, None, "S", "S"],
                         "position": [None, None, "8", "19"], "ptm": [None, None, "phospho", "phospho"]})
KEY = ["source_id", "target_id", "edge_type", "source_db"]


@pytest.fixture
def cache(tmp_path):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    seed_omnipath(c)
    return c


@pytest.mark.parametrize("how", [{}, {"use_graph": False}, {"use_index": False}])
def test_the_table_lists_the_resources_of_every_edge(cache, how):
    net = build(ENTITIES, sources=["omnipath"], cache=cache, edge_resources=True, **how)
    got = net.edge_resources
    assert list(got.columns) == RESOURCE_COLUMNS and len(got)
    raw = omnipath.read(cache, Resolver.from_table(uniprot.read(cache)))
    want = (net.edges[KEY].merge(raw[["source_id", "target_id", "edge_type", "resources"]],
                                 on=["source_id", "target_id", "edge_type"])
            .assign(resource=lambda d: d["resources"].str.split(";")).explode("resource")[RESOURCE_COLUMNS])
    pd.testing.assert_frame_equal(got.reset_index(drop=True),
                                  want.sort_values(RESOURCE_COLUMNS).reset_index(drop=True))
    assert set(map(tuple, got[KEY].values)) == set(map(tuple, net.edges[KEY].values))   # every edge, no other
    assert net.manifest["edge_resources"] == {"file": "edge_resources.parquet", "option": "edge_resources=True",
                                              "rows": len(got), "columns": RESOURCE_COLUMNS, "sources": ["omnipath"]}


def test_it_is_opt_in_and_changes_no_edge(cache, tmp_path):
    plain = build(ENTITIES, sources=["omnipath"], cache=cache)
    with_table = build(ENTITIES, sources=["omnipath"], cache=cache, edge_resources=True)
    assert plain.edge_resources is None and "edge_resources" not in plain.manifest
    pd.testing.assert_frame_equal(plain.edges, with_table.edges)
    pd.testing.assert_frame_equal(plain.nodes, with_table.nodes)
    assert {f.name for f in plain.write(tmp_path / "plain").iterdir()} == {"edges.parquet", "manifest.json",
                                                                             "nodes.parquet"}


@pytest.mark.parametrize("csv", [False, True])
def test_written_read_and_checked(cache, tmp_path, csv):
    net = build(ENTITIES, sources=["omnipath"], cache=cache, edge_resources=True)
    d = net.write(tmp_path / "n", csv=csv)
    assert (d / "edge_resources.parquet").is_file() and (d / "edge_resources.csv").is_file() == csv
    assert pw.check(d) == []
    back = pw.read(d)
    pd.testing.assert_frame_equal(back.edge_resources, net.edge_resources)
    if csv:
        (d / "edge_resources.parquet").unlink()
        (d / "edges.parquet").unlink()
        (d / "nodes.parquet").unlink()
        pd.testing.assert_frame_equal(pw.read(d).edge_resources, net.edge_resources)


def test_a_missing_or_wrong_table_is_found(cache, tmp_path):
    net = build(ENTITIES, sources=["omnipath"], cache=cache, edge_resources=True)
    d = net.write(tmp_path / "n")
    t = pd.read_parquet(d / "edge_resources.parquet")
    t.loc[0, "target_id"] = "Q9ZZZ9"
    t.to_parquet(d / "edge_resources.parquet", index=False)
    assert any("edge_resources" in p and "not an edge" in p for p in pw.check(d))
    (d / "edge_resources.parquet").unlink()
    with pytest.raises(FormatError, match="edge_resources"):
        pw.read(d)
    # a copy of only manifest.json, nodes and edges is not the network its manifest names: an error, not a warning
    want = f"{d}: the manifest names edge_resources, but there is no edge_resources.parquet or edge_resources.csv"
    assert pw.check(d) == [want]


def test_filter_and_around_keep_the_rows_of_the_edges_they_keep(cache):
    net = build(ENTITIES, sources=["omnipath"], cache=cache, edge_resources=True)
    for sub in (net.filter(edge_type="enzyme->site"), net.around("Q9ZZB2-S-8-phospho")):
        assert set(map(tuple, sub.edge_resources[KEY].values)) == set(map(tuple, sub.edges[KEY].values))
        assert sub.manifest["edge_resources"]["rows"] == len(sub.edge_resources)


def test_the_command_line_flag(cache, tmp_path):
    ENTITIES.to_csv(tmp_path / "e.csv", index=False)
    assert main(["build", str(tmp_path / "e.csv"), "-o", str(tmp_path / "n"), "--sources", "omnipath",
                 "--cache", str(cache.root), "--offline", "--edge-resources"]) == 0
    assert (tmp_path / "n/edge_resources.parquet").is_file()


def test_the_manifest_records_the_file_and_its_sha256(cache, tmp_path):
    import hashlib
    import json

    net = build(ENTITIES, sources=["omnipath"], cache=cache, edge_resources=True)
    d = net.write(tmp_path / "n", csv=True)
    entry = json.loads((d / "manifest.json").read_text())["edge_resources"]
    for name, key in (("edge_resources.parquet", "sha256"), ("edge_resources.csv", "csv_sha256")):
        assert entry[key] == hashlib.sha256((d / name).read_bytes()).hexdigest()
    assert entry["file"] == "edge_resources.parquet" and entry["option"] == "edge_resources=True"
    assert pw.check(d) == []


def test_check_finds_a_changed_file_and_duplicate_rows(cache, tmp_path):
    net = build(ENTITIES, sources=["omnipath"], cache=cache, edge_resources=True)
    d = net.write(tmp_path / "n")
    t = pd.read_parquet(d / "edge_resources.parquet")
    pd.concat([t, t.iloc[:1]]).to_parquet(d / "edge_resources.parquet", index=False)
    problems = pw.check(d)
    assert any("sha256" in p for p in problems)
    assert any("edge_resources" in p and "twice" in p for p in problems)


def test_a_plain_network_written_over_one_with_the_file_does_not_keep_it(cache, tmp_path):
    build(ENTITIES, sources=["omnipath"], cache=cache, edge_resources=True).write(tmp_path / "n", csv=True)
    d = build(ENTITIES, sources=["omnipath"], cache=cache).write(tmp_path / "n", csv=True)
    assert not (d / "edge_resources.parquet").exists() and not (d / "edge_resources.csv").exists()
    assert pw.check(d) == []
    pd.DataFrame(columns=RESOURCE_COLUMNS).to_parquet(d / "edge_resources.parquet", index=False)
    assert any("not named in the manifest" in p for p in pw.check(d))
