import json

import pandas as pd
import pytest

import ptmweave as pw
from ptmweave.network import FormatError, schema


def test_round_trip_parquet(small_net, tmp_path):
    d = small_net.write(tmp_path / "net")
    assert sorted(p.name for p in d.iterdir()) == ["edges.parquet", "manifest.json", "nodes.parquet"]
    back = pw.read(d)
    pd.testing.assert_frame_equal(back.nodes, small_net.nodes)
    pd.testing.assert_frame_equal(back.edges, small_net.edges)
    assert back.manifest == json.loads(json.dumps(small_net.manifest))
    assert back.manifest["counts"] == {"nodes": 4, "edges": 4}


def test_round_trip_csv_only(small_net, tmp_path):
    d = small_net.write(tmp_path / "net", csv=True)
    (d / "nodes.parquet").unlink()
    (d / "edges.parquet").unlink()
    back = pw.read(d)
    pd.testing.assert_frame_equal(back.nodes, small_net.nodes)
    pd.testing.assert_frame_equal(back.edges, small_net.edges)


def test_written_network_passes_check(small_net, tmp_path):
    assert pw.check(small_net.write(tmp_path / "net")) == []


def test_schema_copies_are_identical():
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    assert (root / "schema/network-v1.schema.json").read_bytes() == \
        (root / "src/ptmweave/schema/network-v1.schema.json").read_bytes()
    assert schema()["$defs"]["manifest"]["properties"]["format"]["const"] == pw.FORMAT


def test_check_reports_schema_and_graph_problems(small_net, tmp_path):
    d = small_net.write(tmp_path / "net")
    edges = pd.read_parquet(d / "edges.parquet")
    edges.loc[0, "edge_type"] = "kinase->site"           # not a v1 edge type
    edges.loc[1, "target_id"] = "Q9ZZC3-Y-5-phospho"     # not a node
    edges.to_parquet(d / "edges.parquet", index=False)
    nodes = pd.read_parquet(d / "nodes.parquet")
    nodes.loc[nodes["id"] == "Q9ZZB2-S-10-phospho", "position"] = 11   # disagrees with its id
    nodes.to_parquet(d / "nodes.parquet", index=False)
    problems = pw.check(d)
    text = "\n".join(problems)
    assert "kinase->site" in text
    assert "Q9ZZC3-Y-5-phospho is not a node" in text
    assert "do not agree with its id" in text


def test_counts_mismatch_and_other_format_refused(small_net, tmp_path):
    d = small_net.write(tmp_path / "net")
    m = json.loads((d / "manifest.json").read_text())
    m["counts"]["edges"] = 99
    (d / "manifest.json").write_text(json.dumps(m))
    with pytest.raises(FormatError, match="counts"):
        pw.read(d)
    m["format"] = "ptmweave-network/3"
    (d / "manifest.json").write_text(json.dumps(m))
    assert "ptmweave-network/3" in pw.check(d)[0]
    with pytest.raises(FormatError, match="no manifest"):
        pw.read(tmp_path)


def test_manifest_requires_licence_summary(small_net, tmp_path):
    small_net.manifest.pop("licences")
    d = small_net.write(tmp_path / "net")
    assert any("licences" in p for p in pw.check(d))


def test_filter_summary_and_exports(small_net, tmp_path):
    kin = small_net.filter(edge_type="enzyme->site", min_score=0.5)
    assert list(kin.edges["target_id"]) == ["Q9ZZB2-S-10-phospho"]
    assert len(kin.nodes) == 4
    assert kin.manifest["filters"]["after_build"] == [{"edge_type": "enzyme->site", "min_score": 0.5}]
    assert "filters" not in small_net.manifest or not small_net.manifest["filters"].get("after_build")
    lean = small_net.filter(edge_type="tf->gene", drop_isolated=True)
    assert set(lean.nodes["id"]) == {"Q9ZZA1", "Q9ZZB2", "Q9ZZB2-S-10-phospho", "Q9ZZB2-T-20-phospho"}
    text = small_net.summary(print_it=False)
    assert "enzyme->site" in text and "NOPE1" in text and "CC BY 4.0" in text
    g = small_net.to_networkx()
    assert g.number_of_nodes() == 4 and g.number_of_edges() == 4
    assert g.nodes["Q9ZZB2-S-10-phospho"]["position"] == 10
    doc = small_net.to_cytoscape(tmp_path / "net.cyjs")
    assert json.loads((tmp_path / "net.cyjs").read_text()) == json.loads(json.dumps(doc))
    assert {e["data"]["source"] for e in doc["elements"]["edges"]} <= {n["data"]["id"] for n in doc["elements"]["nodes"]}


@pytest.mark.parametrize("table", ["nodes", "edges"])
@pytest.mark.parametrize("extension", ["parquet", "csv"])
def test_read_and_check_reject_unknown_columns(small_net, tmp_path, table, extension):
    d = small_net.write(tmp_path / "net", csv=extension == "csv")
    frame = getattr(small_net, table).assign(typo="invented")
    if extension == "parquet":
        frame.to_parquet(d / f"{table}.parquet", index=False)
    else:
        (d / f"{table}.parquet").unlink()
        frame.to_csv(d / f"{table}.csv", index=False)
    with pytest.raises(FormatError, match=rf"{table}.*unknown column.*typo"):
        pw.read(d)
    assert any(table in p and "typo" in p for p in pw.check(d))
