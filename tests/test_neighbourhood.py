"""Network.regulators and Network.around, on the invented networks of the tests (conftest small_net, the shared
example network)."""
import pandas as pd
import pytest

import ptmweave as pw
from ptmweave.network import EDGE_COLUMNS, EVIDENCE

from .test_example_network import EXAMPLE


def test_regulators_are_the_directed_edges_into_the_id(small_net):
    got = small_net.regulators("Q9ZZB2-T-20-phospho")
    e = small_net.edges
    want = e[(e["target_id"] == "Q9ZZB2-T-20-phospho") & e["edge_type"].isin(["enzyme->site", "tf->gene"])]
    assert list(got.columns) == EDGE_COLUMNS
    assert got.reset_index(drop=True).equals(want.reset_index(drop=True))
    assert list(got["source_id"]) == ["Q9ZZA1"]                    # the ptm<->ptm edge is not a regulator
    assert list(small_net.regulators("Q9ZZB2")["edge_type"]) == ["tf->gene"]


def test_regulators_strongest_evidence_first():
    net = pw.read(EXAMPLE)
    for target in set(net.edges["target_id"]):
        got = net.regulators(target)
        rank = [EVIDENCE.index(c) for c in got["evidence_class"]]
        assert rank == sorted(rank)
        e = net.edges
        want = e[(e["target_id"] == target) & e["edge_type"].isin(["enzyme->site", "tf->gene"])]
        assert len(got) == len(want)
        pd.testing.assert_frame_equal(got.sort_values(EDGE_COLUMNS[:3] + ["source_db"]).reset_index(drop=True),
                                      want.sort_values(EDGE_COLUMNS[:3] + ["source_db"]).reset_index(drop=True))


def test_regulators_of_a_node_without_any_is_an_empty_table(small_net):
    got = small_net.regulators("Q9ZZA1")
    assert got.empty and list(got.columns) == EDGE_COLUMNS


def test_an_id_not_in_the_network_is_refused_with_close_ids(small_net):
    with pytest.raises(KeyError, match="Q9ZZB2-S-10-phospho"):
        small_net.regulators("Q9ZZB2-S-11-phospho")
    with pytest.raises(KeyError, match="gene name.*Q9ZZA1"):
        small_net.around("KINA")


def test_around_depth_one_is_the_node_its_neighbours_and_their_edges(small_net):
    sub = small_net.around("Q9ZZB2-S-10-phospho")
    assert isinstance(sub, pw.Network)
    assert set(sub.nodes["id"]) == {"Q9ZZB2-S-10-phospho", "Q9ZZA1", "Q9ZZB2-T-20-phospho"}
    ids = set(sub.nodes["id"])
    e = small_net.edges
    want = e[e["source_id"].isin(ids) & e["target_id"].isin(ids)].reset_index(drop=True)
    pd.testing.assert_frame_equal(sub.edges, want)
    pd.testing.assert_frame_equal(sub.nodes, small_net.nodes[small_net.nodes["id"].isin(ids)].reset_index(drop=True))
    assert sub.manifest["counts"] == {"nodes": 3, "edges": 3}


def test_around_depth(small_net):
    assert set(small_net.around("Q9ZZB2", depth=0).nodes["id"]) == {"Q9ZZB2"}
    assert set(small_net.around("Q9ZZB2", depth=1).nodes["id"]) == {"Q9ZZB2", "Q9ZZA1"}
    assert len(small_net.around("Q9ZZB2", depth=2).nodes) == 4
    for bad in (-1, 1.5, True, "1"):
        with pytest.raises(ValueError, match="depth"):
            small_net.around("Q9ZZB2", depth=bad)


def test_around_is_recorded_in_the_manifest_as_filter_does(small_net, tmp_path):
    sub = small_net.around("Q9ZZB2", depth=2).filter(edge_type="enzyme->site")
    assert sub.manifest["filters"]["after_build"] == [{"around": "Q9ZZB2", "depth": 2}, {"edge_type": "enzyme->site"}]
    assert "after_build" not in small_net.manifest.get("filters", {})
    assert pw.check(sub.write(tmp_path / "n")) == []


def test_around_draws_with_the_networks_own_plot(small_net):
    pytest.importorskip("matplotlib")
    from matplotlib.figure import Figure

    fig = small_net.around("Q9ZZA1").plot()
    assert isinstance(fig, Figure)


def test_the_docs_example_runs_as_written(tmp_path):
    pytest.importorskip("matplotlib")
    import os
    import re
    import shutil
    import subprocess
    import sys
    from pathlib import Path

    page = (Path(__file__).resolve().parents[1] / "docs/python.md").read_text()
    section = page.split("## Read and ask", 1)[1]
    code = re.findall(r"```python\n(.*?)```", section, re.DOTALL)
    assert len(code) == 1
    shutil.copytree(EXAMPLE, tmp_path / "network")
    (tmp_path / "example.py").write_text(code[0])
    env = {**os.environ, "MPLBACKEND": "Agg"}             # the test machine has no display; the example sets nothing
    run = subprocess.run([sys.executable, "example.py"], check=False, cwd=tmp_path, env=env, capture_output=True,
                         text=True)
    assert run.returncode == 0, run.stderr
    assert "[{'around': 'Q9ZZA1', 'depth': 1}]" in run.stdout
    assert (tmp_path / "around_KINA.png").stat().st_size > 0
    assert "NOPE1" in run.stdout and (tmp_path / "network.cyjs").stat().st_size > 0
