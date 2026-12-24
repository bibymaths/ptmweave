"""Network.unmapped, licences, reported, cytoscape and graph: tables and files from what a network already holds, on
invented networks (the shared example network, conftest small_net, the dbPTM fixtures)."""
import json

import pandas as pd
import pytest

import ptmweave as pw
from ptmweave._format import resource_lines
from ptmweave.build import NonCommercialWarning, build
from ptmweave.cache import Cache

from .helpers import FIXTURES, seed_uniprot
from .test_dbptm import no_network, seed_dbptm
from .test_example_network import EXAMPLE


def test_unmapped_is_the_manifest_list():
    net = pw.read(EXAMPLE)
    got = net.unmapped()
    assert list(got.columns) == ["entity", "reason"]
    assert got.to_dict("records") == net.manifest["unmapped"] == [{"entity": "NOPE1", "reason": "not found in the mapping table"}]


def test_unmapped_of_a_network_without_any_is_empty(small_net):
    small_net.manifest["unmapped"] = []
    got = small_net.unmapped()
    assert got.empty and list(got.columns) == ["entity", "reason"]


def test_licences_say_what_the_licences_command_prints():
    net = pw.read(EXAMPLE)
    got = net.licences()
    assert list(got["source"]) == list(net.manifest["sources"])
    for row in got.to_dict("records"):
        s = net.manifest["sources"][row["source"]]
        assert {k: row[k] for k in ("title", "version", "licence", "licence_url", "non_commercial", "redistribution",
                                    "citation")} == {k: s[k] for k in ("title", "version", "licence", "licence_url",
                                                                       "non_commercial", "redistribution", "citation")}
        assert row["resources"] == "; ".join(resource_lines(row["source"], s))
    assert list(got["non_commercial"]) == [False, True]
    assert got.attrs["licences"] == net.manifest["licences"]


def test_licences_name_the_resources_that_block_redistribution(small_net):
    small_net.manifest["sources"] = {"omnipath": {
        "title": "OmniPath", "version": "1", "licence": "per resource", "licence_url": "u", "non_commercial": False,
        "redistribution": "per-resource", "citation": "c",
        "no_redistribution_resources": {"ResND": {"sharing": "noderiv", "edges": 1}}}}
    assert small_net.licences()["resources"].tolist() == ["no-redistribution resources in omnipath: ResND (noderiv, 1 edge)"]


@pytest.fixture
def dbptm_net(tmp_path, monkeypatch):
    c = Cache(tmp_path / "cache", offline=False)
    seed_uniprot(c)
    seed_dbptm(c)
    monkeypatch.setattr(c, "download", no_network)
    with pytest.warns(NonCommercialWarning, match="dbPTM"):
        return build(FIXTURES / "entities.csv", sources=["dbptm"], cache=c)


def test_reported_is_the_dbptm_site_report(dbptm_net):
    got = dbptm_net.reported()
    refs = dbptm_net.manifest["sources"]["dbptm"]["sites"]["references"]
    assert list(got.columns) == ["site", "references"]
    assert dict(zip(got["site"], got["references"])) == refs
    assert list(got["site"]) == sorted(refs)


def test_reported_without_dbptm_in_the_build_is_refused():
    with pytest.raises(ValueError, match="dbptm"):
        pw.read(EXAMPLE).reported()


def test_cytoscape_writes_to_cytoscape_and_returns_the_path(small_net, tmp_path):
    path = small_net.cytoscape(tmp_path / "net.cyjs")
    assert path == tmp_path / "net.cyjs"
    assert json.loads(path.read_text()) == json.loads(json.dumps(small_net.to_cytoscape()))


def test_graph_is_to_networkx(small_net):
    g, want = small_net.graph(), small_net.to_networkx()
    assert type(g) is type(want)
    assert dict(g.nodes(data=True)) == dict(want.nodes(data=True))
    assert list(g.edges(data=True)) == list(want.edges(data=True))


def test_round_one_names_are_kept(small_net):
    for name in ("to_cytoscape", "to_networkx", "summary", "plot", "filter", "write", "regulators", "around"):
        assert callable(getattr(small_net, name))
    assert pd.DataFrame is type(small_net.unmapped())
