"""Kinase -> TF-site edges (issue #22, from phoskintime#87) and the general OmniPath evidence option
min_curated_resources. Invented fixtures: the TF-site rows below copy OmniPath's enzsub format, not its rows."""
import pandas as pd
import pytest

import ptmweave as pw
from ptmweave.build import NonCommercialWarning, build
from ptmweave.cache import Cache
from ptmweave.cli import main
from ptmweave.connectors import omnipath, uniprot
from ptmweave.ids import Resolver

from . import fake_sources
from .helpers import FIXTURES, seed_uniprot
from .test_omnipath import seed_omnipath

# TFC (Q9ZZC3, sequence MTTEYKLPQ) is the TF of the fixture's TF->gene layer; T2 and Y5 are on its sequence
TF_ROWS = [
    "Q9ZZA1\tKINA\tQ9ZZC3\tTFC\tT\t2\tphosphorylation\tResA\tResA:1000020",
    "Q9ZZD4\tREGD\tQ9ZZC3\tTFC\tY\t5\tphosphorylation\tResA;ResSA\tResA:1000021;ResSA:1000022",
    "Q9ZZA1\tKINA\tQ9ZZC3\tTFC\tY\t5\tphosphorylation\tFake_MIMP\t",
    "X0ZZF6\tDUPF\tQ9ZZC3\tTFC\tT\t2\tphosphorylation\tPhosphoNetworks\tPhosphoNetworks:1000023",
]
ENTITIES = pd.DataFrame({"gene": ["SUBB", "SUBB"], "residue": [None, "S"], "position": [None, "8"],
                         "ptm": [None, "phospho"]})
T2, Y5 = "Q9ZZC3-T-2-phospho", "Q9ZZC3-Y-5-phospho"


@pytest.fixture
def cache(tmp_path):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    seed_omnipath(c)
    path = c.path("omnipath", omnipath.FILES["enzsub"])
    lines = (FIXTURES / "omnipath/enzsub.tsv").read_text().rstrip("\n").split("\n")
    header = lines[0].split("\t")
    rows = ["\t".join(r.split("\t") + [""] * (len(header) - len(r.split("\t")))) for r in TF_ROWS]
    path.write_text("\n".join(lines + rows) + "\n")
    c.add("omnipath", omnipath.FILES["enzsub"], url="fixture://omnipath/enzsub.tsv+tf", licence="fixture",
          version="omnipath-server 0.0.0-fixture")
    return c


def pairs(net, targets=(T2, Y5)):
    e = net.edges[net.edges["target_id"].isin(targets)]
    return sorted(zip(e["source_id"], e["target_id"], e["evidence_class"]))


def test_off_by_default_and_the_network_is_unchanged(cache):
    net = build(ENTITIES, sources=["omnipath"], expand="upstream:1", cache=cache)
    assert pairs(net) == [] and "tf_sites" not in net.manifest and "tf_sites" not in net.manifest["filters"]
    assert "min_curated_resources" not in net.manifest["sources"]["omnipath"].get("options", {})


@pytest.mark.parametrize("how", [{}, {"use_graph": False}, {"use_index": False}])
def test_the_kinases_of_the_tf_sites_are_added(cache, how):
    net = build(ENTITIES, sources=["omnipath"], expand="upstream:1", cache=cache, tf_sites=True, **how)
    # PhosphoNetworks' row is not used under the default licence="commercial" (its purpose is non_profit)
    assert pairs(net) == [("Q9ZZA1", T2, "curated"), ("Q9ZZA1", Y5, "predicted"), ("Q9ZZD4", Y5, "curated")]
    assert set(net.edges.loc[net.edges["target_id"].isin([T2, Y5]), "edge_type"]) == {"enzyme->site"}
    nodes = net.nodes.set_index("id")
    assert not nodes.loc[T2, "in_input"] and nodes.loc[T2, "gene"] == "TFC"
    rec = net.manifest["tf_sites"]
    assert rec["tfs"] == ["Q9ZZC3"] and rec["tfs_without_site_edges"] == []
    assert rec["sites"] == [T2, Y5] and rec["edges"] == 3 and rec["sources"] == {"omnipath": 3}
    assert net.manifest["filters"]["tf_sites"] is True
    assert pw.check(net.write(cache.root.parent / "n")) == []


def test_the_build_filters_apply_to_them(cache):
    net = build(ENTITIES, sources=["omnipath"], expand="upstream:1", cache=cache, tf_sites=True,
                min_evidence="curated")
    assert pairs(net) == [("Q9ZZA1", T2, "curated"), ("Q9ZZD4", Y5, "curated")]
    assert net.manifest["tf_sites"]["not_used"] == {"min_evidence": 1}


def test_a_network_without_tfs_says_so(cache):
    only = pd.DataFrame({"gene": ["KINA"], "residue": ["S"], "position": ["15"], "ptm": ["phospho"]})
    net = build(only, sources=["omnipath"], cache=cache, tf_sites=True)
    assert net.manifest["tf_sites"]["tfs"] == [] and net.manifest["tf_sites"]["edges"] == 0


def test_they_are_in_the_edge_resources_table(cache):
    net = build(ENTITIES, sources=["omnipath"], expand="upstream:1", cache=cache, tf_sites=True,
                edge_resources=True)
    r = net.edge_resources
    assert sorted(r.loc[r["target_id"] == Y5, "resource"]) == ["Fake_MIMP", "ResA", "ResSA"]


def test_the_command_line_flag(cache, tmp_path):
    ENTITIES.to_csv(tmp_path / "e.csv", index=False)
    assert main(["build", str(tmp_path / "e.csv"), "-o", str(tmp_path / "n"), "--sources", "omnipath", "--expand",
                 "upstream:1", "--cache", str(cache.root), "--offline", "--tf-sites"]) == 0
    assert T2 in set(pw.read(tmp_path / "n").nodes["id"])


def test_the_expression_filter_applies_to_their_kinases(tmp_path, monkeypatch):
    extra = [("Q9ZZD4", "Q9ZZC3-Y-5-phospho", "enzyme->site", 1, 0.5, "curated", "REGD", "TFC"),
             ("X0ZZF6", "Q9ZZC3-T-2-phospho", "enzyme->site", 1, 0.5, "curated", "DUPF", "TFC")]
    monkeypatch.setattr(fake_sources, "FAKE_EDGES", fake_sources.FAKE_EDGES + extra)
    fake_sources.install(monkeypatch)
    c = Cache(tmp_path / "cache", offline=False)     # fake fetches write locally; nothing touches the network
    seed_uniprot(c)
    ents = pd.DataFrame({"gene": ["SUBB", "TFC"]})   # TFC -> SUBB is in the network; no expand needed
    net = build(ents, sources=["fake"], tf_sites=True, cache=c)
    assert {s for s, _, _ in pairs(net)} == {"Q9ZZD4", "X0ZZF6"}
    with pytest.warns(NonCommercialWarning):
        net = build(ents, sources=["fake"], tf_sites=True, cache=c, expressed_in="liver",
                    expression_source="fakeexpr")
    assert {s for s, _, _ in pairs(net)} == {"Q9ZZD4"}          # DUPF is reported in brain only


# --- min_curated_resources: a general OmniPath option, no threshold by default ---

def test_min_curated_resources_counts_curated_primary_resources(cache):
    resolver = Resolver.from_table(uniprot.read(cache))
    every = omnipath.read(cache, resolver, licence="academic")
    two = omnipath.read(cache, resolver, licence="academic", min_curated_resources=2)
    assert len(two) < len(every)
    for names in two["resources"].str.split(";"):
        assert sum("_" not in r and omnipath.evidence_class(r) == "curated" for r in names) >= 2
    assert "edge: fewer than 2 curated primary resources" in two.attrs["dropped"]
    assert len(omnipath.read(cache, resolver, licence="academic", min_curated_resources=None)) == len(every)


def test_min_curated_resources_in_a_build(cache):
    # licence="academic" keeps both resources of the invented TF->gene row (ResA;FakeComposite), so the TF stays
    opts = {"licence": "academic", "min_curated_resources": 2}
    with pytest.warns(UserWarning):
        net = build(ENTITIES, sources=["omnipath"], expand="upstream:1", cache=cache, tf_sites=True,
                    source_options={"omnipath": opts})
    assert pairs(net) == [("Q9ZZD4", Y5, "curated")]
    assert net.manifest["sources"]["omnipath"]["options"] == opts


def test_min_curated_resources_from_the_command_line(cache, tmp_path):
    ENTITIES.to_csv(tmp_path / "e.csv", index=False)
    assert main(["build", str(tmp_path / "e.csv"), "-o", str(tmp_path / "n"), "--sources", "omnipath", "--expand",
                 "upstream:1", "--cache", str(cache.root), "--offline", "--tf-sites",
                 "--option", "omnipath.licence=academic", "--option", "omnipath.min_curated_resources=2"]) == 0
    assert pairs(pw.read(tmp_path / "n")) == [("Q9ZZD4", Y5, "curated")]


@pytest.mark.parametrize("bad", [0, -1, 1.5, "0", "2.5", "two", True])
def test_min_curated_resources_must_be_a_positive_whole_number(cache, bad):
    with pytest.raises(ValueError, match="min_curated_resources"):
        omnipath.read(cache, Resolver.from_table(uniprot.read(cache)), min_curated_resources=bad)
