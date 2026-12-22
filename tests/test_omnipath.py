"""OmniPath connector, on invented fixtures (tests/fixtures/omnipath): every resource name, licence, id and PMID is made up."""
import pandas as pd
import pytest

import ptmweave as pw
from ptmweave.build import NonCommercialWarning, build
from ptmweave.cache import Cache
from ptmweave.connectors import omnipath, uniprot
from ptmweave.ids import Resolver
from ptmweave.network import EDGE_COLUMNS, EDGE_TYPES, EVIDENCE

from .helpers import FIXTURES, seed, seed_uniprot


def seed_omnipath(cache, version="omnipath-server 0.0.0-fixture"):
    for file in omnipath.FILES.values():
        seed(cache, "omnipath", file, f"omnipath/{file}", version=version)


@pytest.fixture
def cache(tmp_path):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    seed_omnipath(c)
    return c


@pytest.fixture
def resolver(cache):
    return Resolver.from_table(uniprot.read(cache))


def edges(df):
    return {(r.source_id, r.target_id, r.edge_type): r for r in df.itertuples()}


def test_read_commercial_default(cache, resolver):
    df = omnipath.read(cache, resolver)
    assert set(EDGE_COLUMNS) | {"source_gene", "target_gene"} <= set(df.columns)
    assert set(df["edge_type"]) <= set(EDGE_TYPES) and set(df["evidence_class"]) <= set(EVIDENCE)
    assert set(df["source_db"]) == {"omnipath"} and set(df["db_version"]) == {"omnipath-server 0.0.0-fixture"}
    e = edges(df)
    assert set(e) == {
        ("Q9ZZA1", "Q9ZZB2-S-8-phospho", "enzyme->site"),
        ("Q9ZZD4", "Q9ZZB2-S-8-phospho", "enzyme->site"),
        ("Q9ZZA1", "Q9ZZB2-T-12-phospho", "enzyme->site"),
        ("Q9ZZC3", "Q9ZZB2", "tf->gene"),
        ("Q9ZZC3", "Q9ZZD4", "tf->gene"),
        ("Q9ZZA1", "Q9ZZB2", "protein-protein"),
        ("Q9ZZD4", "Q9ZZA1", "protein-protein"),
        # complexes expanded into their members
        ("Q9ZZA1", "Q9ZZB2-T-20-phospho", "enzyme->site"),
        ("Q9ZZD4", "Q9ZZB2-T-20-phospho", "enzyme->site"),
        ("Q9ZZC3", "Q9ZZA1", "tf->gene"),
        ("Q9ZZD4", "Q9ZZA1", "tf->gene"),
    }
    # two rows merged; only the commercial resource's evidence kept; score = distinct (resource, PMID) pairs
    k = e[("Q9ZZA1", "Q9ZZB2-S-8-phospho", "enzyme->site")]
    assert (k.sign, k.score, k.reference, k.licence, k.resources) == (1, 2.0, "PMID:1000001;PMID:1000004", "CC BY 4.0", "ResA")
    assert (k.source_gene, k.target_gene) == ("KINA", "SUBB")
    assert e[("Q9ZZD4", "Q9ZZB2-S-8-phospho", "enzyme->site")].sign == -1          # dephosphorylation
    mimp = e[("Q9ZZA1", "Q9ZZB2-T-12-phospho", "enzyme->site")]
    assert (mimp.evidence_class, mimp.score) == ("predicted", 0.0) and pd.isna(mimp.reference)
    tf = e[("Q9ZZC3", "Q9ZZB2", "tf->gene")]
    assert (tf.reference, tf.licence, tf.sign) == ("PMID:1000021", "CC BY 4.0", 1)   # composite resource left out
    assert e[("Q9ZZC3", "Q9ZZD4", "tf->gene")].sign == 0                              # stimulation and inhibition
    assert e[("Q9ZZD4", "Q9ZZA1", "protein-protein")].sign == -1
    assert df.duplicated(["source_id", "target_id", "edge_type"]).sum() == 0
    assert df.attrs["licence_flags"] == {"non_commercial": False, "no_redistribution": True}   # ResND: noderiv


def test_dropped_rows_are_counted_with_reasons(cache, resolver):
    d = omnipath.read(cache, resolver).attrs["dropped"]
    assert d.pop("enzsub: no resource whose licence allows commercial use") == 3
    assert d.pop("collectri: no resource whose licence allows commercial use") == 1
    assert d.pop("omnipath: source is not a protein (CHEBI id)") == 1
    assert d.pop("omnipath: interaction type 'transcriptional' is not post_translational") == 1
    assert d.pop("enzsub: enzyme: accession not in the mapping table (obsolete, secondary, or another species?)") == 1
    rest = sorted(d)
    assert len(rest) == 2 and all(r.startswith("enzsub: substrate: ") for r in rest)
    assert any("does not match" in r for r in rest) and any("frobnylation" in r for r in rest)


def test_read_academic_keeps_all_resources(cache, resolver):
    df = omnipath.read(cache, resolver, licence="academic")
    e = edges(df)
    k = e[("Q9ZZA1", "Q9ZZB2-S-8-phospho", "enzyme->site")]
    assert (k.score, k.licence, k.resources) == (3.0, "CC BY 4.0; CC BY-NC 4.0", "ResA;ResNC")
    assert e[("X0ZZF6", "Q9ZZA1-S-15-phospho", "enzyme->site")].evidence_class == "high-throughput"
    assert ("Q9ZZD4", "Q9ZZA1-S-15-phospho", "enzyme->site") in e
    assert e[("Q9ZZA1", "Q9ZZB2-S-19-phospho", "enzyme->site")].licence == "ResUnknown: licence not confirmed"
    assert e[("Q9ZZC3", "Q9ZZB2", "tf->gene")].licence == "CC BY 4.0; Composite"
    assert df.attrs["unconfirmed_resources"] == ["FakeComposite", "ResUnknown"]
    assert df.attrs["licence_flags"] == {"non_commercial": True, "no_redistribution": True}
    assert not any("commercial use" in r for r in df.attrs["dropped"])


def test_datasets_option_and_flags(cache, resolver):
    df = omnipath.read(cache, resolver, datasets=["enzsub", "collectri"])
    assert set(df["edge_type"]) == {"enzyme->site", "tf->gene"}
    assert df.attrs["licence_flags"] == {"non_commercial": False, "no_redistribution": False}
    with pytest.raises(ValueError, match="unknown datasets"):
        omnipath.read(cache, resolver, datasets=["kinaseextra"])
    with pytest.raises(ValueError, match="licence"):
        omnipath.read(cache, resolver, licence="ignore")
    with pytest.raises(ValueError, match="unknown option.*unknown_option"):
        omnipath.read(cache, resolver, unknown_option=1)


def test_meta(cache):
    m = omnipath.meta(cache)
    assert m["non_commercial"] is False and "commercial use" in m["licence"]
    assert m["version"] == "omnipath-server 0.0.0-fixture"
    assert {f["file"] for f in m["files"]} == set(omnipath.FILES.values())
    a = omnipath.meta(cache, licence="academic")
    assert a["non_commercial"] is True and "non-commercial" in a["licence"]
    assert omnipath.meta()["files"] == []


def test_fetch_requests(tmp_path, monkeypatch):
    c = Cache(tmp_path / "c")
    calls = []

    def fake_download(source, url, file, *, licence, version=None, params=None, version_header=None, timeout=300):
        calls.append((url, file, params, version))
        folder = c.folder(source)
        folder.mkdir(parents=True, exist_ok=True)
        (folder / file).write_text("Hello, this is the omnipath-server 9.9.9. Welcome!\n" if file == "about.txt" else "x\n")
        return c.add(source, file, url=url, licence=licence, version=version)

    monkeypatch.setattr(c, "download", fake_download)
    recs = omnipath.fetch(c)
    assert [x[1] for x in calls] == ["about.txt", "resources.json", "enzsub.tsv", "collectri.tsv", "omnipath.tsv"]
    assert calls[0][0] == "https://omnipathdb.org/about"
    assert calls[1][:3] == ("https://omnipathdb.org/resources", "resources.json", {"format": "json"})
    assert calls[2][0] == "https://omnipathdb.org/enzsub"
    assert calls[2][2] == {"genesymbols": "yes", "organisms": "9606", "fields": "sources,references,curation_effort"}
    assert calls[3][0] == calls[4][0] == "https://omnipathdb.org/interactions"
    assert calls[3][2]["datasets"] == "collectri" and calls[4][2]["datasets"] == "omnipath"
    assert calls[4][2]["fields"] == "sources,references,curation_effort,type"
    assert all("license" not in (p or {}) for _, _, p, _ in calls)
    assert {x[3] for x in calls[1:]} == {"omnipath-server 9.9.9"}
    assert recs[0]["version"] == "omnipath-server 9.9.9"
    calls.clear()
    omnipath.fetch(c, datasets=["enzsub"])
    assert [x[1] for x in calls] == ["about.txt", "resources.json", "enzsub.tsv"]


def test_build_end_to_end(cache, tmp_path):
    net = build(FIXTURES / "entities.csv", sources=["omnipath"], expand="upstream:1", cache=cache)
    pairs = set(zip(net.edges["source_id"], net.edges["target_id"], net.edges["edge_type"]))
    assert pairs == {("Q9ZZA1", "Q9ZZB2-S-8-phospho", "enzyme->site"), ("Q9ZZA1", "Q9ZZB2", "protein-protein"),
                     ("Q9ZZD4", "Q9ZZB2-S-8-phospho", "enzyme->site"), ("Q9ZZC3", "Q9ZZB2", "tf->gene"),
                     ("Q9ZZC3", "Q9ZZA1", "tf->gene"), ("Q9ZZD4", "Q9ZZA1", "tf->gene")}   # from a TF complex
    src = net.manifest["sources"]["omnipath"]
    assert src["complexes"]["mode"] == "members" and src["complexes"]["rows_expanded"] == 2
    assert src["non_commercial"] is False and src["rows_not_used"]
    assert pw.check(net.write(tmp_path / "n")) == []
    with pytest.warns(NonCommercialWarning, match="OmniPath"):
        nc = build(FIXTURES / "entities.csv", sources=["omnipath"], expand="upstream:1", cache=cache,
                   source_options={"omnipath": {"licence": "academic"}})
    assert ("X0ZZF6", "Q9ZZA1-S-15-phospho", "enzyme->site") in set(
        zip(nc.edges["source_id"], nc.edges["target_id"], nc.edges["edge_type"]))
    assert nc.manifest["licences"]["non_commercial"] is True
    assert pw.check(nc.write(tmp_path / "nc")) == []


@pytest.mark.live
def test_live_fetch_and_read(tmp_path):
    c = Cache(tmp_path / "live")
    uniprot.fetch(c)
    resolver = Resolver.from_table(uniprot.read(c))
    omnipath.fetch(c)
    df = omnipath.read(c, resolver)
    assert len(df) > 0
    assert set(EDGE_COLUMNS) <= set(df.columns)
    assert set(df["edge_type"]) == {"enzyme->site", "tf->gene", "protein-protein"}
    assert omnipath.meta(c)["version"].startswith("omnipath-server")


def test_complexes_are_expanded_into_members(cache, resolver):
    df = omnipath.read(cache, resolver)
    e = edges(df)
    tf = e[("Q9ZZD4", "Q9ZZA1", "tf->gene")]
    assert (tf.source_gene, tf.target_gene, tf.reference, tf.sign) == ("REGD", "KINA", "PMID:1000023", 1)
    assert e[("Q9ZZA1", "Q9ZZB2-T-20-phospho", "enzyme->site")].source_gene == "KINA"   # member's own gene
    assert df.attrs["complexes"] == {"mode": "members", "rows_expanded": 2, "edges_from_complexes": 4,
                                     "edges_only_from_complexes": 4}
    dropped = omnipath.read(cache, resolver, complexes="drop")
    assert len(dropped) == 7
    assert dropped.attrs["dropped"]["enzsub: enzyme is a complex (complexes='drop')"] == 1
    assert dropped.attrs["dropped"]["collectri: source is a complex (complexes='drop')"] == 1
    with pytest.raises(ValueError, match="complexes"):
        omnipath.read(cache, resolver, complexes="split")


def test_complex_with_an_unmapped_member_is_not_used(cache, resolver):
    from ptmweave.connectors.omnipath import _proteins
    assert _proteins(resolver, "COMPLEX:Q9ZZA1_Q9ZZD4", "source") == ([("Q9ZZA1", "KINA"), ("Q9ZZD4", "REGD")], None)
    members, why = _proteins(resolver, "COMPLEX:Q9ZZA1_P99999", "source")
    assert members == [] and why.startswith("source is a complex with a member that does not map")


# ---------- resources that set no_redistribution ----------

def test_resources_that_set_no_redistribution_are_named(cache, resolver):
    df = omnipath.read(cache, resolver)
    assert df.attrs["no_redistribution_resources"] == {"ResND": "noderiv"}
    assert "excluded_resources" not in df.attrs
    academic = omnipath.read(cache, resolver, licence="academic").attrs["no_redistribution_resources"]
    assert academic == {"FakeComposite": "composite", "ResND": "noderiv", "ResUnknown": "unknown"}


@pytest.mark.parametrize("value", [True, "true", "TRUE"])
def test_exclude_no_redistribution(cache, resolver, value):
    before = edges(omnipath.read(cache, resolver))
    df = omnipath.read(cache, resolver, exclude_no_redistribution=value)
    assert set(before) - set(edges(df)) == {("Q9ZZD4", "Q9ZZA1", "protein-protein")}       # its only resource: ResND
    assert df.attrs["excluded_resources"] == {"ResND": "noderiv"}
    assert df.attrs["no_redistribution_resources"] == {}
    assert df.attrs["licence_flags"]["no_redistribution"] is False
    assert df.attrs["dropped"]["omnipath: every resource excluded (no redistribution)"] == 1


def test_exclusion_removes_only_the_excluded_evidence(cache, resolver):
    df = omnipath.read(cache, resolver, licence="academic", exclude_no_redistribution=True)
    e = edges(df)
    assert e[("Q9ZZC3", "Q9ZZB2", "tf->gene")].licence == "CC BY 4.0"                      # FakeComposite left out
    assert ("Q9ZZA1", "Q9ZZB2-S-19-phospho", "enzyme->site") not in e                      # only ResUnknown
    assert set(df.attrs["excluded_resources"]) == {"FakeComposite", "ResND", "ResUnknown"}
    assert df.attrs["unconfirmed_resources"] == []


@pytest.mark.parametrize("value", ["yes", "1", "", None, 1])
def test_exclude_option_takes_true_or_false_only(cache, resolver, value):
    with pytest.raises(ValueError, match="exclude_no_redistribution"):
        omnipath.read(cache, resolver, exclude_no_redistribution=value)


@pytest.mark.parametrize("how", [{}, {"use_graph": False}, {"use_index": False}])
def test_manifest_reports_and_excludes_resources(cache, tmp_path, how):
    entities = pd.DataFrame({"gene": ["REGD", "KINA"]})          # the ResND edge lies between these two
    net = build(entities, sources=["omnipath"], cache=cache, **how)
    src = net.manifest["sources"]["omnipath"]
    assert src["no_redistribution_resources"] == {"ResND": {"sharing": "noderiv", "edges": 1}}
    assert "excluded_resources" not in src and net.manifest["licences"]["no_redistribution"] is True
    text = net.summary(print_it=False)
    assert "ResND (noderiv, 1 edge)" in text

    without = build(entities, sources=["omnipath"], cache=cache, **how,
                    source_options={"omnipath": {"exclude_no_redistribution": "true"}})
    src = without.manifest["sources"]["omnipath"]
    assert src["excluded_resources"] == {"ResND": "noderiv"} and src["no_redistribution_resources"] == {}
    assert without.manifest["licences"]["no_redistribution"] is False
    assert len(without.edges) == len(net.edges) - 1
    assert "excluded from omnipath: ResND (noderiv)" in without.summary(print_it=False)
    assert pw.check(without.write(tmp_path / "n")) == []


def test_resources_behind_no_edge_of_the_network_are_still_named(cache):
    net = build(pd.DataFrame({"gene": ["SUBB"]}), sources=["omnipath"], cache=cache)
    assert net.manifest["sources"]["omnipath"]["no_redistribution_resources"] == \
        {"ResND": {"sharing": "noderiv", "edges": 0}}


def test_licences_command_names_the_resources(cache, tmp_path, capsys):
    from ptmweave.cli import main

    net = tmp_path / "net"
    build(pd.DataFrame({"gene": ["REGD", "KINA"]}), sources=["omnipath"], cache=cache).write(net)
    assert main(["licences", str(net)]) == 0
    assert "ResND (noderiv, 1 edge)" in capsys.readouterr().out
