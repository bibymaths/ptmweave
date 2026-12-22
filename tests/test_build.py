import hashlib

import pytest

import ptmweave as pw
from ptmweave.build import NonCommercialWarning, build
from ptmweave.cache import Cache, OfflineError
from ptmweave.connectors import SourceDisabled

from . import fake_sources
from .helpers import FIXTURES, seed_uniprot

ENTITIES = FIXTURES / "entities.csv"


@pytest.fixture
def cache(tmp_path, monkeypatch):
    fake_sources.install(monkeypatch)
    c = Cache(tmp_path / "cache", offline=False)     # fake fetches write locally; nothing touches the network
    seed_uniprot(c)
    return c


def pairs(net):
    return sorted(zip(net.edges["source_id"], net.edges["target_id"], net.edges["edge_type"]))


def test_subgraph_on_the_entities(cache):
    net = build(ENTITIES, sources=["fake"], cache=cache)
    assert pairs(net) == [
        ("Q9ZZA1", "Q9ZZB2", "protein-protein"),          # KINA listed; SUBB covered by its site
        ("Q9ZZA1", "Q9ZZB2-S-8-phospho", "enzyme->site"),
        ("Q9ZZB2-S-8-phospho", "Q9ZZA1-S-15-phospho", "ptm<->ptm"),
    ]
    inputs = set(net.nodes.loc[net.nodes["in_input"], "id"])
    assert inputs == {"Q9ZZA1", "Q9ZZB2-S-8-phospho", "Q9ZZA1-S-15-phospho"}
    assert not net.nodes.set_index("id").loc["Q9ZZB2", "in_input"]  # only its site was listed
    assert net.nodes.set_index("id").loc["Q9ZZB2-S-8-phospho", "gene"] == "SUBB"


def test_unmapped_entities_are_reported_with_reasons(cache):
    net = build(ENTITIES, sources=["fake"], cache=cache)
    reasons = {u["entity"]: u["reason"] for u in net.manifest["unmapped"]}
    assert reasons["NOPE1"] == "not found in the mapping table"
    assert "does not match" in reasons["SUBB T8 phospho"]
    assert reasons["SB2"].startswith("ambiguous synonym")
    assert reasons["SUBB S19"] == "site without a ptm value"
    assert len(reasons) == 4


def test_expand_upstream_one_step(cache):
    net = build(ENTITIES, sources=["fake"], expand="upstream:1", cache=cache)
    added = set(pairs(net)) - set(pairs(build(ENTITIES, sources=["fake"], cache=cache)))
    assert added == {("Q9ZZD4", "Q9ZZB2-S-8-phospho", "enzyme->site"), ("Q9ZZC3", "Q9ZZB2", "tf->gene"),
                     ("X0ZZF6", "Q9ZZA1-S-15-phospho", "enzyme->site")}
    assert not net.nodes.set_index("id").loc["Q9ZZD4", "in_input"]
    assert "Q9ZZB2-T-12-phospho" not in set(net.nodes["id"])   # an unmeasured site is never added
    with pytest.raises(ValueError, match="upstream:1"):
        build(ENTITIES, sources=["fake"], expand="upstream:2", cache=cache)


def test_evidence_and_score_filters(cache):
    net = build(ENTITIES, sources=["fake"], expand="upstream:1", min_evidence="curated", cache=cache)
    assert set(net.edges["evidence_class"]) == {"curated"}
    net = build(ENTITIES, sources=["fake"], expand="upstream:1", min_score={"fake": 0.5}, cache=cache)
    assert ("Q9ZZD4", "Q9ZZB2-S-8-phospho", "enzyme->site") not in pairs(net)          # 0.4
    assert ("Q9ZZA1", "Q9ZZB2", "protein-protein") not in pairs(net)                   # no score
    assert net.manifest["filters"]["min_score"] == {"fake": 0.5}
    with pytest.raises(ValueError, match="not in the build"):
        build(ENTITIES, sources=["fake"], min_score={"other": 1}, cache=cache)
    with pytest.raises(ValueError, match="min_evidence"):
        build(ENTITIES, sources=["fake"], min_evidence="good", cache=cache)


def test_expression_filter_on_added_regulators(cache, monkeypatch):
    with pytest.warns(NonCommercialWarning, match="Fake expression"):
        net = build(ENTITIES, sources=["fake"], expand="upstream:1", expressed_in="liver",
                    expression_source="fakeexpr", cache=cache)
    regulators = set(net.edges["source_id"]) - {"Q9ZZA1", "Q9ZZB2-S-8-phospho"}
    assert regulators == {"Q9ZZD4"}            # TFC not expressed in liver; DUPF only in brain
    assert "fakeexpr" in net.manifest["sources"]
    assert net.manifest["licences"]["non_commercial"]
    monkeypatch.setattr(fake_sources, "NO_DATA", ["X0ZZF6"])
    with pytest.warns(NonCommercialWarning):
        net = build(ENTITIES, sources=["fake"], expand="upstream:1", expressed_in="BTO:X1",
                    expression_source="fakeexpr", cache=cache)
    assert "X0ZZF6" in set(net.edges["source_id"])          # no data: kept, and listed
    assert net.manifest["filters"]["expression_no_data"] == ["X0ZZF6"]
    with pytest.raises(ValueError, match="needs expand"):
        build(ENTITIES, sources=["fake"], expressed_in="liver", expression_source="fakeexpr", cache=cache)


def test_manifest_records_input_sources_and_licences(cache, tmp_path):
    net = build(ENTITIES, sources=["fake"], cache=cache)
    m = net.manifest
    assert m["format"] == "ptmweave-network/1" and m["ptmweave_version"] == pw.__version__
    assert m["input"] == {"file": "entities.csv", "sha256": hashlib.sha256(ENTITIES.read_bytes()).hexdigest(), "rows": 7}
    assert set(m["sources"]) == {"uniprot", "fake"}
    f = m["sources"]["fake"]["files"][0]
    assert f["url"] == "fixture://fake" and len(f["sha256"]) == 64 and f["retrieved"]
    assert m["sources"]["uniprot"]["version"] == "fixture-2026_01"
    lic = m["licences"]
    assert "CC BY 4.0" in lic["licences"]
    assert any(x.startswith("UniProt: CC BY 4.0") for x in lic["licences"])
    assert lic["non_commercial"] is False and lic["no_redistribution"] is False
    assert pw.check(net.write(tmp_path / "net")) == []


def test_non_commercial_source_is_opt_in_and_announced(cache):
    with pytest.warns(NonCommercialWarning, match="Fake NC"):
        net = build(ENTITIES, sources=["fake", "fakenc"], cache=cache)
    assert net.manifest["licences"]["non_commercial"] is True
    assert any("Fake NC" in n for n in net.manifest["licences"]["notes"])
    assert "CC BY-NC 4.0" in net.manifest["licences"]["licences"]


def test_default_sources_are_the_on_edge_sources(cache, monkeypatch):
    from ptmweave import connectors
    defaults = connectors.default_sources()
    assert "fake" in defaults and "fakenc" not in defaults and "uniprot" not in defaults


def test_disabled_sources_and_offline(cache, tmp_path):
    with pytest.raises(SourceDisabled, match="fakeoff is off"):
        build(ENTITIES, sources=["fake", "fakeoff"], cache=cache)
    with pytest.raises(ValueError, match="not edges or sites"):
        build(ENTITIES, sources=["uniprot"], cache=cache)
    offline = Cache(tmp_path / "empty", offline=True)
    with pytest.raises(OfflineError, match="ptmweave fetch uniprot"):
        build(ENTITIES, sources=["fake"], cache=offline)


def test_user_mapping_table_and_dataframe_input(cache):
    import pandas as pd
    mapping = pd.DataFrame({"uniprot": ["Q9ZZA1", "Q9ZZB2"], "gene": ["KINA", "SUBB"]})
    ents = pd.DataFrame({"gene": ["KINA", "SUBB"], "residue": [None, "S"], "position": [None, "8"], "ptm": [None, "phospho"]})
    net = build(ents, sources=["fake"], mapping=mapping, cache=cache)
    assert "uniprot" not in net.manifest["sources"]
    assert any("user table" in n for n in net.manifest["licences"]["notes"])
    assert ("Q9ZZA1", "Q9ZZB2-S-8-phospho", "enzyme->site") in pairs(net)


def test_rows_not_used_are_grouped_by_reason():
    from ptmweave.build import group_reasons
    got = group_reasons({"enzsub: substrate: residue R7 does not match the canonical sequence of Q9ZZB2 (S7)": 2,
                         "enzsub: substrate: residue T9 does not match the canonical sequence of Q9ZZA1-2 (K9)": 1,
                         "enzsub: ambiguous gene symbol: Q9ZZB2, Q9ZZD4": 4})
    assert got == {"enzsub: ambiguous gene symbol: <accession>, <accession>": 4,
                   "enzsub: substrate: residue Rn does not match the canonical sequence of <accession> (Sn)": 2,
                   "enzsub: substrate: residue Tn does not match the canonical sequence of <accession> (Kn)": 1}


@pytest.mark.parametrize("column", ["sites", "postion"])
def test_build_rejects_unknown_entity_columns(cache, column):
    import pandas as pd
    entities = pd.DataFrame({"uniprot": ["Q9ZZA1"], column: ["S15"]})
    with pytest.raises(ValueError, match=rf"unknown column.*{column}.*known:"):
        build(entities, sources=["fake"], cache=cache)


def test_build_rejects_options_for_unused_source(cache):
    with pytest.raises(ValueError, match="source_options names sources not in the build.*omnipth"):
        build(ENTITIES, sources=["fake"], cache=cache, source_options={"omnipth": {}})
