"""The per-source index in the cache (ptmweave.index), on the invented OmniPath fixtures."""
import pandas as pd
import pytest

from ptmweave import index
from ptmweave.build import NonCommercialWarning, build
from ptmweave.cache import Cache
from ptmweave.connectors import omnipath, uniprot
from ptmweave.ids import Resolver

from .helpers import FIXTURES, seed_uniprot
from .test_omnipath import seed_omnipath


@pytest.fixture
def cache(tmp_path):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    seed_omnipath(c)
    return c


def _build(cache, **kw):
    return build(FIXTURES / "entities.csv", sources=["omnipath"], expand="upstream:1", cache=cache, **kw)


def _edges(net):
    return net.edges.sort_values(["source_id", "target_id", "edge_type"], ignore_index=True)


def test_built_once_then_read_and_same_network(cache):
    first = _build(cache)
    assert first.manifest["sources"]["omnipath"]["index"]["used"] == "built"
    files = list((cache.folder("omnipath") / index.FOLDER).glob("*.parquet"))
    assert len(files) == 1
    second = _build(cache)
    ix = second.manifest["sources"]["omnipath"]["index"]
    assert ix["used"] == "cached" and ix["rows"] == len(omnipath.read(cache, Resolver.from_table(uniprot.read(cache))))
    plain = _build(cache, use_index=False)
    assert "index" not in plain.manifest["sources"]["omnipath"]
    pd.testing.assert_frame_equal(_edges(second), _edges(first))
    pd.testing.assert_frame_equal(_edges(plain), _edges(first))
    m1, m2 = first.manifest["sources"]["omnipath"], plain.manifest["sources"]["omnipath"]
    assert m1["rows_not_used"] == m2["rows_not_used"] and m1["complexes"] == m2["complexes"]
    assert first.nodes.equals(plain.nodes)


def test_key_changes_with_options_mapping_and_files(cache):
    table = uniprot.read(cache)
    fp = index.mapping_fingerprint(table)
    k = index.key(cache, "omnipath", fp, {})
    assert k == index.key(cache, "omnipath", fp, {})
    assert k != index.key(cache, "omnipath", fp, {"licence": "academic"})
    assert k != index.key(cache, "omnipath", index.mapping_fingerprint(table.iloc[:-1]), {})
    cache.add("omnipath", "enzsub.tsv", url="x", licence="y", version="v2")       # the same file again: same key
    assert k == index.key(cache, "omnipath", fp, {})
    path = cache.folder("omnipath") / "enzsub.tsv"
    path.write_text(path.read_text() + "\n")                                        # a new release: new key
    cache.add("omnipath", "enzsub.tsv", url="x", licence="y", version="v3")
    assert k != index.key(cache, "omnipath", fp, {})


def test_option_sets_get_their_own_index_and_clear(cache):
    _build(cache)
    with pytest.warns(NonCommercialWarning):
        nc = _build(cache, source_options={"omnipath": {"licence": "academic"}})
    assert nc.manifest["sources"]["omnipath"]["index"]["used"] == "built"
    assert len(list((cache.folder("omnipath") / index.FOLDER).glob("*.parquet"))) == 2
    assert index.clear(cache, "omnipath") == 2
    assert _build(cache).manifest["sources"]["omnipath"]["index"]["used"] == "built"


def test_targets_filter_reads_only_those_rows(cache):
    r = Resolver.from_table(uniprot.read(cache))
    fp = index.mapping_fingerprint(uniprot.read(cache))
    full, _ = index.read(cache, "omnipath", omnipath, r, fp, {})
    some, info = index.read(cache, "omnipath", omnipath, r, fp, {}, targets={"Q9ZZA1"})
    assert info["used"] == "cached" and set(some["target_id"]) == {"Q9ZZA1"}
    assert len(some) == (full["target_id"] == "Q9ZZA1").sum()
    none, _ = index.read(cache, "omnipath", omnipath, r, fp, {}, targets=set())
    assert none.empty and list(none.columns) == list(full.columns)
    assert some.attrs["dropped"] == full.attrs["dropped"]


@pytest.mark.parametrize("use_index,use_graph", [(False, False), (True, False), (True, True)])
def test_build_refuses_unknown_options_even_with_warm_cache(cache, use_index, use_graph):
    _build(cache, use_index=use_index, use_graph=use_graph)
    with pytest.raises(ValueError, match="omnipath: unknown option.*exclude_no_redistributon"):
        _build(cache, use_index=use_index, use_graph=use_graph,
               source_options={"omnipath": {"exclude_no_redistributon": True}})
