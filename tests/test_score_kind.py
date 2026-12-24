"""Every source says what its score means (manifest ``score_kind`` and ``score_range``), and ptmlink's provenance keys
fit a format v1 source entry."""
import copy

import pytest

from ptmweave import connectors
from ptmweave.build import build
from ptmweave.cache import Cache
from ptmweave.network import check

from .conftest import small_manifest
from .helpers import FIXTURES, seed, seed_uniprot

EXPECTED = {
    "omnipath": ("count", [0, None]),
    "kinase_library": ("percentile", [0, 100]),
    "ptmcode": ("none", None),
    "kinet": ("none", None),
    "dbptm": ("none", None),
    "proteomicsdb": ("none", None),
    "uniprot": ("none", None),
    "uniprot_isoforms": ("none", None),
}


def test_every_source_is_covered():
    assert set(connectors.sources()) == set(EXPECTED)


@pytest.mark.parametrize("name", sorted(EXPECTED))
def test_meta_has_score_kind_and_range(name):
    meta = connectors.source_meta(name)
    assert (meta["score_kind"], meta["score_range"]) == EXPECTED[name]


def test_built_manifest_has_score_kind_and_passes_check(tmp_path):
    from ptmweave.connectors import omnipath

    cache = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(cache)
    for file in omnipath.FILES.values():
        seed(cache, "omnipath", file, f"omnipath/{file}")
    net = build(FIXTURES / "entities.csv", sources=["omnipath"], expand="upstream:1", cache=cache)
    assert net.manifest["sources"]["omnipath"]["score_kind"] == "count"
    assert net.manifest["sources"]["uniprot"]["score_range"] is None
    assert check(net.write(tmp_path / "net")) == []


def test_ptmlink_provenance_keys_fit_a_source_entry(small_net, tmp_path):
    manifest = copy.deepcopy(small_manifest())
    manifest["sources"]["fake"].update(ptmlink_version="0.1.0", ptmlink_commit="0" * 40,
                                       kinase_library_sha256="0" * 64, score_kind="percentile", score_range=[0, 100])
    small_net.manifest = {**manifest, "counts": small_net.manifest["counts"]}
    assert check(small_net.write(tmp_path / "net")) == []
