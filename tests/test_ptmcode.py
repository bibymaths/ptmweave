"""PTMcode 2 connector, on invented fixtures that copy the file format (tests/fixtures/ptmcode/)."""
import gzip
import warnings

import pytest

import ptmweave as pw
from ptmweave.build import NonCommercialWarning, build
from ptmweave.cache import Cache
from ptmweave.connectors import ptmcode, uniprot
from ptmweave.ids import Resolver
from ptmweave.network import EDGE_COLUMNS

from .helpers import FIXTURES, seed, seed_uniprot

KINA_S15 = "Q9ZZA1-S-15-phospho"
SUBB_S8 = "Q9ZZB2-S-8-phospho"


@pytest.fixture
def cache(tmp_path):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    seed(c, "ptmcode", ptmcode.FILES["within"], "ptmcode/within.txt", compress=True, version="fixture-v2")
    seed(c, "ptmcode", ptmcode.FILES["between"], "ptmcode/between.txt", compress=True, version="fixture-v2")
    return c


@pytest.fixture
def resolver(cache):
    return Resolver.from_table(uniprot.read(cache))


def pairs(df):
    return {(s, t): e for s, t, e in zip(df["source_id"], df["target_id"], df["evidence_class"])}


EXPECTED = {
    ("Q9ZZA1-S-15-phospho", "Q9ZZA1-S-8-phospho"): "co-evolution",
    ("Q9ZZA1-K-5-acetyl", "Q9ZZA1-S-15-phospho"): "curated",            # manual + coevolution: strongest
    ("Q9ZZA1-S-15-phospho", "Q9ZZA1-T-14-phospho"): "predicted",        # structure distance
    ("Q9ZZA1-K-18-acetyl", "Q9ZZA1-K-18-ubiquitin"): "predicted",       # same residue (competition)
    ("Q9ZZB2-S-8-phospho", "Q9ZZB2-T-12-phospho"): "co-evolution",
    ("Q9ZZC3-T-2-phospho", "Q9ZZC3-Y-5-phospho"): "curated",
    (KINA_S15, SUBB_S8): "curated",                                      # both orders; one has the manual flag
    ("Q9ZZB2-S-19-phospho", "Q9ZZD4-S-3-phospho"): "predicted",
    ("Q9ZZB2-S-8-phospho", "Q9ZZE5-S-4-phospho"): "co-evolution",
}


def test_read_edges(cache, resolver):
    df = ptmcode.read(cache, resolver)
    assert list(df.columns) == [*EDGE_COLUMNS, "source_gene", "target_gene"]
    assert pairs(df) == EXPECTED
    assert (df["source_id"] < df["target_id"]).all()
    assert set(df["edge_type"]) == {"ptm<->ptm"}
    assert set(df["sign"]) == {0}
    assert df["score"].isna().all() and df["reference"].isna().all()
    assert set(df["source_db"]) == {"ptmcode"}
    assert set(df["licence"]) == {"CC BY-NC-SA 3.0"}
    assert set(df["db_version"]) == {"fixture-v2"}
    row = df[(df["source_id"] == KINA_S15) & (df["target_id"] == SUBB_S8)].iloc[0]
    assert (row["source_gene"], row["target_gene"]) == ("KINA", "SUBB")


def test_dropped_rows_are_counted_by_reason(cache, resolver):
    dropped = ptmcode.read(cache, resolver).attrs["dropped"]
    assert dropped == {
        "species other than Homo sapiens": 2,
        "no evidence flag set": 1,
        "propagated PTM (from an ortholog; include_propagated=False)": 2,
        "protein not resolved: not found in the mapping table": 1,
        "protein not resolved: ambiguous synonym": 1,
        "site not resolved: site residue does not match the canonical UniProt sequence": 1,
        "site not resolved: PTM 'inventedylation' is not known (see ptmweave.ids.PTM_ALIASES)": 1,
        "site not resolved: residue '' is not of the form S379": 1,
        "both PTMs map to the same site id": 1,
        "duplicate pair (both orders, or listed again)": 3,
    }


def test_include_propagated(cache, resolver):
    df = ptmcode.read(cache, resolver, include_propagated=True)
    added = set(pairs(df)) - set(EXPECTED)
    assert added == {("Q9ZZA1-S-3-phospho", "Q9ZZA1-T-4-phospho"), (KINA_S15, "Q9ZZB2-T-12-phospho")}
    assert not any(k.startswith("propagated") for k in df.attrs["dropped"])


def test_files_option_and_proteins_restriction(cache, resolver):
    within = ptmcode.read(cache, resolver, files=["within"])
    assert (KINA_S15, SUBB_S8) not in pairs(within)
    assert len(within) == 6
    assert len(ptmcode.read(cache, resolver, files="between")) == 3
    with pytest.raises(ValueError, match="files"):
        ptmcode.read(cache, resolver, files=["all"])
    with pytest.raises(ValueError, match="unknown option.*unknown_option"):
        ptmcode.read(cache, resolver, unknown_option=1)
    df = ptmcode.read(cache, resolver, proteins=["Q9ZZA1", "Q9ZZB2"])
    assert set(pairs(df)) == set(EXPECTED) - {("Q9ZZC3-T-2-phospho", "Q9ZZC3-Y-5-phospho"),
                                              ("Q9ZZB2-S-19-phospho", "Q9ZZD4-S-3-phospho"),
                                              ("Q9ZZB2-S-8-phospho", "Q9ZZE5-S-4-phospho")}
    assert df.attrs["dropped"]["outside the requested proteins"] == 3


def test_header_check(cache, resolver, tmp_path):
    path = cache.folder("ptmcode") / ptmcode.FILES["between"]
    path.write_bytes(gzip.compress(b"## Protein1\tSpecies\n\nA\tHomo sapiens\n"))
    with pytest.raises(ValueError, match="expected"):
        ptmcode.read(cache, resolver, files="between")


def test_fetch_requests_the_files_and_records_the_release(tmp_path, monkeypatch):
    c = Cache(tmp_path / "cache")
    calls = []

    def fake_download(source, url, file, *, licence, version=None, params=None, **kw):
        calls.append((source, url, file, licence, params))
        folder = c.folder(source)
        folder.mkdir(parents=True, exist_ok=True)
        fixture = "within.txt" if "within" in file else "between.txt"
        (folder / file).write_bytes(gzip.compress((FIXTURES / "ptmcode" / fixture).read_bytes()))
        return c.add(source, file, url=url, licence=licence, version=None, **{"last-modified": "Mon, 01 Jan 2001"})

    monkeypatch.setattr(c, "download", fake_download)
    recs = ptmcode.fetch(c)
    assert calls == [
        ("ptmcode", "https://ptmcode.embl.de/data/PTMcode2_associations_within_proteins.txt.gz",
         "PTMcode2_associations_within_proteins.txt.gz", "CC BY-NC-SA 3.0", None),
        ("ptmcode", "https://ptmcode.embl.de/data/PTMcode2_associations_between_proteins.txt.gz",
         "PTMcode2_associations_between_proteins.txt.gz", "CC BY-NC-SA 3.0", None),
    ]
    assert [r["version"] for r in recs] == ["Jan 1, 2001; PTMcode v2"] * 2
    assert recs[0]["last-modified"] == "Mon, 01 Jan 2001"
    calls.clear()
    ptmcode.fetch(c, files=["between"])
    assert [x[2] for x in calls] == [ptmcode.FILES["between"]]


def test_meta(cache):
    m = ptmcode.meta(cache)
    assert m["status"] == "opt-in" and m["non_commercial"] is True
    assert m["licence"] == "CC BY-NC-SA 3.0"
    assert m["version"] == "fixture-v2"
    assert {f["file"] for f in m["files"]} == set(ptmcode.FILES.values())


def test_build_end_to_end(cache, tmp_path):
    with pytest.warns(NonCommercialWarning, match="PTMcode 2"):
        net = build(FIXTURES / "entities.csv", sources=["ptmcode"], cache=cache)
    assert pairs(net.edges) == {(KINA_S15, SUBB_S8): "curated"}
    src = net.manifest["sources"]["ptmcode"]
    assert src["non_commercial"] is True
    assert src["index"]["used"] == "built"          # the whole table was read once, so nothing is "outside"
    assert "outside the requested proteins" not in src["rows_not_used"]
    with pytest.warns(NonCommercialWarning):
        plain = build(FIXTURES / "entities.csv", sources=["ptmcode"], cache=cache, use_index=False)
    assert pairs(plain.edges) == pairs(net.edges)
    assert plain.manifest["sources"]["ptmcode"]["rows_not_used"]["outside the requested proteins"] == 3
    assert net.manifest["licences"]["non_commercial"] is True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert pw.check(net.write(tmp_path / "n")) == []


@pytest.mark.live
def test_live_fetch_and_read(tmp_path):
    c = Cache(tmp_path / "cache")
    uniprot.fetch(c)
    recs = ptmcode.fetch(c, files=["within"])
    assert "PTMcode v2" in (recs[0]["version"] or "")
    df = ptmcode.read(c, Resolver.from_table(uniprot.read(c)), files=["within"],
                      proteins=["P04637", "P38398", "Q00987"])
    assert list(df.columns) == [*EDGE_COLUMNS, "source_gene", "target_gene"]
    assert set(df["edge_type"]) <= {"ptm<->ptm"}
    assert df.attrs["dropped"]["species other than Homo sapiens"] > 0
