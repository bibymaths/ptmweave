"""Kinase Library connector, through ptmlink's real Python API on an invented library (tests/fixtures/kinase_library).
No Kinase Library value is used. ptmlink is not on PyPI yet: without it, the tests that score are skipped."""
import shutil
import sys

import pandas as pd
import pytest

import ptmweave as pw
from ptmweave.build import NonCommercialWarning, build
from ptmweave.cache import Cache, OfflineError
from ptmweave.connectors import kinase_library as klc
from ptmweave.ids import Resolver

from .helpers import FIXTURES

LIBRARY = FIXTURES / "kinase_library/databases"
SITES = ["Q9ZZB2-S-8-phospho", "Q9ZZB2-Y-15-phospho"]
pytestmark = pytest.mark.filterwarnings("ignore::UserWarning:ptmweave.connectors.kinase_library")


def table(genes=("FAKA", "FAKB", "FAKC", "FAKY1", "FAKY2")) -> pd.DataFrame:
    """The invented proteins of the uniprot fixture, plus the invented kinases of the library."""
    base = pd.read_csv(FIXTURES / "uniprot/uniprot_human_reviewed.tsv", sep="\t", dtype=str)
    base.columns = ["uniprot", "entry_name", "gene", "synonyms", "sequence"]
    kinases = pd.DataFrame({"uniprot": [f"Q0FAK{i}" for i in range(1, 6)], "gene": list(genes)})
    return pd.concat([base, kinases], ignore_index=True)


@pytest.fixture
def resolver():
    return Resolver.from_table(table())


@pytest.fixture
def ptmlink():
    return pytest.importorskip("ptmlink")


@pytest.fixture
def cache(tmp_path, ptmlink):
    c = Cache(tmp_path / "cache", offline=True)
    klc.fetch(c, from_installed=str(LIBRARY))
    return c


def test_edges_are_ptmlinks_own(cache, resolver, ptmlink, tmp_path):
    df = klc.read(cache, resolver, sites=SITES, min_percentile=0)
    assert list(df.columns) == pw.network.EDGE_COLUMNS + ["source_gene", "target_gene"]
    ptmlink.score(pd.DataFrame({"site_id": SITES}), sequences=dict(resolver.sequence_of), library=LIBRARY,
                  min_percentile=0, out=tmp_path / "direct", cache=tmp_path / "direct-cache")
    theirs = ptmlink.read(tmp_path / "direct").edges.to_pandas()
    key = ["source_id", "target_id", "score"]
    assert sorted(map(tuple, df[key].values)) == sorted(map(tuple, theirs[key].values)) and len(df)
    assert set(df["source_db"]) == {"kinase_library"} and set(df["edge_type"]) == {"enzyme->site"}
    assert set(df["evidence_class"]) == {"predicted"} and set(df["sign"]) == {1}
    assert set(df["licence"]) == {"CC BY-NC-SA 3.0"} and df["reference"].str.startswith("doi:10.1038/").all()
    assert not df.duplicated(["source_id", "target_id"]).any()
    assert dict(zip(df["source_id"], df["source_gene"]))["Q0FAK1"] == "FAKA"
    assert set(df["target_gene"]) == {"SUBB"}


def test_provenance_of_the_run(cache, resolver, ptmlink):
    p = klc.read(cache, resolver, sites=SITES).attrs["provenance"]
    assert set(p) >= {"ptmlink_version", "ptmlink_commit", "kinase_library_sha256", "parity_library_verified"}
    assert p["ptmlink_version"] == ptmlink.__version__ and p["parity_library_verified"] is False


def test_sites_not_scored_are_counted(cache, resolver):
    sites = ["Q9ZZB2-K-6-acetyl", "Q9ZZB2-K-6-phospho", "Q9ZZQ9-S-2-phospho", "Q9ZZB2-S-9-phospho", "Q9ZZB2"]
    df = klc.read(cache, resolver, sites=sites)
    assert df.empty
    assert df.attrs["dropped"] == {
        "site: not a phosphosite": 1,
        "site: residue is not S, T or Y": 1,
        "site: no canonical sequence for its protein": 1,
        "site: residue does not match the canonical sequence": 1,
    }


def test_no_sites_scores_nothing(cache, resolver):
    df = klc.read(cache, resolver)
    assert df.empty and df.attrs["dropped"] == {}


def test_a_kinase_without_an_accession_is_resolved_by_gene_name(tmp_path, resolver, ptmlink):
    lib = tmp_path / "lib"
    shutil.copytree(LIBRARY, lib)
    info = lib / "kinase_data/kinome_information.tsv"
    info.write_text(info.read_text().replace("Q0FAK2", "").replace("Q0FAK3", ""))
    c = Cache(tmp_path / "cache", offline=True)
    klc.fetch(c, from_installed=str(lib))
    known = Resolver.from_table(table(genes=("FAKA", "FAKB", "OTHER", "FAKY1", "FAKY2")))   # FAKC is not in the table
    df = klc.read(c, known, sites=SITES[:1], min_percentile=0)
    assert "Q0FAK2" in set(df["source_id"]) and "Q0FAK3" not in set(df["source_id"])
    assert df.attrs["dropped"] == {"kinase: matrix not mapped to UniProt (not found in the mapping table)": 1}
    assert not df.duplicated(["source_id", "target_id"]).any()


@pytest.mark.parametrize("change, message", [
    (lambda e: e.assign(source_db="ptmlink:kinase_library"), "source_db"),
    (lambda e: pd.concat([e, e.head(1)]), "more than one edge"),
    (lambda e: e.assign(surprise=1), "surprise"),
    (lambda e: e.assign(score_kind="probability"), "score_kind"),
])
def test_edges_that_do_not_arrive_as_agreed_are_refused(cache, resolver, ptmlink, monkeypatch, change, message):
    real = ptmlink.read

    def altered(path):
        import pyarrow as pa

        b = real(path)
        edges = pa.Table.from_pandas(change(b.edges.to_pandas()), preserve_index=False)
        return type(b)(links=b.links, edges=edges, sites=b.sites, manifest=b.manifest, path=b.path)

    monkeypatch.setattr(ptmlink, "read", altered)
    with pytest.raises(ValueError, match=message):
        klc.read(cache, resolver, sites=SITES, min_percentile=0)


@pytest.mark.parametrize("call", [klc.fetch, lambda c, **k: klc.read(c, Resolver(), sites=SITES, **k)])
def test_an_unknown_option_is_an_error(tmp_path, call):
    with pytest.raises(ValueError, match="min_percentil"):
        call(Cache(tmp_path, offline=True), min_percentil=95)


def test_missing_ptmlink_says_how_to_install(monkeypatch, tmp_path, resolver):
    monkeypatch.setitem(sys.modules, "ptmlink", None)
    c = Cache(tmp_path, offline=True)
    with pytest.raises(ImportError, match="ptmlink"):
        klc.read(c, resolver, sites=SITES)
    with pytest.raises(ImportError, match="ptmlink"):
        klc.fetch(c)


def test_offline_without_a_library_says_what_to_run(tmp_path, resolver, ptmlink):
    with pytest.raises(OfflineError, match="ptmweave fetch kinase_library"):
        klc.read(Cache(tmp_path, offline=True), resolver, sites=SITES)
    with pytest.raises(OfflineError):
        klc.fetch(Cache(tmp_path, offline=True))


def test_build_end_to_end(tmp_path, ptmlink):
    c = Cache(tmp_path / "cache", offline=False)       # from_installed: nothing touches the network
    entities = pd.DataFrame({"gene": ["SUBB", "SUBB"], "residue": ["S", "Y"], "position": ["8", "15"],
                             "ptm": ["phospho", "phospho"]})
    with pytest.warns(NonCommercialWarning, match="Kinase Library"):
        net = build(entities, sources=["kinase_library"], mapping=table(), cache=c, expand="upstream:1",
                    source_options={"kinase_library": {"from_installed": str(LIBRARY), "min_percentile": 0}})
    src = net.manifest["sources"]["kinase_library"]
    assert len(net.edges) and net.manifest["licences"]["non_commercial"] is True
    assert src["score_kind"] == "percentile" and src["ptmlink_version"] == ptmlink.__version__
    assert "kinase_library_sha256" in src and "ptmlink_commit" in src
    assert pw.check(net.write(tmp_path / "n")) == []


@pytest.mark.live
def test_live_score_one_site(tmp_path, ptmlink):
    from ptmweave.connectors import uniprot

    c = Cache(tmp_path / "cache")
    uniprot.fetch(c)
    resolver = Resolver.from_table(uniprot.read(c))
    klc.fetch(c)
    df = klc.read(c, resolver, sites=["P04637-S-15-phospho"], min_percentile=0)
    assert len(df) > 100 and set(df["target_id"]) == {"P04637-S-15-phospho"}
    assert df["score"].between(0, 100).all() and set(df["source_id"]) <= resolver.accessions
    assert df.attrs["provenance"]["parity_library_verified"] is True
    assert len(df.attrs["provenance"]["kinase_library_sha256"]) == 64
