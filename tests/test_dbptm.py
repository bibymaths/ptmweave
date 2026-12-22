"""dbPTM (opt-in, sites only; adds no edges, reports sites in the manifest). Tested on an invented file in dbPTM's format (a gzip-compressed tar with one tab-separated member, no header)."""
import io
import re
import tarfile

import pandas as pd
import pytest

from ptmweave import connectors
from ptmweave.build import build
from ptmweave.cache import Cache
from ptmweave.connectors import dbptm, uniprot
from ptmweave.ids import Resolver

from .helpers import FIXTURES, seed_uniprot


@pytest.fixture
def cache(tmp_path):
    c = Cache(tmp_path / "cache")
    seed_uniprot(c)
    return c


def no_network(*args, **kwargs):
    raise AssertionError("no download may happen for a disabled source")


def seed_dbptm(cache, ptm_type="Phosphorylation"):
    data = (FIXTURES / "dbptm" / f"{ptm_type}.tsv").read_bytes()
    folder = cache.folder("dbptm")
    folder.mkdir(parents=True, exist_ok=True)
    with tarfile.open(folder / dbptm.file(ptm_type), "w:gz", format=tarfile.PAX_FORMAT) as tar:
        member = tarfile.TarInfo(ptm_type)
        member.size = len(data)
        tar.addfile(member, io.BytesIO(data))
    cache.add("dbptm", dbptm.file(ptm_type), url=f"fixture://dbptm/{ptm_type}.tsv", licence="fixture", version="fixture")


def test_status_opt_in_non_commercial_no_redistribution():
    i = connectors.info("dbptm")
    assert (i["status"], i["kind"], i["non_commercial"], i["redistribution"]) == ("opt-in", "sites", True, "no")
    assert "dbptm" not in connectors.default_sources()
    assert "not a licence" in " ".join(i["notes"].split())


def test_types(cache, monkeypatch):
    assert dbptm.types_for({"phospho", "acetyl", "unknownptm"}) == ["Acetylation", "Phosphorylation"]
    assert "Dephosphorylation" not in dbptm.TYPE_PTM and "O-linked Glycosylation" not in dbptm.TYPE_PTM
    monkeypatch.setattr(cache, "download", no_network)
    with pytest.raises(ValueError, match="not ones ptmweave maps"):
        dbptm.fetch(cache, types=["Dephosphorylation"])


def test_fetch_one_file_per_type(cache, monkeypatch):
    calls = []

    def fake_download(source, url, file, **kw):
        calls.append((url, file, kw["version_header"]))
        return {"file": file}

    monkeypatch.setattr(cache, "download", fake_download)
    dbptm.fetch(cache, types=["Phosphorylation", "N-linked Glycosylation"])
    assert calls == [
        ("https://biomics.lab.nycu.edu.tw/dbPTM/download/experiment/N-linked%20Glycosylation.gz",
         "N-linked_Glycosylation.tar.gz", "Last-Modified"),
        ("https://biomics.lab.nycu.edu.tw/dbPTM/download/experiment/Phosphorylation.gz", "Phosphorylation.tar.gz",
         "Last-Modified")]


def test_dbptm_url_and_file():
    assert dbptm.url("Phosphorylation") == "https://biomics.lab.nycu.edu.tw/dbPTM/download/experiment/Phosphorylation.gz"
    assert dbptm.url("N-linked Glycosylation").endswith("/experiment/N-linked%20Glycosylation.gz")
    assert dbptm.file("N-linked Glycosylation") == "N-linked_Glycosylation.tar.gz"


def test_dbptm_read(cache):
    seed_dbptm(cache)
    resolver = Resolver.from_table(uniprot.read(cache))
    df = dbptm.read(cache, resolver)
    assert list(df.columns) == dbptm.COLUMNS
    assert df["reference"].isna().tolist() == [False, False, True]      # no PMID: no reference
    assert df.fillna({"reference": "none"}).to_dict("records") == [
        {"id": "Q9ZZA1-S-15-phospho", "uniprot": "Q9ZZA1", "residue": "S", "position": 15, "ptm": "phospho",
         "reference": "PMID:11;PMID:22;PMID:33"},
        {"id": "Q9ZZB2-S-8-phospho", "uniprot": "Q9ZZB2", "residue": "S", "position": 8, "ptm": "phospho",
         "reference": "PMID:44"},
        {"id": "Q9ZZB2-T-12-phospho", "uniprot": "Q9ZZB2", "residue": "T", "position": 12, "ptm": "phospho",
         "reference": "none"},
    ]
    dropped = df.attrs["dropped"]
    assert dropped["duplicate site (references merged)"] == 1
    assert dropped["accession not in the mapping table (obsolete, secondary, or another species?)"] == 1
    assert dropped["not 6 tab-separated columns"] == 1
    assert sum(v for k, v in dropped.items() if k.startswith("residue S")) == 1    # S9 is E9 in the sequence
    assert sum(dropped.values()) == 4
    assert not [k for k in dropped if k.startswith("PTM type")]


def test_dbptm_read_restricted_to_proteins(cache):
    seed_dbptm(cache)
    resolver = Resolver.from_table(uniprot.read(cache))
    df = dbptm.read(cache, resolver, proteins=["Q9ZZB2"])
    assert set(df["uniprot"]) == {"Q9ZZB2"}
    assert df.attrs["dropped"]["protein not among the requested proteins"] == 2


def test_build_reports_sites_and_adds_no_edges(cache, monkeypatch):
    from ptmweave.build import NonCommercialWarning

    seed_dbptm(cache)
    monkeypatch.setattr(cache, "download", no_network)
    with pytest.warns(NonCommercialWarning, match="dbPTM"):
        net = build(FIXTURES / "entities.csv", sources=["dbptm"], cache=cache)
    assert net.edges.empty
    m = net.manifest["sources"]["dbptm"]
    st = m["sites"]
    assert st["references"] == {"Q9ZZA1-S-15-phospho": "PMID:11;PMID:22;PMID:33", "Q9ZZB2-S-8-phospho": "PMID:44"}
    assert (st["input_sites"], st["input_reported"], st["input_not_reported"]) == (2, 2, [])
    assert m["options"] == {"types": ["Phosphorylation"]} and m["index"]["used"] == "built"
    lic = net.manifest["licences"]
    assert lic["non_commercial"] is True and lic["no_redistribution"] is True
    assert any(x.startswith("dbPTM: ") for x in lic["licences"])
    assert "sites reported by dbptm" in net.summary(print_it=False)


def test_build_offline_without_the_file_says_so(tmp_path):
    c = Cache(tmp_path / "c", offline=True)
    seed_uniprot(c)
    from ptmweave.cache import OfflineError
    with pytest.raises(OfflineError, match="Phosphorylation not cached"):
        build(FIXTURES / "entities.csv", sources=["dbptm"], cache=c)


@pytest.mark.live
def test_live_fetch_and_read(tmp_path):
    c = Cache(tmp_path)
    from ptmweave.connectors import uniprot as up
    up.fetch(c)
    dbptm.fetch(c)
    df = dbptm.read(c, Resolver.from_table(up.read(c)))
    assert len(df) > 10_000 and set(df["ptm"]) == {"phospho"}


def test_drop_reasons_do_not_name_the_accession():
    """Real accessions hold letters: blanking only the digits left one reason per accession (about 1,500 of them)."""
    r = Resolver.from_table(pd.DataFrame({"uniprot": ["Q9ZZB2", "A0ZZX7"], "gene": ["B", "X"],
                                          "sequence": ["MSEQ", "MTEQ"]}))
    for sites in ([("Q9ZZB2-2", "S", 2), ("A0ZZX7-1", "T", 2)], [("Q9ZZB2", "T", 2), ("A0ZZX7", "T", 1)],
                  [("Q9ZZB2", "S", 90), ("A0ZZX7", "S", 800)]):
        reasons = {re.sub(r"\b[A-Z]n\b", "X", dbptm._reason_key(r.site(a, x, p, "phospho")[1])) for a, x, p in sites}
        assert len(reasons) == 1, reasons
        assert "<accession>" in reasons.pop()
