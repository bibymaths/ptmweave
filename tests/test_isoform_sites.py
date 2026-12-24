"""``map(..., isoforms="window")``: a site on a numbered isoform gets the canonical id when its 15-residue window occurs
exactly once in the canonical sequence (#12). Opt-in; without it nothing changes. Every sequence and id is invented
(tests/fixtures/uniprot_isoforms)."""
import pandas as pd
import pytest

import ptmweave as pw
from ptmweave import connectors
from ptmweave.cache import Cache, OfflineError
from ptmweave.cli import main

from .helpers import FIXTURES, seed, seed_uniprot

MAPPING = FIXTURES / "uniprot_isoforms" / "mapping.csv"
COLUMNS = ["input_row", "input", "id", "accession", "gene", "residue", "position", "ptm", "status", "reason"]
WINDOW_COLUMNS = COLUMNS + ["source_accession", "source_position"]


def seed_isoforms(cache):
    from ptmweave.connectors import uniprot_isoforms
    return seed(cache, "uniprot_isoforms", uniprot_isoforms.FILE, "uniprot_isoforms/uniprot_human_reviewed_isoforms.tsv",
                compress=True, version="fixture-2026_01")


@pytest.fixture
def cache(tmp_path):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    seed_isoforms(c)
    return c


def site(protein, residue, position, ptm="phospho", **more):
    return {"uniprot": protein, "residue": residue, "position": str(position), "ptm": ptm, **more}


def run(cache, *rows, **kw):
    out = pw.map(pd.DataFrame(list(rows)), mapping=MAPPING, cache=cache, isoforms="window", **kw)
    assert list(out.columns) == WINDOW_COLUMNS
    return [{k: (None if pd.isna(v) else v) for k, v in r.items()} for r in out.to_dict("records")]


def one(cache, row):
    return run(cache, row)[0]


@pytest.mark.parametrize("row, sid, position", [
    (site("Q9ZZW1-2", "S", 16), "Q9ZZW1-S-23-phospho", 23),      # another position on the canonical sequence
    (site("Q9ZZW1-2", "T", 14), "Q9ZZW1-T-21-phospho", 21),
    (site("Q9ZZW2-1", "Y", 13), "Q9ZZW2-Y-15-phospho", 15),      # -1 with its own sequence: the window decides
    (site("Q9ZZW1-1", "S", 10), "Q9ZZW1-S-10-phospho", 10),      # -1 is UniProt's displayed isoform
    (site("Q9ZZW2-2", "S", 6), "Q9ZZW2-S-6-phospho", 6),         # the displayed isoform is -2
    ({"protein": "Q9ZZW1-2", "site": "S16", "ptm": "p"}, "Q9ZZW1-S-23-phospho", 23),
])
def test_a_window_found_once_gives_the_canonical_id(cache, row, sid, position):
    r = one(cache, row)
    assert (r["id"], r["accession"], r["gene"], r["position"], r["status"]) == \
        (sid, sid.split("-")[0], "ISOA" if sid.startswith("Q9ZZW1") else "ISOB", position, "mapped_from_isoform")
    given = row.get("uniprot") or row["protein"]
    assert (r["source_accession"], r["source_position"]) == (given, int(row.get("position") or row["site"][1:]))
    assert "window" in r["reason"]


@pytest.mark.parametrize("row, words", [
    (site("Q9ZZW1-3", "Y", 16), "does not occur in the canonical sequence of Q9ZZW1"),
    (site("Q9ZZW3-2", "S", 10), "occurs 2 times in the canonical sequence of Q9ZZW3"),
    (site("Q9ZZW1-9", "S", 10), "no sequence for Q9ZZW1-9"),
    (site("Q9ZZW4-2", "S", 2), "no sequence for Q9ZZW4-2"),
    (site("Q9ZZW1-2", "T", 16), "residue T16 is not on Q9ZZW1-2 (S16)"),
    (site("Q9ZZW1-2", "S", 99), "position 99 is beyond Q9ZZW1-2"),
])
def test_otherwise_the_site_stays_isoform_with_the_reason(cache, row, words):
    r = one(cache, row)
    assert (r["id"], r["accession"], r["status"]) == (None, None, "isoform")
    assert words in r["reason"], r["reason"]
    assert (r["source_accession"], r["source_position"]) == (row["uniprot"], int(row["position"]))
    assert r["position"] == int(row["position"])              # the input's position, as without the option


def test_other_rows_are_as_without_the_option(cache):
    rows = [site("Q9ZZW1", "S", 23), {"uniprot": "Q9ZZW1-2"}, {"gene": "NOPE1"}, site("Q9ZZW1", "T", 23)]
    plain = pw.map(pd.DataFrame(rows), mapping=MAPPING, cache=cache)
    window = pw.map(pd.DataFrame(rows), mapping=MAPPING, cache=cache, isoforms="window")
    pd.testing.assert_frame_equal(window[COLUMNS], plain)
    assert window["source_accession"].isna().tolist() == [True, False, True, True]   # a protein on an isoform too
    assert window["source_position"].isna().all()


def test_without_the_option_nothing_changes(cache):
    out = pw.map(pd.DataFrame([site("Q9ZZW1-2", "S", 16)]), mapping=MAPPING, cache=cache)
    assert list(out.columns) == COLUMNS
    assert (out.loc[0, "status"], pd.isna(out.loc[0, "id"])) == ("isoform", True)


# ---------- two rows, one id (owner's decision of 2026-12-24) ----------

def test_a_canonical_row_keeps_its_id_and_the_isoform_row_is_not_mapped(cache):
    canonical, isoform = run(cache, site("Q9ZZW1", "S", 23), site("Q9ZZW1-2", "S", 16))
    assert (canonical["id"], canonical["status"]) == ("Q9ZZW1-S-23-phospho", "ok")
    assert (isoform["id"], isoform["accession"], isoform["status"], isoform["position"]) == (None, None, "isoform", 16)
    assert "Q9ZZW1-S-23-phospho" in isoform["reason"] and "input row 1" in isoform["reason"]


def test_isoform_rows_that_share_an_id_without_a_canonical_row_are_none_mapped(cache):
    a, b, other = run(cache, site("Q9ZZW1-2", "S", 23), site("Q9ZZW1-4", "S", 23), site("Q9ZZW1-2", "T", 14))
    for r, peer in ((a, "input row 2"), (b, "input row 1")):
        assert (r["id"], r["status"]) == (None, "isoform")
        assert "Q9ZZW1-S-30-phospho" in r["reason"] and peer in r["reason"], r["reason"]
    assert other["status"] == "mapped_from_isoform"


def test_the_same_isoform_site_twice_is_no_conflict(cache):
    a, b = run(cache, site("Q9ZZW1-2", "T", 24), site("Q9ZZW1-2", "t", 24, ptm="Phosphorylation"))
    assert a["id"] == b["id"] == "Q9ZZW1-T-31-phospho" and a["status"] == b["status"] == "mapped_from_isoform"


def test_another_ptm_is_another_id(cache):
    a, b = run(cache, site("Q9ZZW1", "S", 23), site("Q9ZZW1-2", "S", 16, ptm="glcnac"))
    assert (a["status"], b["status"], b["id"]) == ("ok", "mapped_from_isoform", "Q9ZZW1-S-23-glcnac")


# ---------- the optional peptide column ----------

@pytest.mark.parametrize("peptide, status, words", [
    ("WNVTPsR", "mapped_from_isoform", "window"),
    ("WNVTPSR;TPsRAEDLK", "mapped_from_isoform", "window"),
    ("GGEGHKLYQWNVTPsR", "isoform", "peptide GGEGHKLYQWNVTPSR does not occur in the canonical sequence of Q9ZZW1"),
    ("WNVTPsR;GGEGHK", "isoform", "peptide GGEGHK does not occur"),
    ("", "isoform", "no peptide"),
    ("WNVTP[+80]sR", "isoform", "is not a sequence of amino acid letters"),
])
def test_with_a_peptide_every_peptide_must_be_in_the_canonical_sequence(cache, peptide, status, words):
    r = one(cache, site("Q9ZZW1-2", "S", 16, peptide=peptide))
    assert r["status"] == status and words in r["reason"], r["reason"]


def test_the_peptide_column_does_not_touch_canonical_rows(cache):
    r = one(cache, site("Q9ZZW1", "S", 23, peptide="NOTHERE"))
    assert (r["status"], r["id"]) == ("ok", "Q9ZZW1-S-23-phospho")


def test_the_peptide_column_needs_the_option(cache):
    with pytest.raises(ValueError, match="peptide"):
        pw.map(pd.DataFrame([site("Q9ZZW1-2", "S", 16, peptide="WNVTPsR")]), mapping=MAPPING, cache=cache)
    with pytest.raises(ValueError, match="peptide"):
        pw.build(pd.DataFrame([site("Q9ZZW1-2", "S", 16, peptide="WNVTPsR")]), sources=[], mapping=MAPPING,
                 cache=cache)


# ---------- inputs, source, command line ----------

def test_an_unknown_isoforms_value_is_refused(cache):
    with pytest.raises(ValueError, match="isoforms"):
        pw.map(pd.DataFrame([site("Q9ZZW1-2", "S", 16)]), mapping=MAPPING, cache=cache, isoforms="drop-suffix")


def test_offline_without_the_isoform_table_says_what_to_fetch(tmp_path):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    with pytest.raises(OfflineError, match="ptmweave fetch uniprot_isoforms"):
        pw.map(pd.DataFrame([site("Q9ZZW1-2", "S", 16)]), mapping=MAPPING, cache=c, isoforms="window")


def test_a_canonical_sequence_that_differs_between_the_tables_is_not_used(cache, tmp_path):
    table = pd.read_csv(MAPPING, dtype=str)
    table.loc[table.uniprot == "Q9ZZW1", "sequence"] = table.loc[table.uniprot == "Q9ZZW1", "sequence"].str[:-1] + "W"
    other = tmp_path / "mapping.csv"
    table.to_csv(other, index=False)
    r = pw.map(pd.DataFrame([site("Q9ZZW1-2", "S", 16)]), mapping=other, cache=cache, isoforms="window").iloc[0]
    assert r["status"] == "isoform" and "differs from the mapping table's" in r["reason"]


def test_the_source_reads_sequences_and_the_displayed_isoform(cache):
    mod = connectors.module("uniprot_isoforms")
    seqs = mod.sequences(cache)
    assert seqs.sequence("Q9ZZW1-2").startswith("MGGEGH")
    assert seqs.sequence("Q9ZZW1-1") == seqs.canonical["Q9ZZW1"]           # displayed: the canonical sequence
    assert seqs.sequence("Q9ZZW2-2") == seqs.canonical["Q9ZZW2"]
    assert seqs.sequence("Q9ZZW2-1").startswith("MPPST")                   # -1 is not displayed here
    assert seqs.sequence("Q9ZZW1-9") is None
    entry = connectors.info("uniprot_isoforms")
    assert (entry["kind"], entry["status"], entry["licence"]) == ("mapping", "on", "CC BY 4.0")
    assert mod.PARAMS["includeIsoform"] == "true" and "cc_alternative_products" in mod.PARAMS["fields"]
    assert "uniprot_isoforms" not in connectors.default_sources()


def test_the_command_line(cache, tmp_path, capsys):
    entities = tmp_path / "e.csv"
    pd.DataFrame([site("Q9ZZW1-2", "S", 16, peptide="WNVTPsR"), site("Q9ZZW1", "S", 10)]).to_csv(entities, index=False)
    out = tmp_path / "ids.csv"
    assert main(["map", str(entities), "-o", str(out), "--mapping", str(MAPPING), "--cache", str(cache.root),
                 "--offline", "--isoforms", "window"]) == 0
    table = pd.read_csv(out)
    assert list(table.columns) == WINDOW_COLUMNS
    assert table["status"].tolist() == ["mapped_from_isoform", "ok"]
    assert "mapped_from_isoform 1" in capsys.readouterr().out


@pytest.mark.live
def test_live_fetch_and_read(tmp_path):
    mod = connectors.module("uniprot_isoforms")
    c = Cache(tmp_path / "live")
    rec = mod.fetch(c)[0]
    assert rec["version"] and rec["sha256"]
    seqs = mod.sequences(c)
    assert len(seqs.canonical) > 20000 and len(seqs.isoforms) > 20000
    assert seqs.displayed.get("P04637-1") == "P04637" and seqs.sequence("P04637-2")
