"""``pw.map`` and ``ptmweave map``: one output row per input row, resolved once, never guessed. All ids are invented."""
import pandas as pd
import pytest

import ptmweave as pw
from ptmweave.cache import Cache
from ptmweave.cli import main

from .helpers import seed, seed_uniprot

COLUMNS = ["input_row", "input", "id", "accession", "gene", "residue", "position", "ptm", "status", "reason"]


@pytest.fixture
def cache(tmp_path):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    return c


def one(cache, **row):
    out = pw.map(pd.DataFrame([row]), cache=cache)
    assert list(out.columns) == COLUMNS and len(out) == 1
    return {k: (None if pd.isna(v) else v) for k, v in out.iloc[0].items()}


def test_gene_accession_entry_name_and_synonym(cache):
    for name in ("KINA", "Q9ZZA1", "KINA_HUMAN", "ka1"):
        r = one(cache, protein=name)
        assert (r["id"], r["accession"], r["gene"], r["status"]) == ("Q9ZZA1", "Q9ZZA1", "KINA", "ok"), name
        assert r["residue"] is None and r["position"] is None and r["ptm"] is None


def test_site_from_columns_and_from_site_text(cache):
    for row in ({"gene": "SUBB", "residue": "s", "position": "8", "ptm": "Phosphorylation"},
                {"uniprot": "Q9ZZB2", "site": "S8", "ptm": "p"}):
        r = one(cache, **row)
        assert (r["id"], r["residue"], r["position"], r["ptm"], r["status"]) == \
            ("Q9ZZB2-S-8-phospho", "S", 8, "phospho", "ok")


@pytest.mark.parametrize("row, status, accession", [
    ({"gene": "NOPE1"}, "unknown", None),
    ({"gene": "SB2"}, "ambiguous_gene", None),
    ({"gene": "SB2", "residue": "S", "position": "8", "ptm": "phospho"}, "ambiguous_gene", None),
    ({"uniprot": "Q9ZZB2-2", "residue": "S", "position": "8", "ptm": "phospho"}, "isoform", None),
    ({"uniprot": "Q9ZZB2-1", "residue": "S", "position": "8", "ptm": "phospho"}, "isoform", None),   # W-4
    ({"protein": "Q9ZZB2-1", "site": "S8", "ptm": "phospho"}, "isoform", None),
    ({"gene": "SUBB", "residue": "T", "position": "8", "ptm": "phospho"}, "residue_mismatch", "Q9ZZB2"),
    ({"gene": "SUBB", "residue": "S", "position": "900", "ptm": "phospho"}, "residue_mismatch", "Q9ZZB2"),
    ({"gene": "SUBB", "residue": "S", "position": "8"}, "unknown", "Q9ZZB2"),            # no ptm
    ({"gene": "SUBB", "ptm": "phospho"}, "unknown", "Q9ZZB2"),                           # ptm but no site
    ({"gene": "SUBB", "residue": "S", "ptm": "phospho"}, "unknown", "Q9ZZB2"),           # no position
    ({"gene": "SUBB", "residue": "S", "position": "8", "ptm": "wiggle"}, "unknown", "Q9ZZB2"),
    ({"gene": ""}, "unknown", None),
])
def test_refusals_have_a_status_and_a_reason_and_no_id(cache, row, status, accession):
    r = one(cache, **row)
    assert (r["status"], r["id"], r["accession"]) == (status, None, accession)
    assert r["reason"]


def test_accession_and_gene_that_disagree_are_not_guessed(cache):
    r = one(cache, uniprot="Q9ZZA1", gene="SUBB")
    assert (r["status"], r["id"], r["accession"]) == ("unknown", None, None)
    assert "SUBB" in r["reason"] and "Q9ZZA1" in r["reason"]
    assert one(cache, uniprot="Q9ZZB2", gene="SB2")["status"] == "ok"        # a synonym of that accession


def test_protein_isoform_maps_to_its_protein_and_says_so(cache):
    r = one(cache, uniprot="Q9ZZA1-2")
    assert (r["id"], r["status"]) == ("Q9ZZA1", "ok") and "isoform" in r["reason"]


def test_build_reports_a_site_on_isoform_1_as_unmapped(cache):
    entities = pd.DataFrame({"uniprot": ["Q9ZZB2-1", "Q9ZZB2"], "residue": "S", "position": 8, "ptm": "phospho"})
    net = pw.build(entities, sources=[], cache=cache)
    assert [u["entity"].split()[0] for u in net.manifest["unmapped"]] == ["Q9ZZB2-1"]
    assert "Q9ZZB2-S-8-phospho" in set(net.nodes["id"])


def test_statuses_and_columns_are_the_contract():
    """phoskintime and ptmcurve refuse a status or a column they do not know: change them only by agreement."""
    from ptmweave.idmap import STATUSES

    assert STATUSES == ("ok", "unknown", "isoform", "ambiguous_gene", "residue_mismatch")
    assert COLUMNS == ["input_row", "input", "id", "accession", "gene", "residue", "position", "ptm", "status",
                       "reason"]


def test_one_row_per_input_row_in_order(cache):
    df = pd.DataFrame({"gene": ["KINA", "NOPE1", "KINA"]})
    out = pw.map(df, cache=cache)
    assert out["input_row"].tolist() == [1, 2, 3] and out["status"].tolist() == ["ok", "unknown", "ok"]


def test_float_positions_from_a_dataframe(cache):
    df = pd.DataFrame({"gene": ["SUBB", "KINA"], "residue": ["S", None], "position": [8, None], "ptm": ["p", None]})
    assert pw.map(df, cache=cache)["id"].tolist() == ["Q9ZZB2-S-8-phospho", "Q9ZZA1"]


@pytest.mark.parametrize("frame", [{"gene": ["KINA"], "pvalue": [0.1]}, {"residue": ["S"], "position": ["8"]}])
def test_unknown_columns_and_no_identifier_column_are_errors(cache, frame):
    with pytest.raises(ValueError, match="pvalue|uniprot, gene or protein"):
        pw.map(pd.DataFrame(frame), cache=cache)


def test_a_table_without_sequences_says_the_residue_was_not_checked(tmp_path):
    table = pd.DataFrame({"uniprot": ["Q9ZZA1"], "gene": ["KINA"]})
    out = pw.map(pd.DataFrame({"gene": ["KINA"], "site": ["S8"], "ptm": ["p"]}), mapping=table,
                 cache=Cache(tmp_path, offline=True))
    assert out.loc[0, "status"] == "ok" and "not checked" in out.loc[0, "reason"]


def test_cli_writes_the_table(cache, tmp_path, capsys):
    entities = tmp_path / "e.csv"
    entities.write_text("gene,residue,position,ptm\nSUBB,S,8,phospho\nSB2,,,\n")
    out = tmp_path / "idmap.csv"
    assert main(["map", str(entities), "-o", str(out), "--cache", str(cache.root), "--offline"]) == 0
    got = pd.read_csv(out)
    assert list(got.columns) == COLUMNS and got["status"].tolist() == ["ok", "ambiguous_gene"]
    assert got["position"].tolist()[0] == 8
    assert "ambiguous_gene 1" in capsys.readouterr().out


def test_build_accepts_float_positions_from_a_dataframe(cache):
    from ptmweave.connectors import omnipath

    for file in omnipath.FILES.values():
        seed(cache, "omnipath", file, f"omnipath/{file}")
    df = pd.DataFrame({"gene": ["SUBB", "KINA"], "residue": ["S", None], "position": [8, None], "ptm": ["p", None]})
    net = pw.build(df, sources=["omnipath"], cache=cache)
    assert net.manifest["unmapped"] == []


# ---------- a key column, so callers join by key ----------

def test_key_column_is_passed_through_first_and_as_written(cache, tmp_path):
    f = tmp_path / "e.csv"
    f.write_text("Sample_ID,gene\n007,KINA\nNA,NOPE1\n007,SUBB\n")
    out = pw.map(f, key="Sample_ID", cache=cache)
    assert list(out.columns) == ["Sample_ID", *COLUMNS]
    assert out["Sample_ID"].tolist() == ["007", "NA", "007"]              # verbatim; keys need not be unique
    assert out["status"].tolist() == ["ok", "unknown", "ok"]


def test_key_from_a_dataframe_keeps_its_values(cache):
    df = pd.DataFrame({"row": [30, 10], "gene": ["SUBB", "KINA"]}, index=[5, 9])
    out = pw.map(df, key="row", cache=cache)
    assert out["row"].tolist() == [30, 10] and out["id"].tolist() == ["Q9ZZB2", "Q9ZZA1"]


@pytest.mark.parametrize("key, frame, message", [
    ("sample", {"gene": ["KINA"]}, "no column"),
    ("gene", {"gene": ["KINA"]}, "cannot be the key"),
    ("status", {"status": ["a"], "gene": ["KINA"]}, "cannot be the key"),
    ("k", {"k": [None], "gene": ["KINA"]}, "empty"),
    ("k", {"k": [" "], "gene": ["KINA"]}, "empty"),
])
def test_a_bad_key_is_an_error(cache, key, frame, message):
    with pytest.raises(ValueError, match=message):
        pw.map(pd.DataFrame(frame), key=key, cache=cache)


def test_cli_key(cache, tmp_path):
    f, out = tmp_path / "e.csv", tmp_path / "m.csv"
    f.write_text("uid,gene\nx1,KINA\n")
    assert main(["map", str(f), "-o", str(out), "--key", "uid", "--cache", str(cache.root), "--offline"]) == 0
    assert pd.read_csv(out).columns.tolist() == ["uid", *COLUMNS]
