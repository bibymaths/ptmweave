"""The identifier rules published as a data file (issue #14): the file says what the code does."""
import json
import re
from importlib import resources
from pathlib import Path

import pytest

from ptmweave import ids

ROOT = Path(__file__).resolve().parents[1]
PACKAGED = resources.files("ptmweave").joinpath("schema/id-rules-v1.json")


def test_the_packaged_file_is_what_the_code_says():
    assert json.loads(PACKAGED.read_text()) == ids.rules()


def test_the_repository_copy_is_the_packaged_file():
    assert (ROOT / "schema/id-rules-v1.json").read_text() == PACKAGED.read_text()


def test_the_patterns_use_no_python_only_syntax():
    text = PACKAGED.read_text()
    assert "(?P<" not in text and "\\A" not in text and "\\Z" not in text


@pytest.mark.parametrize("text", ["P04637", "Q9ZZA1", "A0A024R161", "O15530", "R3HDM1", "P04637-2", "p04637",
                                  "TP53", "P0463", "A0A024R1610", "Q9ZZA1-S-8-phospho"])
def test_the_accession_pattern_agrees_with_the_code(text):
    rule = re.compile(ids.rules()["accession"]["pattern"])
    assert bool(rule.match(text)) == bool(ids.ACCESSION.match(text))


@pytest.mark.parametrize("text", ["P04637-2", "P04637-1", "P04637", "P04637-", "P04637-2a", "HLA-A"])
def test_the_isoform_pattern_agrees_with_the_code(text):
    m = re.compile(ids.rules()["isoform"]["pattern"]).match(text)
    want = ids.ISOFORM.match(text)
    assert bool(m) == bool(want)
    if m:
        assert (m[1], m[2]) == (want["acc"], want["iso"])


@pytest.mark.parametrize("text", ["P04637-S-15-phospho", "Q9ZZA1-K-120-acetyl", "P04637-B-15-phospho",
                                  "P04637-S-15-phosphorylation", "P04637-S-x-phospho", "P04637", "P04637-S-15"])
def test_the_site_pattern_agrees_with_parse_id(text):
    rule = re.compile(ids.rules()["site_id"]["pattern"])
    try:
        is_site = ids.parse_id(text)["kind"] == "site"
    except ValueError:
        is_site = False
    assert bool(rule.match(text)) == is_site


def test_every_ptm_spelling_is_listed():
    published = ids.rules()["ptm"]["names"]
    assert published == {k: list(v) for k, v in ids.PTM_ALIASES.items()}
    for name, aliases in published.items():
        for alias in aliases:
            assert ids.ptm_name(alias.upper()) == name
