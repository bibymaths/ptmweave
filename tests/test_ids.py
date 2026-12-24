import pandas as pd
import pytest

from ptmweave.cache import Cache
from ptmweave.connectors import uniprot
from ptmweave.ids import Resolver, parse_id, ptm_name, site_id

from .helpers import seed_uniprot


@pytest.fixture
def resolver(tmp_path):
    cache = Cache(tmp_path, offline=True)
    seed_uniprot(cache)
    return Resolver.from_table(uniprot.read(cache))


def test_canonical_ids_round_trip():
    sid = site_id("Q9ZZB2", "S", 10, "phospho")
    assert sid == "Q9ZZB2-S-10-phospho"
    assert parse_id(sid) == {"kind": "site", "uniprot": "Q9ZZB2", "residue": "S", "position": 10, "ptm": "phospho"}
    assert parse_id("Q9ZZB2")["kind"] == "protein"
    with pytest.raises(ValueError):
        parse_id("Q9ZZB2-S-x-phospho")


def test_ptm_spellings():
    assert ptm_name("Phosphorylation") == ptm_name("phospho") == "phospho"
    assert ptm_name("SUMOylation") == "sumo"
    assert ptm_name("N-linked Glycosylation") == "nglyco"
    assert ptm_name("glowing") is None


def test_proteins_map_from_every_kind_of_name(resolver):
    assert resolver.protein("Q9ZZA1") == ("Q9ZZA1", None)
    assert resolver.protein("Q9ZZA1-3") == ("Q9ZZA1", None)          # isoform -> the protein
    assert resolver.protein("kina_human") == ("Q9ZZA1", None)        # entry name, any case
    assert resolver.protein("kina") == ("Q9ZZA1", None)              # gene symbol
    assert resolver.protein("ALPHAK") == ("Q9ZZA1", None)            # unique synonym
    assert resolver.protein("DUPX") == ("Q9ZZE5", None)              # second primary name kept as a synonym


def test_unmapped_proteins_have_reasons(resolver):
    assert resolver.protein("SB2")[1].startswith("ambiguous synonym: Q9ZZB2, Q9ZZD4")
    assert resolver.protein("NOPE1")[1] == "not found in the mapping table"
    assert "not in the mapping table" in resolver.protein("P00000")[1]
    assert resolver.protein("")[1] == "empty identifier"
    assert "no mapping table" in Resolver.from_table(None).protein("KINA")[1]
    # a primary symbol wins over another entry's synonym
    assert resolver.protein("DUPE") == ("Q9ZZE5", None)


def test_sites_are_checked_against_the_sequence(resolver):
    assert resolver.site("SUBB", "S", 8, "phosphorylation") == ("Q9ZZB2-S-8-phospho", None)
    assert "does not match" in resolver.site("SUBB", "T", 8, "phospho")[1]
    assert "beyond the canonical sequence" in resolver.site("SUBB", "S", 500, "phospho")[1]
    assert "isoform Q9ZZB2-2" in resolver.site("Q9ZZB2-2", "S", 7, "phospho")[1]
    sid, why = resolver.site("Q9ZZB2-1", "S", 8, "phospho")          # -1 need not be the canonical sequence
    assert sid is None and why.startswith("site on isoform Q9ZZB2-1")
    assert "not known" in resolver.site("SUBB", "S", 7, "glowing")[1]
    assert "not a one-letter" in resolver.site("SUBB", "Ser", 7, "phospho")[1]
    assert "not an integer" in resolver.site("SUBB", "S", "x", "phospho")[1]


# Issue #19: real gene symbols that have the shape of a UniProt accession (R3HDM1, P2RY12, H2BC11). Invented rows.
SHAPED = pd.DataFrame({
    "uniprot": ["Q9ZZQ1", "Q9ZZQ2", "Q9ZZQ3", "Q9ZZQ4", "Q9ZZQ5"],
    "entry_name": ["R3HD1_HUMAN", "P2Y12_HUMAN", "H2B11_HUMAN", "SPLC1_HUMAN", "SPLC2_HUMAN"],
    "gene": ["R3HDM1", "P2RY12", "H2BC11", "SPLA", "SPLB"],
    "synonyms": ["", "", "", "U2AF35", "U2AF35"],
    "sequence": ["MSAK", "MSTK", "MSYK", "MS", "MS"],
})


def test_a_gene_symbol_shaped_like_an_accession_maps_to_its_gene():
    r = Resolver.from_table(SHAPED)
    assert r.protein("R3HDM1") == ("Q9ZZQ1", None)
    assert r.protein("p2ry12") == ("Q9ZZQ2", None)
    assert r.protein("H2BC11") == ("Q9ZZQ3", None)
    assert r.site("R3HDM1", "S", 2, "phospho") == ("Q9ZZQ1-S-2-phospho", None)


def test_a_synonym_shaped_like_an_accession_is_looked_up_too():
    acc, why = Resolver.from_table(SHAPED).protein("U2AF35")
    assert acc is None and why.startswith("ambiguous synonym")


def test_accessions_keep_priority_and_unknown_ones_keep_their_reason():
    table = pd.concat([SHAPED, pd.DataFrame({"uniprot": ["R3HDM1"], "gene": ["OTHER"], "sequence": ["M"]})])
    r = Resolver.from_table(table)
    assert r.protein("R3HDM1") == ("R3HDM1", None)               # an accession in the table wins over a symbol
    assert r.protein("Q9ZZQ1-2") == ("Q9ZZQ1", None)              # isoforms as before
    acc, why = r.protein("P99999")
    assert acc is None and why.startswith("accession not in the mapping table")
    assert Resolver.from_table(None).protein("P2RY12") == ("P2RY12", None)   # no table: taken as given, as before
