"""Network format 2 (issue #15): format 1 plus ptmlink's context columns, written only by a build with context.
Invented fixtures only: the Kinase Library fixture of test_kinase_library and the OmniPath fixture with three invented
interaction rows added for the invented kinases. Without ptmlink >= 0.2 (the `kinase` extra) the scoring tests skip."""
import json
from importlib import resources
from pathlib import Path

import pandas as pd
import pytest

import ptmweave as pw
from ptmweave.build import build
from ptmweave.cache import Cache
from ptmweave.cli import main
from ptmweave.connectors import kinase_library as klc
from ptmweave.connectors import omnipath
from ptmweave.network import CONTEXT_COLUMNS, EDGE_COLUMNS, FORMAT, FORMAT_2, FormatError

from .helpers import FIXTURES, seed_uniprot
from .test_kinase_library import LIBRARY, table
from .test_omnipath import seed_omnipath

ROOT = Path(__file__).resolve().parents[1]
RWR = {"restart": 0.3, "tol": 1e-9, "max_iter": 10000}      # example values for the fixture, not defaults
ENTITIES = pd.DataFrame({"gene": ["SUBB", "SUBB", "KINA"], "residue": ["S", "Y", None], "position": ["8", "15", None],
                         "ptm": ["phospho", "phospho", None]})
PPI_ROWS = [("Q0FAK1", "Q9ZZB2"), ("Q0FAK2", "Q9ZZA1"), ("Q0FAK3", "Q0FAK1")]   # invented kinase interactions
KL = {"kinase_library": {"min_percentile": 0}}


@pytest.fixture
def ptmlink():
    m = pytest.importorskip("ptmlink")
    if tuple(int(x) for x in m.__version__.split(".")[:2]) < (0, 2):
        pytest.skip("context needs ptmlink >= 0.2")
    return m


@pytest.fixture
def cache(tmp_path, ptmlink):
    c = Cache(tmp_path / "cache", offline=True)
    seed_uniprot(c)
    seed_omnipath(c)
    path = c.path("omnipath", omnipath.FILES["omnipath"])
    text = (FIXTURES / "omnipath/omnipath.tsv").read_text().rstrip("\n")
    extra = [f"{a}\t{b}\t\t\tTrue\tTrue\tFalse\tTrue\tTrue\tFalse\tResA\tResA:100003{i}\tpost_translational\t1"
             for i, (a, b) in enumerate(PPI_ROWS)]
    path.write_text("\n".join([text, *extra]) + "\n")
    c.add("omnipath", omnipath.FILES["omnipath"], url="fixture://omnipath/omnipath.tsv+kinases", licence="fixture",
          version="omnipath-server 0.0.0-fixture")
    klc.fetch(c, from_installed=str(LIBRARY))
    return c


def built(cache, **context):
    return build(ENTITIES, sources=["omnipath", "kinase_library"], cache=cache, mapping=table(), expand="upstream:1",
                 source_options=KL, context={"rwr": RWR, "omnipath": True, **context})


pytestmark = pytest.mark.filterwarnings("ignore::UserWarning")


# --- the default stays format 1 ---

def test_a_build_without_context_is_format_1(cache):
    net = build(ENTITIES, sources=["omnipath", "kinase_library"], cache=cache, mapping=table(), expand="upstream:1", source_options=KL)
    assert net.manifest["format"] == FORMAT == "ptmweave-network/1" and list(net.edges.columns) == EDGE_COLUMNS
    assert "context" not in net.manifest and net.format == FORMAT


# --- a build with context ---

def test_context_columns_and_format_2(cache, tmp_path):
    net = built(cache)
    assert net.format == FORMAT_2 == "ptmweave-network/2" and net.manifest["format"] == FORMAT_2
    assert list(net.edges.columns) == EDGE_COLUMNS + CONTEXT_COLUMNS
    kl = net.edges[net.edges["source_db"] == "kinase_library"]
    other = net.edges[net.edges["source_db"] != "kinase_library"]
    assert len(kl) and kl["context_omnipath"].notna().any()
    assert other[CONTEXT_COLUMNS].isna().all().all()                    # context is about the predicted links only
    assert kl["context_string"].isna().all() and kl["gate"].isna().all()  # no STRING, no expression list
    ctx = net.manifest["context"]
    assert ctx["rwr"] == RWR and ctx["source"] == "kinase_library" and ctx["columns"] == CONTEXT_COLUMNS
    assert set(ctx["networks"]) == {"omnipath"} and ctx["expressed"] is None
    assert all("/" not in f["file"] for f in ctx["networks"]["omnipath"]["files"])   # no local paths
    d = net.write(tmp_path / "n", csv=True)
    assert pw.check(d) == []
    back = pw.read(d)
    pd.testing.assert_frame_equal(back.edges, net.edges)
    for f in ("edges.parquet", "nodes.parquet"):
        (d / f).unlink()
    pd.testing.assert_frame_equal(pw.read(d).edges, net.edges)
    assert net.filter(edge_type="enzyme->site").format == FORMAT_2


def test_the_context_network_is_the_whole_protein_protein_layer(cache):
    net = built(cache)
    graph = net.manifest["context"]["networks"]["omnipath"]["graph"]
    from ptmweave.ids import Resolver
    layer = omnipath.read(cache, Resolver.from_table(table()), datasets=["omnipath"])
    assert graph["rows_read"] == len(layer)              # not the built subgraph (ptmlink merges repeated pairs)
    assert net.manifest["context"]["omnipath_layer"] == {"licence": "commercial", "edges": len(layer)}


def test_the_expression_gate(cache, tmp_path):
    (tmp_path / "expressed.csv").write_text("uniprot\nQ0FAK1\n")
    net = built(cache, expressed=str(tmp_path / "expressed.csv"))
    kl = net.edges[net.edges["source_db"] == "kinase_library"].set_index("source_id")
    assert set(kl.loc[kl.index == "Q0FAK1", "gate"]) == {True}
    assert set(kl.loc[kl.index != "Q0FAK1", "gate"]) <= {False}
    assert net.manifest["context"]["expressed"]["sha256"]


@pytest.mark.parametrize("context, match", [
    ({"omnipath": True}, "rwr"),
    ({"rwr": {"restart": 0.3, "tol": 1e-9}, "omnipath": True}, "restart, tol and max_iter"),
    ({"rwr": RWR}, "at least one network"),
    ({"rwr": RWR, "omnipath": True, "walk": 1}, "unknown key"),
    ({"rwr": RWR, "omnipath": "yes"}, "omnipath"),
    ({"rwr": RWR, "string": {"links": "a"}}, "links, aliases and threshold"),
])
def test_a_context_without_its_parameters_is_refused(cache, context, match):
    with pytest.raises((ValueError, TypeError), match=match):
        build(ENTITIES, sources=["omnipath", "kinase_library"], cache=cache, mapping=table(), expand="upstream:1", source_options=KL,
              context=context)


def test_context_needs_the_kinase_library(cache):
    with pytest.raises(ValueError, match="kinase_library"):
        build(ENTITIES, sources=["omnipath"], cache=cache, mapping=table(), context={"rwr": RWR, "omnipath": True})


# --- reading and checking format 2 strictly ---

def test_format_2_is_read_strictly(cache, tmp_path):
    d = built(cache).write(tmp_path / "n")
    e = pd.read_parquet(d / "edges.parquet")
    e.drop(columns=["gate"]).to_parquet(d / "edges.parquet", index=False)
    with pytest.raises(FormatError, match="gate"):
        pw.read(d)
    e.assign(extra=1).to_parquet(d / "edges.parquet", index=False)
    with pytest.raises(FormatError, match="extra"):
        pw.read(d)
    e.to_parquet(d / "edges.parquet", index=False)
    m = json.loads((d / "manifest.json").read_text())
    (d / "manifest.json").write_text(json.dumps({k: v for k, v in m.items() if k != "context"}))
    with pytest.raises(FormatError, match="context"):
        pw.read(d)


def test_format_1_with_context_columns_is_refused(cache, tmp_path):
    d = built(cache).write(tmp_path / "n")
    m = json.loads((d / "manifest.json").read_text())
    (d / "manifest.json").write_text(json.dumps({**m, "format": FORMAT}))
    with pytest.raises(FormatError, match="unknown column"):
        pw.read(d)


def test_the_v2_schema_is_v1_plus_the_context(tmp_path):
    v1 = json.loads((ROOT / "schema/network-v1.schema.json").read_text())
    v2 = json.loads((ROOT / "schema/network-v2.schema.json").read_text())
    assert (ROOT / "schema/network-v2.schema.json").read_text() == \
        resources.files("ptmweave").joinpath("schema/network-v2.schema.json").read_text()
    edge1, edge2 = v1["$defs"]["edge"], v2["$defs"]["edge"]
    assert edge2["required"] == edge1["required"] + CONTEXT_COLUMNS
    assert {k: v for k, v in edge2["properties"].items() if k not in CONTEXT_COLUMNS} == edge1["properties"]
    assert v2["$defs"]["manifest"]["properties"]["format"] == {"const": FORMAT_2}
    assert "context" in v2["$defs"]["manifest"]["required"]


def test_the_command_line(cache, tmp_path, capsys):
    ENTITIES.to_csv(tmp_path / "e.csv", index=False)
    table().to_csv(tmp_path / "map.csv", index=False)
    assert main(["build", str(tmp_path / "e.csv"), "-o", str(tmp_path / "n"), "--sources", "omnipath,kinase_library",
                 "--mapping", str(tmp_path / "map.csv"), "--cache", str(cache.root), "--offline",
                 "--option", "kinase_library.min_percentile=0", "--expand", "upstream:1",
                 "--context-rwr", "0.3,1e-9,10000", "--context-omnipath"]) == 0
    assert pw.read(tmp_path / "n").format == FORMAT_2
    capsys.readouterr()
    assert main(["check", str(tmp_path / "n")]) == 0
    assert "valid ptmweave-network/2" in capsys.readouterr().out
    assert main(["licences", str(tmp_path / "n")]) == 0


def test_context_and_tf_sites_together(cache, tmp_path):
    net = build(ENTITIES, sources=["omnipath", "kinase_library"], cache=cache, mapping=table(), expand="upstream:1",
                source_options=KL, tf_sites=True, context={"rwr": RWR, "omnipath": True})
    assert net.format == FORMAT_2 and "tf_sites" in net.manifest and "context" in net.manifest
    assert net.manifest["tf_sites"]["not_searched"] == {"kinase_library": "it scores only the sites it is given"}
    assert net.edges.loc[net.edges["source_db"] != "kinase_library", CONTEXT_COLUMNS].isna().all().all()
    assert pw.check(net.write(tmp_path / "n")) == []
