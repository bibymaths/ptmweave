"""The ``Network`` object and the network formats (a directory with nodes.parquet, edges.parquet, manifest.json).

Format 1 (``ptmweave-network/1``) is what every build writes. Format 2 (``ptmweave-network/2``) is format 1 plus five
edge columns of ptmlink's context (``CONTEXT_COLUMNS``) and a manifest ``context`` block; only a build with
``context=`` writes it."""
from __future__ import annotations

import copy
import difflib
import json
from importlib import resources
from pathlib import Path

import pandas as pd

from ._format import FORMAT, FORMAT_2, FORMATS, resource_lines
from .ids import parse_id

NODE_COLUMNS = ["id", "kind", "uniprot", "gene", "residue", "position", "ptm", "in_input"]
EDGE_COLUMNS = ["source_id", "target_id", "edge_type", "sign", "score", "evidence_class", "source_db", "db_version",
                "reference", "licence"]
# Format 2 only: ptmlink's context of a predicted kinase-site link (null on the edges of other sources)
CONTEXT_COLUMNS = ["context_omnipath", "context_omnipath_dc", "context_string", "context_string_dc", "gate"]
EDGE_TYPES = ("enzyme->site", "tf->gene", "ptm<->ptm", "protein-protein")
EVIDENCE = ("curated", "high-throughput", "predicted", "co-evolution")     # strongest first
# The optional table beside the network: the resources behind each edge (OmniPath names them; build(edge_resources=True))
RESOURCE_COLUMNS = ["source_id", "target_id", "edge_type", "source_db", "resource"]
RESOURCE_FILE = "edge_resources.parquet"
RESOURCE_CSV = "edge_resources.csv"
_EDGE_KEY = ["source_id", "target_id", "edge_type", "source_db"]
DIRECTED = ("enzyme->site", "tf->gene")      # the edge types with a direction; the others are stored once, either way


class FormatError(ValueError):
    """A directory is not a valid ptmweave network (format 1 or 2)."""


def schema(fmt: str = FORMAT) -> dict:
    """The JSON Schema of a format (default: format 1)."""
    if fmt not in FORMATS:
        raise ValueError(f"unknown format {fmt!r}; known: {', '.join(FORMATS)}")
    return json.loads(resources.files("ptmweave").joinpath(f"schema/network-v{fmt[-1]}.schema.json").read_text())


def _typed_nodes(nodes: pd.DataFrame) -> pd.DataFrame:
    nodes = nodes.reindex(columns=NODE_COLUMNS)
    out = pd.DataFrame({
        "id": nodes["id"].astype(str), "kind": nodes["kind"].astype(str), "uniprot": nodes["uniprot"].astype(str),
        "gene": nodes["gene"].astype("string"), "residue": nodes["residue"].astype("string"),
        "position": pd.array(nodes["position"], dtype="Int64"), "ptm": nodes["ptm"].astype("string"),
        "in_input": nodes["in_input"].fillna(False).astype(bool)})
    return out.sort_values(["kind", "id"], kind="stable").reset_index(drop=True)


def _gate(values: pd.Series) -> pd.Series:
    """The nullable boolean ``gate``, from booleans or from the text a CSV gives (True/False/empty)."""
    text = {"true": True, "false": False, "": pd.NA, "nan": pd.NA, "<na>": pd.NA, "none": pd.NA}

    def one(v):
        if v is None or v is pd.NA or (isinstance(v, float) and pd.isna(v)):
            return pd.NA
        if isinstance(v, str):
            if v.strip().lower() not in text:
                raise FormatError(f"gate: {v!r} is not true, false or empty")
            return text[v.strip().lower()]
        return bool(v)
    return pd.array([one(v) for v in values], dtype="boolean")


def _typed_edges(edges: pd.DataFrame) -> pd.DataFrame:
    have = [c for c in CONTEXT_COLUMNS if c in edges.columns]
    if have and len(have) != len(CONTEXT_COLUMNS):
        raise FormatError(f"edges have the context column(s) {', '.join(have)} but not "
                          f"{', '.join(c for c in CONTEXT_COLUMNS if c not in have)}; format 2 needs all of "
                          f"{', '.join(CONTEXT_COLUMNS)}")
    context = edges[CONTEXT_COLUMNS] if have else None
    edges = edges.reindex(columns=EDGE_COLUMNS)
    out = pd.DataFrame({
        "source_id": edges["source_id"].astype(str), "target_id": edges["target_id"].astype(str),
        "edge_type": edges["edge_type"].astype(str), "sign": edges["sign"].fillna(0).astype("int8"),
        "score": pd.to_numeric(edges["score"], errors="coerce").astype("float64"),
        "evidence_class": edges["evidence_class"].astype(str), "source_db": edges["source_db"].astype(str),
        "db_version": edges["db_version"].astype("string"), "reference": edges["reference"].astype("string"),
        "licence": edges["licence"].astype(str)})
    if context is not None:
        for c in CONTEXT_COLUMNS[:-1]:
            out[c] = pd.to_numeric(context[c], errors="coerce").astype("float64").to_numpy()
        out["gate"] = _gate(context["gate"])
    return out.sort_values(["edge_type", "source_db", "source_id", "target_id"], kind="stable").reset_index(drop=True)


def _records(df: pd.DataFrame) -> list[dict]:
    obj = df.astype(object).where(df.notna(), None)
    rows = obj.to_dict("records")
    for r in rows:
        for k, v in r.items():
            if hasattr(v, "item"):          # numpy scalar -> python
                r[k] = v.item()
    return rows


class Network:
    """A PTM / regulatory network: ``nodes`` and ``edges`` tables (format v1 columns) and its ``manifest``."""

    def __init__(self, nodes: pd.DataFrame, edges: pd.DataFrame, manifest: dict,
                 edge_resources: pd.DataFrame | None = None):
        self.nodes = _typed_nodes(nodes)
        self.edges = _typed_edges(edges)
        self.manifest = manifest
        self.manifest["format"] = FORMAT_2 if "gate" in self.edges.columns else FORMAT
        self.manifest.setdefault("counts", {})
        self.manifest["counts"].update(nodes=len(self.nodes), edges=len(self.edges))
        #: The resources behind each edge, one row per (edge, resource), or None: only when the build asked for it
        #: (``build(..., edge_resources=True)``). Written beside the network as ``edge_resources.parquet``; the edges
        #: themselves, and ``source_db``, are the same with or without it.
        self.edge_resources = None
        if edge_resources is None:
            self.manifest.pop("edge_resources", None)
        else:
            r = edge_resources.reindex(columns=RESOURCE_COLUMNS).astype(str)
            self.edge_resources = r.sort_values(RESOURCE_COLUMNS, kind="stable").reset_index(drop=True)
            entry = self.manifest.setdefault("edge_resources", {})
            for key in ("sha256", "csv_sha256"):         # of the files as written; write() sets them again
                entry.pop(key, None)
            entry.update(file=RESOURCE_FILE, option="edge_resources=True", rows=len(self.edge_resources),
                         columns=RESOURCE_COLUMNS)
            entry.setdefault("sources", sorted(set(self.edge_resources["source_db"])))

    def _resources_of(self, edges: pd.DataFrame) -> pd.DataFrame | None:
        """The rows of ``edge_resources`` for these edges (None without the table)."""
        if self.edge_resources is None:
            return None
        return self.edge_resources.merge(edges[_EDGE_KEY].drop_duplicates(), on=_EDGE_KEY)

    def __repr__(self) -> str:
        return f"<ptmweave.Network: {len(self.nodes)} nodes, {len(self.edges)} edges, {', '.join(self.manifest.get('sources', {})) or 'no sources'}>"

    # --- views ---
    def summary(self, print_it: bool = True) -> str:
        """Counts per edge type and per source, unmapped entities and licences, as text (printed unless told not to)."""
        lines = [repr(self)]
        kinds = self.nodes["kind"].value_counts()
        lines.append(f"nodes: {kinds.get('protein', 0)} proteins, {kinds.get('site', 0)} sites "
                     f"({int(self.nodes['in_input'].sum())} from the input)")
        if len(self.edges):
            lines.append("edges by type and source:")
            counts = self.edges.groupby(["edge_type", "source_db"]).size()
            lines += [f"  {t:<16} {s:<16} {n}" for (t, s), n in counts.items()]
        else:
            lines.append("edges: none")
        for name, src in self.manifest.get("sources", {}).items():
            st = src.get("sites") if isinstance(src, dict) else None
            if st:
                lines.append(f"sites reported by {name}: {st['input_reported']} of {st['input_sites']} input sites, "
                             f"{st['network_reported']} of {st['network_sites']} sites in the network")
        unmapped = self.manifest.get("unmapped", [])
        lines.append(f"unmapped input entities: {len(unmapped)}")
        lines += [f"  {u['entity']}: {u['reason']}" for u in unmapped[:20]]
        if len(unmapped) > 20:
            lines.append(f"  ... and {len(unmapped) - 20} more (manifest.json)")
        lic = self.manifest.get("licences", {})
        lines.append("licences: " + ("; ".join(lic.get("licences", [])) or "none"))
        if lic.get("non_commercial"):
            lines.append("  NON-COMMERCIAL: some data in this network may not be used commercially")
        if lic.get("no_redistribution"):
            lines.append("  NO-REDISTRIBUTION: some data may not be redistributed, or their terms are unknown")
        for name, src in self.manifest.get("sources", {}).items():
            lines += [f"  {line}" for line in resource_lines(name, src)]
        lines += [f"  note: {n}" for n in lic.get("notes", [])]
        text = "\n".join(lines)
        if print_it:
            print(text)
        return text

    def filter(self, edge_type: str | list[str] | None = None, min_score: float | None = None,
               source_db: str | list[str] | None = None, evidence_class: str | list[str] | None = None,
               drop_isolated: bool = False) -> Network:
        """A new network with only the edges that match. Nodes are kept unless ``drop_isolated``; then nodes with
        no edge left are dropped, except entities of the input."""
        e = self.edges
        as_list = lambda v: [v] if isinstance(v, str) else list(v)
        if edge_type is not None:
            e = e[e["edge_type"].isin(as_list(edge_type))]
        if source_db is not None:
            e = e[e["source_db"].isin(as_list(source_db))]
        if evidence_class is not None:
            e = e[e["evidence_class"].isin(as_list(evidence_class))]
        if min_score is not None:
            e = e[e["score"] >= min_score]
        n = self.nodes
        if drop_isolated:
            used = set(e["source_id"]) | set(e["target_id"])
            n = n[n["id"].isin(used) | n["in_input"]]
        m = copy.deepcopy(self.manifest)
        applied = {"edge_type": edge_type, "min_score": min_score, "source_db": source_db,
                   "evidence_class": evidence_class, "drop_isolated": drop_isolated}
        m.setdefault("filters", {}).setdefault("after_build", []).append(
            {k: v for k, v in applied.items() if v not in (None, False)})
        return Network(n, e, m, self._resources_of(e))

    def regulators(self, id: str) -> pd.DataFrame:
        """The edges into ``id`` (a site or protein id of this network): its ``enzyme->site`` and ``tf->gene`` edges,
        strongest evidence class first (``EVIDENCE``), then by source, highest score first. ``ptm<->ptm`` and
        ``protein-protein`` edges have no direction and are not regulators. The edges of a protein's sites are not
        the protein's: ask for each site. An id that is not a node of the network raises ``KeyError``."""
        self._known(id)
        e = self.edges
        e = e[(e["target_id"] == id) & e["edge_type"].isin(DIRECTED)]
        rank = e["evidence_class"].map({c: i for i, c in enumerate(EVIDENCE)})
        order = e.assign(_rank=rank).sort_values(["_rank", "source_db", "score", "source_id"],
                                                 ascending=[True, True, False, True], na_position="last",
                                                 kind="stable")
        return order.drop(columns="_rank").reset_index(drop=True)

    def around(self, id: str, depth: int = 1) -> Network:
        """A new network of the nodes at most ``depth`` edges from ``id`` (edges followed in either direction, of
        every type) and every edge between them. It is recorded in the manifest's ``filters.after_build``, as
        :meth:`filter` records its own. The sites of a protein are nodes of their own, linked to it by no edge."""
        self._known(id)
        if isinstance(depth, bool) or not isinstance(depth, int) or depth < 0:
            raise ValueError(f"depth={depth!r}: a whole number, 0 or more")
        src, tgt = self.edges["source_id"], self.edges["target_id"]
        keep, frontier = {id}, {id}
        for _ in range(depth):
            frontier = (set(tgt[src.isin(frontier)]) | set(src[tgt.isin(frontier)])) - keep
            if not frontier:
                break
            keep |= frontier
        e = self.edges[src.isin(keep) & tgt.isin(keep)]
        n = self.nodes[self.nodes["id"].isin(keep)]
        m = copy.deepcopy(self.manifest)
        m.setdefault("filters", {}).setdefault("after_build", []).append({"around": id, "depth": depth})
        return Network(n, e, m, self._resources_of(e))

    def unmapped(self) -> pd.DataFrame:
        """The input entities the build could not resolve, and why: ``manifest["unmapped"]`` as a table with the
        columns ``entity`` and ``reason``."""
        return pd.DataFrame(self.manifest.get("unmapped", []), columns=["entity", "reason"])

    def licences(self) -> pd.DataFrame:
        """One row per source of the network, with what ``ptmweave licences <dir>`` prints for it: ``source``,
        ``title``, ``version``, ``licence``, ``licence_url``, ``non_commercial``, ``redistribution``, ``citation`` and
        ``resources`` (the resources that do not allow redistribution, or were excluded). The network's own flags
        and notes, ``manifest["licences"]``, are in ``.attrs["licences"]``. Not legal advice."""
        keys = ("title", "version", "licence", "licence_url", "non_commercial", "redistribution", "citation")
        rows = [{"source": name, **{k: s.get(k) for k in keys}, "resources": "; ".join(resource_lines(name, s))}
                for name, s in self.manifest.get("sources", {}).items()]
        out = pd.DataFrame(rows, columns=["source", *keys, "resources"])
        out.attrs["licences"] = copy.deepcopy(self.manifest.get("licences", {}))
        return out

    def reported(self) -> pd.DataFrame:
        """The input sites that dbPTM reports, with its references (``manifest["sources"]["dbptm"]["sites"]``):
        columns ``site`` and ``references``, sorted by site. The input sites it does not report are in that entry's
        ``input_not_reported``; for the other sites of the network the manifest holds a count only. A network built
        without dbPTM raises ``ValueError``."""
        entry = self.manifest.get("sources", {}).get("dbptm")
        if not entry or "sites" not in entry:
            raise ValueError("dbptm is not in this network's build: build with sources=[..., \"dbptm\"] "
                             "(opt-in, non-commercial)")
        refs = entry["sites"].get("references", {})
        return pd.DataFrame(sorted(refs.items()), columns=["site", "references"])

    def _known(self, id: str) -> None:
        """Raise ``KeyError`` for an id that is not a node, naming the ids that come closest."""
        ids = self.nodes["id"]
        if (ids == id).any():
            return
        text = str(id)
        genes = sorted(self.nodes.loc[(self.nodes["gene"].str.upper() == text.upper()).fillna(False), "id"])
        if genes:
            raise KeyError(f"{text!r} is a gene name, not an id of this network; its ids: {', '.join(genes[:10])}")
        close = difflib.get_close_matches(text, list(ids), n=5)
        raise KeyError(f"{text!r} is not a node of this network" + (f"; closest: {', '.join(close)}" if close else ""))

    # --- exports ---
    def to_networkx(self):
        """A ``networkx.MultiDiGraph``: node and edge attributes are the table columns. ``ptm<->ptm`` and
        ``protein-protein`` edges are added once, in the direction stored."""
        import networkx as nx

        g = nx.MultiDiGraph(format=self.format)
        for row in _records(self.nodes):
            g.add_node(row.pop("id"), **row)
        for row in _records(self.edges):
            g.add_edge(row.pop("source_id"), row.pop("target_id"), **row)
        return g

    def to_cytoscape(self, path: str | Path | None = None) -> dict:
        """Cytoscape.js JSON (``.cyjs``: ``{"elements": {"nodes": [...], "edges": [...]}}``); written to ``path`` if
        given. Opens in Cytoscape desktop with File > Import > Network from File."""
        nodes = [{"data": {**r, "name": r["gene"] or r["id"]}} for r in _records(self.nodes)]
        edges = []
        for i, r in enumerate(_records(self.edges)):
            r = {"id": f"e{i}", "source": r.pop("source_id"), "target": r.pop("target_id"), **r}
            edges.append({"data": r})
        doc = {"format_version": "1.0", "generated_by": f"ptmweave {self.manifest.get('ptmweave_version', '')}",
               "data": {"name": "ptmweave network", "licences": self.manifest.get("licences", {})},
               "elements": {"nodes": nodes, "edges": edges}}
        if path is not None:
            Path(path).write_text(json.dumps(doc, indent=1) + "\n")
        return doc

    def cytoscape(self, path: str | Path) -> Path:
        """Write :meth:`to_cytoscape`'s Cytoscape.js JSON to ``path`` and return the path."""
        self.to_cytoscape(path)
        return Path(path)

    @property
    def format(self) -> str:
        """``ptmweave-network/1``, or ``ptmweave-network/2`` when the edges carry ptmlink's context columns."""
        return self.manifest["format"]

    def graph(self):
        """The network as a ``networkx.MultiDiGraph``: :meth:`to_networkx`."""
        return self.to_networkx()

    def plot(self, ax=None, **kwargs):
        """A static figure of the network (needs the ``plot`` extra). See :func:`ptmweave.plot.plot`."""
        from .plot import plot

        return plot(self, ax=ax, **kwargs)

    # --- format v1 ---
    def write(self, directory: str | Path, csv: bool = False) -> Path:
        """Write format v1 to ``directory``: nodes.parquet, edges.parquet, manifest.json (and nodes.csv, edges.csv
        with ``csv=True``, for readers without pyarrow)."""
        d = Path(directory)
        d.mkdir(parents=True, exist_ok=True)
        self.nodes.to_parquet(d / "nodes.parquet", index=False)
        self.edges.to_parquet(d / "edges.parquet", index=False)
        if csv:
            self.nodes.to_csv(d / "nodes.csv", index=False)
            self.edges.to_csv(d / "edges.csv", index=False)
        pq, cs = d / RESOURCE_FILE, d / RESOURCE_CSV
        if self.edge_resources is None:
            for f in (pq, cs):                            # a network written here before must not leave its own
                f.unlink(missing_ok=True)
        else:
            entry = self.manifest["edge_resources"]
            self.edge_resources.to_parquet(pq, index=False)
            entry["sha256"] = _sha256(pq)
            entry.pop("csv_sha256", None)
            if csv:
                self.edge_resources.to_csv(cs, index=False)
                entry["csv_sha256"] = _sha256(cs)
            else:
                cs.unlink(missing_ok=True)
        (d / "manifest.json").write_text(json.dumps(self.manifest, indent=1, sort_keys=False) + "\n")
        return d

    def document(self) -> dict:
        """The network as one JSON document, the form validated by the schema."""
        return {"manifest": self.manifest, "nodes": _records(self.nodes), "edges": _records(self.edges)}


def _sha256(path: Path) -> str:
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(directory: str | Path) -> Network:
    """Read a network of format 1 or 2 (parquet, or the CSV tables if there is no parquet)."""
    d = Path(directory)
    mf = d / "manifest.json"
    if not mf.is_file():
        raise FormatError(f"{d}: no manifest.json; not a ptmweave network")
    manifest = json.loads(mf.read_text())
    fmt = manifest.get("format", "")
    if not fmt.startswith("ptmweave-network/"):
        raise FormatError(f"{d}: format {fmt!r} is not a ptmweave network")
    if fmt not in FORMATS:
        raise FormatError(f"{d}: format {fmt!r}; this ptmweave reads {', '.join(FORMATS)}")
    tables = {}
    for name in ("nodes", "edges"):
        if (d / f"{name}.parquet").is_file():
            tables[name] = pd.read_parquet(d / f"{name}.parquet")
        elif (d / f"{name}.csv").is_file():
            tables[name] = pd.read_csv(d / f"{name}.csv", dtype={"gene": "string", "reference": "string",
                                                                 "db_version": "string", "gate": "string"})
        else:
            raise FormatError(f"{d}: no {name}.parquet or {name}.csv")
    edge_columns = EDGE_COLUMNS + CONTEXT_COLUMNS if fmt == FORMAT_2 else EDGE_COLUMNS
    for name, known in (("nodes", NODE_COLUMNS), ("edges", edge_columns)):
        extra = sorted(set(tables[name].columns) - set(known))
        if extra:
            raise FormatError(f"{d}: {name} has unknown column(s) {', '.join(extra)}; known: {', '.join(known)}")
    if fmt == FORMAT_2:
        missing = [c for c in CONTEXT_COLUMNS if c not in tables["edges"].columns]
        if missing:
            raise FormatError(f"{d}: format 2, but the edges lack the context column(s) {', '.join(missing)}")
        if not isinstance(manifest.get("context"), dict):
            raise FormatError(f"{d}: format 2, but the manifest has no context block")
    resources = None
    if "edge_resources" in manifest:              # optional: only a network built with edge_resources=True has it
        pq, cs = d / RESOURCE_FILE, d / RESOURCE_CSV
        if pq.is_file():
            resources = pd.read_parquet(pq)
        elif cs.is_file():
            resources = pd.read_csv(cs, dtype=str, keep_default_na=False)
        else:
            raise FormatError(f"{d}: the manifest names edge_resources, but there is no {pq.name} or {cs.name}")
        if list(resources.columns) != RESOURCE_COLUMNS:
            raise FormatError(f"{d}: edge_resources has the columns {list(resources.columns)}, expected {RESOURCE_COLUMNS}")
    counts = dict(manifest.get("counts", {}))
    net = Network(tables["nodes"], tables["edges"], manifest, resources)
    if counts and counts != {"nodes": len(net.nodes), "edges": len(net.edges)}:
        raise FormatError(f"{d}: the manifest counts {counts} do not match the tables "
                          f"({len(net.nodes)} nodes, {len(net.edges)} edges)")
    return net


def check(directory: str | Path) -> list[str]:
    """Problems of a network directory: the JSON Schema, then what a schema cannot say (unique ids, edges between
    known nodes, ids that agree with their columns). [] if it is valid."""
    import jsonschema

    try:
        net = read(directory)
    except (FormatError, OSError, ValueError) as e:
        return [str(e)]
    problems = []
    validator = jsonschema.Draft202012Validator(schema(net.format))
    for err in sorted(validator.iter_errors(net.document()), key=lambda e: list(e.absolute_path))[:50]:
        where = "/".join(str(p) for p in err.absolute_path) or "(root)"
        problems.append(f"schema: {where}: {err.message}")
    nodes, edges = net.nodes, net.edges
    dup = nodes["id"][nodes["id"].duplicated()]
    problems += [f"node id {i} appears more than once" for i in dup.unique()[:20]]
    known = set(nodes["id"])
    missing = (set(edges["source_id"]) | set(edges["target_id"])) - known
    problems += [f"edge endpoint {i} is not a node" for i in sorted(missing)[:20]]
    problems += _check_edge_resources(Path(directory), net)
    for row in nodes.itertuples(index=False):
        try:
            parts = parse_id(row.id)
        except ValueError as e:
            problems.append(str(e))
            continue
        cols = {"kind": row.kind, "uniprot": row.uniprot,
                "residue": None if pd.isna(row.residue) else row.residue,
                "position": None if pd.isna(row.position) else int(row.position),
                "ptm": None if pd.isna(row.ptm) else row.ptm}
        if parts != cols:
            problems.append(f"node {row.id}: its columns {cols} do not agree with its id")
    return problems


def _check_edge_resources(d: Path, net: Network) -> list[str]:
    """The optional table beside the network: named in the manifest exactly when it is there, the sha256s the manifest
    records, one row per (edge, resource), and every row an edge of the network."""
    entry = json.loads((d / "manifest.json").read_text()).get("edge_resources")
    files = [f for f in (RESOURCE_FILE, RESOURCE_CSV) if (d / f).is_file()]
    if entry is None:
        return [f"{f} is in the directory but not named in the manifest" for f in files]
    problems = [f"edge_resources: {f} does not match the manifest's {key}"
                for f, key in ((RESOURCE_FILE, "sha256"), (RESOURCE_CSV, "csv_sha256"))
                if (d / f).is_file() and key in entry and _sha256(d / f) != entry[key]]
    r = net.edge_resources
    twice = r[r.duplicated(RESOURCE_COLUMNS)]
    problems += [f"edge_resources row {' '.join(map(str, row))} is there twice" for row in twice.values[:20]]
    have = set(map(tuple, net.edges[_EDGE_KEY].astype(str).values))
    stray = [row for row in map(tuple, r[_EDGE_KEY].values) if row not in have]
    problems += [f"edge_resources row {' '.join(row)} is not an edge of the network" for row in stray[:20]]
    return problems
