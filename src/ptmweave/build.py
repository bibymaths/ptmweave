"""Build a network from a user's entities: resolve them, take the subgraph of each source on them, optionally add
regulators one step upstream, filter, and write the manifest."""
from __future__ import annotations

import datetime as dt
import hashlib
import os
import re
import sys
import types
import warnings
from pathlib import Path

import pandas as pd

from . import __version__, connectors
from . import index as _index
from .cache import Cache
from .ids import ACCESSION_IN_TEXT, Resolver, parse_id
from .network import CONTEXT_COLUMNS, EDGE_COLUMNS, EVIDENCE, FORMAT, NODE_COLUMNS, RESOURCE_COLUMNS, Network

INPUT_COLUMNS = ("uniprot", "protein", "gene", "residue", "position", "ptm", "site")

_EDGE_KEY = ["source_id", "target_id", "edge_type"]
UPSTREAM_TYPES = ("enzyme->site", "tf->gene")       # the directed edge types that `expand="upstream:1"` follows


class NonCommercialWarning(UserWarning):
    """A source with non-commercial terms is in the network."""


# ---------- entities ----------

def _separator(path: Path) -> str:
    return "\t" if path.suffix.lower() in (".tsv", ".tab", ".txt") else ","


def _read_entities(entities) -> tuple[pd.DataFrame, dict]:
    if isinstance(entities, pd.DataFrame):
        df = entities.copy()
        raw = df.to_csv(index=False).encode()
        name = None
    else:
        path = Path(entities)
        raw = path.read_bytes()
        df = pd.read_csv(path, sep=_separator(path), dtype=str)
        name = path.name
    df.columns = [str(c).strip().lower() for c in df.columns]
    return df, {"file": name, "sha256": hashlib.sha256(raw).hexdigest(), "rows": len(df)}


def _cell(row, col):
    v = row.get(col)
    if v is None or (isinstance(v, float) and pd.isna(v)) or (isinstance(v, str) and not v.strip()):
        return None
    if isinstance(v, float) and v.is_integer():          # a DataFrame column with gaps holds positions as floats
        v = int(v)
    return str(v).strip()


def resolve_entities(df: pd.DataFrame, resolver: Resolver) -> tuple[set, set, list[dict]]:
    """(protein ids, site ids, unmapped). Columns: ``uniprot`` or ``gene`` (or ``protein``); for a site ``residue``,
    ``position`` and ``ptm``, or ``site`` such as ``S15`` with ``ptm``."""
    extra = [c for c in df.columns if c not in INPUT_COLUMNS]
    if extra:
        raise ValueError(f"unknown column(s) {', '.join(extra)}; known: {', '.join(INPUT_COLUMNS)}")
    if not {"uniprot", "gene", "protein"} & set(df.columns):
        raise ValueError("the entity table needs a column uniprot, gene or protein")
    proteins, sites, unmapped = set(), set(), []
    for row in df.to_dict("records"):
        name = _cell(row, "uniprot") or _cell(row, "protein") or _cell(row, "gene")
        residue, position, ptm = _cell(row, "residue"), _cell(row, "position"), _cell(row, "ptm")
        site_text = _cell(row, "site")
        if site_text and not residue:
            m = re.fullmatch(r"([A-Za-z])(\d+)", site_text)
            residue, position = (m[1].upper(), m[2]) if m else (site_text, None)
        is_site = bool(residue or position)
        label = " ".join(x for x in (name or "(no protein)", f"{residue or ''}{position or ''}" if is_site else "", ptm if is_site else "") if x)
        if is_site:
            if ptm is None:
                unmapped.append({"entity": label, "reason": "site without a ptm value"})
                continue
            sid, why = resolver.site(name, residue, position, ptm)
            if sid is None:
                unmapped.append({"entity": label, "reason": why})
            else:
                sites.add(sid)
        else:
            acc, why = resolver.protein(name)
            if acc is None:
                unmapped.append({"entity": label, "reason": why})
            else:
                proteins.add(acc)
    seen, unique = set(), []
    for u in unmapped:
        key = (u["entity"], u["reason"])
        if key not in seen:
            seen.add(key)
            unique.append(u)
    return proteins, sites, unique


# ---------- options ----------

def _parse_expand(expand) -> int:
    if expand in (None, "", "none", False):
        return 0
    if isinstance(expand, str) and expand.startswith("upstream:"):
        steps = expand.split(":", 1)[1]
        if steps == "1":
            return 1
    raise ValueError(f"expand={expand!r}: v0.1 supports only None and 'upstream:1'")


def _evidence_allowed(min_evidence) -> list[str]:
    if min_evidence is None:
        return list(EVIDENCE)
    if min_evidence not in EVIDENCE:
        raise ValueError(f"min_evidence={min_evidence!r}: one of {', '.join(EVIDENCE)}")
    return list(EVIDENCE[: EVIDENCE.index(min_evidence) + 1])


CONTEXT_KEYS = ("rwr", "omnipath", "string", "expressed")
RWR_KEYS = ("restart", "tol", "max_iter")
STRING_KEYS = ("links", "aliases", "threshold")
# Read on 2026-12-24 at https://string-db.org/cgi/access: "All data and download files in STRING are freely available
# under the Creative Commons Attribution 4.0 (CC BY 4.0) licence"; "please credit STRING and indicate any changes"
STRING_LICENCE = "STRING: CC BY 4.0 (used for context; credit STRING and indicate changes)"


def _context_spec(context, names: list[str]) -> dict | None:
    """The checked ``context`` argument of build. Every key is ptmweave's or ptmlink's own; nothing has a default:
    ptmlink publishes none for the walk, and a value that looks reasonable is still a tuning choice."""
    if context is None:
        return None
    if not isinstance(context, dict):
        raise TypeError(f"context must be a dict with the keys {', '.join(CONTEXT_KEYS)}")
    unknown = sorted(set(context) - set(CONTEXT_KEYS))
    if unknown:
        raise ValueError(f"context: unknown key(s) {', '.join(unknown)}; known: {', '.join(CONTEXT_KEYS)}")
    if "kinase_library" not in names:
        raise ValueError("context is computed by ptmlink for the kinase_library source; add it to sources")
    rwr = context.get("rwr")
    if rwr is None:
        raise ValueError("context needs rwr={'restart': ..., 'tol': ..., 'max_iter': ...}: ptmlink has no default "
                         "for the random walk")
    if not isinstance(rwr, dict) or sorted(rwr) != sorted(RWR_KEYS):
        raise ValueError("context: rwr needs exactly the keys restart, tol and max_iter")
    omni = context.get("omnipath", False)
    if not isinstance(omni, bool):
        raise TypeError(f"context: omnipath={omni!r}; True (the whole OmniPath protein-protein layer) or False")
    string = context.get("string")
    if string is not None and (not isinstance(string, dict) or sorted(string) != sorted(STRING_KEYS)):
        raise ValueError("context: string needs exactly the keys links, aliases and threshold (STRING's own files, "
                         "which ptmweave does not download)")
    if not omni and string is None:
        raise ValueError("context needs at least one network: omnipath=True or string={...}")
    expressed = context.get("expressed")
    if expressed is not None and not Path(expressed).is_file():
        raise ValueError(f"context: expressed={expressed!r} is not a file (one column, uniprot)")
    return {"rwr": dict(rwr), "omnipath": omni, "string": dict(string) if string else None, "expressed": expressed}


def _omnipath_layer(cache, resolver, fingerprint, options: dict, use_index: bool, folder: Path) -> tuple[Path, dict]:
    """The whole OmniPath protein-protein layer (not the built subgraph: a random walk is not local) as a format 1
    folder for ptmlink, under the licence options of the build's OmniPath source. Returns (folder, record)."""
    mod = connectors.module("omnipath")
    opts = {k: v for k, v in options.items() if k in ("licence", "complexes", "exclude_no_redistribution",
                                                      "min_curated_resources")}
    opts["datasets"] = ["omnipath"]
    _ensure_cached(cache, "omnipath", mod, **opts)
    if use_index:
        e, _ = _index.read(cache, "omnipath", mod, resolver, fingerprint, opts)
    else:
        e = mod.read(cache, resolver, **opts)
    attrs = dict(e.attrs)
    e = e[e["edge_type"] == "protein-protein"]
    ids = sorted(set(e["source_id"]) | set(e["target_id"]))
    nodes = pd.DataFrame({"id": ids, "kind": "protein", "uniprot": ids, "gene": [resolver.gene_of.get(i) for i in ids],
                          "residue": None, "position": None, "ptm": None, "in_input": False}, columns=NODE_COLUMNS)
    meta = mod.meta(cache, **opts)
    manifest = {"format": FORMAT, "ptmweave_version": __version__,
                "created": dt.datetime.now(dt.UTC).replace(microsecond=0).isoformat(),
                "input": {"note": "the whole OmniPath protein-protein layer, the context network of a build"},
                "sources": {"omnipath": {**meta, "options": opts}}, "filters": {}, "unmapped": [],
                "licences": licence_summary(e, {"omnipath": meta}, []), "counts": {}}
    Network(nodes, e.reindex(columns=EDGE_COLUMNS), manifest).write(folder)
    names = sorted({x.strip() for t in e["licence"].dropna().unique() for x in str(t).split(";") if x.strip()})
    record = {"licence": opts.get("licence", "commercial"), "edges": len(e), "licences": names,
              "no_redistribution_resources": dict(attrs.get("no_redistribution_resources", {})),
              "non_commercial": bool(meta["non_commercial"]) or opts.get("licence") == "academic"}
    return folder, record


def _ensure_cached(cache: Cache, name: str, mod, **options):
    if not cache.records(name):
        if cache.offline:
            from .cache import OfflineError
            raise OfflineError(f"{name}: nothing cached and offline; run `ptmweave fetch {name}`")
        mod.fetch(cache, **options)


# ---------- identifier mapping ----------

_RESOLVERS: dict[str, Resolver] = {}     # fingerprint of a mapping table -> its Resolver, for repeated builds


def load_resolver(cache: Cache, mapping=None) -> tuple[Resolver, str, dict | None, str | None]:
    """(resolver, fingerprint, UniProt manifest entry or None, note or None) for the cached UniProt table, or for a
    user's ``mapping`` table."""
    meta = note = table = None
    if mapping is None:
        mod = connectors.module("uniprot")
        _ensure_cached(cache, "uniprot", mod)
        rec = cache.record("uniprot", mod.FILE) or {}
        fingerprint = f"uniprot:{rec['sha256']}" if rec.get("sha256") else None
        resolver = _RESOLVERS.get(fingerprint) if fingerprint else None
        if resolver is None:
            table = mod.read(cache)
            fingerprint = fingerprint or _index.mapping_fingerprint(table)
        meta = mod.meta(cache)
    else:
        table = mapping if isinstance(mapping, pd.DataFrame) else pd.read_csv(mapping, sep=None, engine="python", dtype=str)
        sha = hashlib.sha256((table.to_csv(index=False) if isinstance(mapping, pd.DataFrame) else Path(mapping).read_bytes().decode()).encode()).hexdigest()
        note = f"identifier mapping from a user table (sha256 {sha})"
        fingerprint = f"table:{sha}"
        resolver = _RESOLVERS.get(fingerprint)
    if resolver is None:
        resolver = Resolver.from_table(table)
        _RESOLVERS[fingerprint] = resolver
        while len(_RESOLVERS) > 2:                   # keep the last two mapping tables in memory
            _RESOLVERS.pop(next(iter(_RESOLVERS)))
    return resolver, fingerprint, meta, note


# ---------- build ----------


def build(entities, sources: list[str] | None = None, *, min_evidence: str | None = None, expand: str | None = None,
          min_score: dict | None = None, expressed_in: str | None = None, expression_source: str = "proteomicsdb",
          mapping=None, cache: Cache | str | Path | None = None, offline: bool = False,
          source_options: dict | None = None, use_index: bool = True, use_graph: bool | None = None,
          edge_resources: bool = False, tf_sites: bool = False, context: dict | None = None) -> Network:
    """Build a network on the entities of a table (a path to CSV/TSV or a DataFrame).

    - ``use_graph``: read indexed edge sources through the memory-mapped CSR graph (``ptmweave.graph``), built from
      the parquet index on first use; same network. Default on; ``False`` or ``PTMWEAVE_GRAPH=0`` reads the parquet
      index directly.
    - ``use_index``: read sources from their index in the cache (built on first use; see ``ptmweave.index``);
      False parses the cached files every time.
    - ``sources``: connector names; default: the edge sources whose status is "on". A source that is off is refused;
      a non-commercial one is used only when named, and the build warns.
    - ``min_evidence``: keep this evidence class and stronger (curated > high-throughput > predicted > co-evolution).
    - ``min_score``: ``{source: threshold}`` on each source's own score; an edge of that source without a score is
      dropped. What the score is, and its scale, is the source's ``score_kind`` and ``score_range`` (in the manifest).
    - ``expand="upstream:1"``: also add regulators one step upstream of the entities (``enzyme->site`` and
      ``tf->gene`` edges whose target is in the input).
    - ``expressed_in``: keep an added regulator only if ``expression_source`` (ProteomicsDB) reports it in this tissue
      or cell line (its name or BTO id). The input entities are always kept; a regulator without expression data is
      kept and listed in the manifest (``filters.expression_no_data``).
    - ``mapping``: the identifier mapping table (path or DataFrame); default: the cached UniProt table.
    - ``source_options``: ``{source: {option: value}}`` passed to the connector (e.g. OmniPath's ``licence``).
    - ``edge_resources``: also keep the resources behind each edge (OmniPath names them: SIGNOR, PhosphoSite, ...)
      as ``Network.edge_resources``, written beside the network as ``edge_resources.parquet``. Opt-in; the edges, and
      their ``source_db``, are the same either way. A source that names no resources has no rows there.
    - ``tf_sites``: also add the kinases of the TFs' sites: every ``enzyme->site`` edge of the build's sources whose
      site is on a TF of the network (the source of a ``tf->gene`` edge), with the same filters (``min_evidence``,
      ``min_score``, the sources' options such as OmniPath's ``min_curated_resources``, and ``expressed_in``, which
      then also filters these kinases). Opt-in; ``manifest["tf_sites"]`` says which TFs and sites got edges, and how
      many edges the filters left out. A source that scores only the sites it is given (Kinase Library) is not
      searched; the manifest says so.
    - ``context``: ptmlink's context of the Kinase Library's predicted links, which makes the network **format 2**
      (``ptmweave-network/2``: five more edge columns, ``CONTEXT_COLUMNS``, and a manifest ``context`` block). Keys:
      ``rwr={"restart", "tol", "max_iter"}`` (required, no defaults), ``omnipath=True`` (the whole OmniPath
      protein-protein layer, under the build's OmniPath licence options) and/or ``string={"links", "aliases",
      "threshold"}`` (STRING's own files; ptmweave does not download them), and optionally ``expressed`` (a file
      with one column ``uniprot``: ptmlink's expression gate). Needs ``kinase_library`` in ``sources``. Without
      ``context`` the network is format 1, as before.
    """
    cache = cache if isinstance(cache, Cache) else Cache(cache, offline=offline)
    if use_graph is None:
        use_graph = os.environ.get("PTMWEAVE_GRAPH", "1") != "0"
    source_options = source_options or {}
    names = list(sources) if sources is not None else connectors.default_sources()
    steps = _parse_expand(expand)
    allowed = _evidence_allowed(min_evidence)
    min_score = dict(min_score or {})
    unknown = set(min_score) - set(names)
    if unknown:
        raise ValueError(f"min_score names sources not in the build: {sorted(unknown)}")
    unknown = set(source_options) - set(names)
    if unknown:
        raise ValueError(f"source_options names sources not in the build: {sorted(unknown)}")
    for n in names:
        connectors.require_enabled(n)
        connectors.validate_options(n, source_options.get(n, {}))
        if connectors.info(n)["kind"] not in ("edges", "sites"):
            raise ValueError(f"{n} gives {connectors.info(n)['kind']}, not edges or sites; it cannot be a network source")
    site_names = [n for n in names if connectors.info(n)["kind"] == "sites"]
    names = [n for n in names if n not in site_names]
    ctx = _context_spec(context, names)

    manifest_sources, notes = {}, []
    resolver, fingerprint, meta, note = load_resolver(cache, mapping)
    if meta:
        manifest_sources["uniprot"] = meta
    if note:
        notes.append(note)

    df, input_record = _read_entities(entities)
    proteins, sites, unmapped = resolve_entities(df, resolver)
    covered = proteins | {parse_id(s)["uniprot"] for s in sites}

    # context: the networks ptmlink walks on (format 1 folders), made before the Kinase Library is scored
    import tempfile

    ctx_tmp = tempfile.TemporaryDirectory(prefix="ptmweave-context-") if ctx else None
    ctx_args, layer = None, None
    if ctx:
        ctx_args = {"rwr": ctx["rwr"], "omnipath": None, "string": ctx["string"], "expressed": ctx["expressed"]}
        if ctx["omnipath"]:
            ctx_args["omnipath"], layer = _omnipath_layer(cache, resolver, fingerprint,
                                                          source_options.get("omnipath", {}), use_index,
                                                          Path(ctx_tmp.name) / "omnipath")
    columns = EDGE_COLUMNS + (CONTEXT_COLUMNS if ctx else [])
    ctx_record = None

    # edges
    frames, labels, support, behind_edges = [], {}, {}, {}
    for n in names:
        mod = connectors.module(n)
        opts = source_options.get(n, {})
        _ensure_cached(cache, n, mod, **opts)
        targets = sites | covered
        if use_index and getattr(mod, "INDEXABLE", False) and use_graph:
            from . import graph as _graph

            e, ix = _graph.read(cache, n, mod, resolver, fingerprint, opts, targets)
        elif use_index and getattr(mod, "INDEXABLE", False):
            e, ix = _index.read(cache, n, mod, resolver, fingerprint, opts, targets=targets)
        else:
            extra = {"context": ctx_args} if ctx and n == "kinase_library" else {}
            e, ix = mod.read(cache, resolver, sites=sorted(sites), proteins=sorted(covered), **opts, **extra), None
            if extra:
                ctx_record = dict(e.attrs.get("context") or {})
        e = e[e["target_id"].isin(targets)]          # every edge the build can use ends at an entity
        meta = mod.meta(cache, **opts)
        if ix:
            meta["index"] = {k: ix[k] for k in ("key", "built", "rows", "used", "graph") if k in ix}
        flags = e.attrs.get("licence_flags", {})
        meta["non_commercial"] = flags.get("non_commercial", meta["non_commercial"])
        meta["no_redistribution"] = flags.get("no_redistribution", meta["redistribution"] in ("no", "unknown"))
        if opts:
            meta["options"] = opts
        meta.update(e.attrs.get("provenance", {}))       # e.g. the tool that scored a predicting source
        if e.attrs.get("dropped"):
            meta["rows_not_used"] = group_reasons(e.attrs["dropped"])
        if e.attrs.get("complexes"):
            meta["complexes"] = dict(e.attrs["complexes"])
        if e.attrs.get("unconfirmed_resources"):
            meta["unconfirmed_resources"] = list(e.attrs["unconfirmed_resources"])
        if "excluded_resources" in e.attrs:
            meta["excluded_resources"] = dict(e.attrs["excluded_resources"])
        if "no_redistribution_resources" in e.attrs:
            support[n] = (dict(e.attrs["no_redistribution_resources"]), e[[*_EDGE_KEY, "resources"]])
        if edge_resources and "resources" in e:
            behind_edges[n] = e[[*_EDGE_KEY, "resources"]]
        manifest_sources[n] = meta
        if meta["non_commercial"]:
            msg = f"{meta['title']} is in this network: {meta['licence']}; its data may not be used commercially"
            notes.append(msg)
            warnings.warn(msg, NonCommercialWarning, stacklevel=2)
        for side in ("source", "target"):
            col = f"{side}_gene"
            if col in e:
                labels.update({i: g for i, g in zip(e[f"{side}_id"], e[col]) if isinstance(g, str) and g})
        frames.append(e.reindex(columns=columns))
    edges = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=columns)
    if ctx_tmp is not None:
        ctx_tmp.cleanup()

    # filters
    edges = edges[edges["evidence_class"].isin(allowed)]
    for n, threshold in min_score.items():
        mine = edges["source_db"] == n
        edges = edges[~mine | (pd.to_numeric(edges["score"], errors="coerce") >= threshold)]

    entity_ids = sites | covered
    src_in = edges["source_id"].isin(entity_ids)
    tgt_in = edges["target_id"].isin(entity_ids)
    core = edges[src_in & tgt_in]
    added = edges.iloc[0:0]
    expression_no_data = []
    if steps:
        added = edges[~src_in & tgt_in & edges["edge_type"].isin(UPSTREAM_TYPES)]
        if expressed_in is not None:
            regulators = sorted({parse_id(s)["uniprot"] for s in added["source_id"]})
            expressed, no_data, meta = _expressed(cache, resolver, expression_source, regulators, expressed_in)
            manifest_sources[expression_source] = meta
            expressed |= set(no_data)        # no expression data: kept, and listed in the manifest
            expression_no_data = no_data
            if meta["non_commercial"]:
                msg = f"{meta['title']} was used to filter by expression: {meta['licence']}"
                notes.append(msg)
                warnings.warn(msg, NonCommercialWarning, stacklevel=2)
            added = added[added["source_id"].map(lambda s: parse_id(s)["uniprot"] in expressed)]
    elif expressed_in is not None and not tf_sites:
        raise ValueError("expressed_in filters the regulators added by expand or tf_sites; it needs "
                         "expand='upstream:1' or tf_sites=True")
    edges = pd.concat([core, added], ignore_index=True).drop_duplicates(
        subset=["source_id", "target_id", "edge_type", "source_db"])

    # kinases of the TFs' sites (opt-in)
    tf_record = None
    if tf_sites:
        tfs = sorted({parse_id(s)["uniprot"] for s in edges.loc[edges["edge_type"] == "tf->gene", "source_id"]})
        found, not_used, not_searched = [], {}, {}

        def leave_out(reason, mask):
            if int(mask.sum()):
                not_used[reason] = not_used.get(reason, 0) + int(mask.sum())

        for n in names:
            mod = connectors.module(n)
            if getattr(mod, "SCORES_GIVEN_SITES", False):
                not_searched[n] = "it scores only the sites it is given"
                continue
            opts = source_options.get(n, {})
            if use_index and getattr(mod, "INDEXABLE", False):
                e, _ = _index.read(cache, n, mod, resolver, fingerprint, opts)
            else:
                e = mod.read(cache, resolver, **opts)
            on_tf = e["target_id"].str.split("-").str[0].isin(tfs) & e["target_id"].str.contains("-", regex=False)
            e = e[on_tf & (e["edge_type"] == "enzyme->site")]
            for side in ("source", "target"):
                col = f"{side}_gene"
                if col in e:
                    labels.update({i: g for i, g in zip(e[f"{side}_id"], e[col]) if isinstance(g, str) and g})
            if edge_resources and "resources" in e:
                behind_edges[n] = pd.concat([behind_edges.get(n, e.iloc[0:0])[[*_EDGE_KEY, "resources"]],
                                             e[[*_EDGE_KEY, "resources"]]], ignore_index=True)
            if n in support:
                support[n] = (support[n][0], pd.concat([support[n][1], e[[*_EDGE_KEY, "resources"]]],
                                                       ignore_index=True))
            e = e.reindex(columns=EDGE_COLUMNS)
            leave_out("min_evidence", ~e["evidence_class"].isin(allowed))
            e = e[e["evidence_class"].isin(allowed)]
            if n in min_score:
                ok = pd.to_numeric(e["score"], errors="coerce") >= min_score[n]
                leave_out("min_score", ~ok)
                e = e[ok]
            found.append(e)
        new = pd.concat(found, ignore_index=True) if found else edges.iloc[0:0]
        if expressed_in is not None and len(new):
            kinases = sorted({parse_id(s)["uniprot"] for s in new["source_id"]})
            expressed, no_data, meta = _expressed(cache, resolver, expression_source, kinases, expressed_in)
            if expression_source not in manifest_sources and meta["non_commercial"]:
                msg = f"{meta['title']} was used to filter by expression: {meta['licence']}"
                notes.append(msg)
                warnings.warn(msg, NonCommercialWarning, stacklevel=2)
            manifest_sources[expression_source] = meta
            expression_no_data = sorted(set(expression_no_data) | set(no_data))
            ok = new["source_id"].map(lambda s: parse_id(s)["uniprot"] in (expressed | set(no_data)))
            leave_out("expressed_in", ~ok)
            new = new[ok]
        edges = pd.concat([edges, new], ignore_index=True).drop_duplicates(
            subset=["source_id", "target_id", "edge_type", "source_db"])
        mine = edges[(edges["edge_type"] == "enzyme->site")
                     & edges["target_id"].map(lambda s: "-" in s and s.split("-")[0] in tfs)]
        tf_record = {"tfs": tfs, "tfs_without_site_edges": sorted(set(tfs) - {s.split("-")[0] for s in mine["target_id"]}),
                     "sites": sorted(set(mine["target_id"])), "edges": len(mine),
                     "sources": {k: int(v) for k, v in mine["source_db"].value_counts().sort_index().items()},
                     "not_used": dict(sorted(not_used.items()))}
        if not_searched:
            tf_record["not_searched"] = not_searched

    # which resources stand in the way of redistribution, and how many of this network's edges each is behind
    for n, (blocking, rows_of) in support.items():
        mine = edges.loc[edges["source_db"] == n, _EDGE_KEY].merge(rows_of.drop_duplicates(_EDGE_KEY), on=_EDGE_KEY)
        behind = mine["resources"].str.split(";").explode().value_counts()
        manifest_sources[n]["no_redistribution_resources"] = {
            r: {"sharing": sharing, "edges": int(behind.get(r, 0))} for r, sharing in blocking.items()}

    # nodes
    input_ids = proteins | sites
    ids = input_ids | set(edges["source_id"]) | set(edges["target_id"])
    rows = []
    for i in sorted(ids):
        p = parse_id(i)
        rows.append({"id": i, **p, "gene": resolver.gene_of.get(p["uniprot"]) or labels.get(i) or labels.get(p["uniprot"]),
                     "in_input": i in input_ids})
    nodes = pd.DataFrame(rows, columns=["id", "kind", "uniprot", "gene", "residue", "position", "ptm", "in_input"])

    # site sources: no edges; they report which site nodes they have as experimentally reported
    for n in site_names:
        meta = _site_report(cache, n, resolver, fingerprint if use_index else None, source_options.get(n, {}),
                            nodes, sites)
        manifest_sources[n] = meta
        msg = f"{meta['title']} is in this network: {meta['licence']}; its data may not be used commercially"
        notes.append(msg)
        warnings.warn(msg, NonCommercialWarning, stacklevel=2)

    filters = {"sources": [*names, *site_names], "min_evidence": min_evidence, "evidence_classes_kept": allowed, "min_score": min_score,
               "expand": expand, "expressed_in": expressed_in}
    if expressed_in is not None:
        filters["expression_source"] = expression_source
        filters["expression_no_data"] = expression_no_data
    if tf_sites:
        filters["tf_sites"] = True
    manifest = {
        "format": FORMAT, "ptmweave_version": __version__,
        "created": dt.datetime.now(dt.UTC).replace(microsecond=0).isoformat(),
        "input": input_record, "sources": manifest_sources, "filters": filters, "unmapped": unmapped,
        "licences": licence_summary(edges, manifest_sources, notes), "counts": {},
    }
    if tf_record is not None:
        manifest["tf_sites"] = tf_record
    if ctx:
        manifest["format"] = "ptmweave-network/2"
        manifest["context"] = _context_manifest(ctx, ctx_record or {}, layer, manifest["licences"])
    if not edge_resources:
        return Network(nodes, edges, manifest)
    tables = []
    for n, rows_of in behind_edges.items():
        mine = edges.loc[edges["source_db"] == n, _EDGE_KEY].merge(rows_of.drop_duplicates(_EDGE_KEY), on=_EDGE_KEY)
        mine = mine.assign(source_db=n, resource=mine["resources"].str.split(";")).explode("resource")
        tables.append(mine[mine["resource"].notna() & (mine["resource"] != "")])
    table = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame(columns=RESOURCE_COLUMNS)
    manifest["edge_resources"] = {"sources": sorted(behind_edges)}
    return Network(nodes, edges, manifest, table[RESOURCE_COLUMNS])


def _context_manifest(ctx: dict, record: dict, layer: dict | None, licences: dict) -> dict:
    """The manifest's context block, and the context networks' licences merged into the licence summary."""
    expressed = None
    if ctx["expressed"]:
        p = Path(ctx["expressed"])
        expressed = {"file": p.name, "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
                     "gate": (record.get("gate") or {})}
    out = {"source": "kinase_library", "ptmlink_version": record.get("ptmlink_version") or _ptmlink_version(),
           "rwr": ctx["rwr"], "networks": record.get("networks") or {}, "expressed": expressed,
           "columns": list(CONTEXT_COLUMNS)}
    if not out["networks"]:
        out["networks"] = {n: {"not_run": record.get("not_run", "ptmlink computed no context")}
                           for n in ("omnipath", "string") if (ctx["omnipath"] if n == "omnipath" else ctx["string"])}
    if layer is not None:
        out["omnipath_layer"] = {"licence": layer["licence"], "edges": layer["edges"]}
        licences["licences"] = sorted(set(licences["licences"]) | {f"{x} (used for context)" for x in layer["licences"]})
        if layer["no_redistribution_resources"]:
            licences["no_redistribution"] = True
            licences["notes"].insert(0, "The context network has OmniPath resources that do not allow "
                                        "redistribution: " + ", ".join(sorted(layer["no_redistribution_resources"])))
        if layer["non_commercial"]:
            licences["non_commercial"] = True
            licences["notes"].insert(0, "The context network was built with OmniPath licence='academic'")
    if ctx["string"]:
        licences["licences"] = sorted(set(licences["licences"]) | {STRING_LICENCE})
        out["string"] = {"threshold": int(ctx["string"]["threshold"]),
                         "files": {k: Path(ctx["string"][k]).name for k in ("links", "aliases")}}
    return out


def _ptmlink_version() -> str:
    try:
        import ptmlink
        return ptmlink.__version__
    except ImportError:
        return "unknown"


def _site_report(cache, name, resolver, fingerprint, opts, nodes, input_sites) -> dict:
    """The manifest entry of a site source: which input sites and network sites it reports, with references."""
    mod = connectors.module(name)
    site_nodes = set(nodes.loc[nodes["kind"] == "site", "id"])
    opts = dict(opts)
    if "types" not in opts and hasattr(mod, "types_for"):
        opts["types"] = mod.types_for({parse_id(s)["ptm"] for s in site_nodes}) or list(mod.TYPES)
    missing = [t for t in opts.get("types", []) if cache.record(name, mod.file(t)) is None] if hasattr(mod, "file") \
        else ([] if cache.records(name) else [None])
    if missing:
        if cache.offline:
            from .cache import OfflineError
            raise OfflineError(f"{name}: {', '.join(map(str, missing))} not cached and offline; run `ptmweave fetch {name}`")
        mod.fetch(cache, **({**opts, "types": missing} if missing != [None] else opts))
    if fingerprint and getattr(mod, "INDEXABLE", False):
        table, ix = _index.read(cache, name, mod, resolver, fingerprint, opts, targets=site_nodes, column="id")
    else:
        table, ix = mod.read(cache, resolver, proteins=sorted({parse_id(s)["uniprot"] for s in site_nodes}), **opts), None
    refs = dict(zip(table["id"], table["reference"]))
    meta = mod.meta(cache, **opts)
    meta["no_redistribution"] = meta["redistribution"] in ("no", "unknown")
    meta["options"] = opts
    if ix:
        meta["index"] = {k: ix[k] for k in ("key", "built", "rows", "used") if k in ix}
    if table.attrs.get("dropped"):
        meta["rows_not_used"] = group_reasons(table.attrs["dropped"])
    inp = sorted(input_sites)
    meta["sites"] = {
        "input_sites": len(inp), "input_reported": sum(s in refs for s in inp),
        "input_not_reported": [s for s in inp if s not in refs],
        "network_sites": len(site_nodes), "network_reported": sum(s in refs for s in site_nodes),
        "references": {s: refs[s] for s in inp if refs.get(s)},
    }
    return meta


def _expressed(cache, resolver, name, proteins, where) -> tuple[set, dict]:
    connectors.require_enabled(name)
    mod = connectors.module(name)
    if not cache.offline:
        mod.fetch(cache, proteins=proteins)
    table = mod.read(cache, resolver, proteins=proteins)
    want = str(where).strip().lower()
    hit = table[(table["tissue"].str.lower() == want) | (table["tissue_id"].str.lower() == want)]
    no_data = sorted(table.attrs.get("no_data", []))
    return set(hit.loc[hit["expressed"], "uniprot"]), no_data, mod.meta(cache)


def group_reasons(dropped: dict) -> dict:
    """Counts of rows not used, by reason, with accessions and numbers taken out of the reasons so that a large
    source gives a short list ("residue Rn does not match the canonical sequence of <accession> (Sn)")."""
    out: dict = {}
    for reason, n in dropped.items():
        key = re.sub(r"\d+", "n", ACCESSION_IN_TEXT.sub("<accession>", str(reason)))
        out[key] = out.get(key, 0) + int(n)
    return dict(sorted(out.items(), key=lambda kv: (-kv[1], kv[0])))


def licence_summary(edges: pd.DataFrame, sources: dict, notes: list[str]) -> dict:
    """Which licences the network contains, and whether any is non-commercial or forbids redistribution."""
    names = set()
    for text in edges["licence"].dropna().unique():
        names.update(x.strip() for x in str(text).split(";") if x.strip())
    for n, meta in sources.items():
        if connectors.info(n)["kind"] != "edges":
            names.add(f"{meta['title']}: {meta['licence']} (used for {connectors.info(n)['kind']}; no rows in the network)")
    nc = any(m["non_commercial"] for m in sources.values())
    nr = any(m.get("no_redistribution", m["redistribution"] in ("no", "unknown")) for m in sources.values())
    return {"licences": sorted(names), "non_commercial": nc, "no_redistribution": nr,
            "notes": [*notes, ("Licences as recorded by ptmweave from each source's terms on the date in sources.toml; "
                               "check them before use or redistribution. Not legal advice.")]}



class _CallableModule(types.ModuleType):
    """Importing this submodule binds it as ``ptmweave.build``, over the function of that name: calling it calls
    :func:`build`."""

    def __call__(self, *args, **kwargs):
        return self.build(*args, **kwargs)


sys.modules[__name__].__class__ = _CallableModule
