"""ptmweave: PTM and regulatory networks from public databases, restricted to the entities in your data."""
from __future__ import annotations

import argparse
import json
import sys
import textwrap
import warnings

from . import __version__


def _options(pairs: list[str]) -> dict:
    """KEY=VALUE pairs; a value with commas becomes a list."""
    out = {}
    for p in pairs or []:
        if "=" not in p:
            raise SystemExit(f"ptmweave: option {p!r} is not KEY=VALUE")
        k, v = p.split("=", 1)
        out[k.strip()] = [x for x in v.split(",") if x] if "," in v else v
    return out


def _source_options(pairs: list[str]) -> dict:
    """SOURCE.KEY=VALUE pairs -> {source: {key: value}}."""
    out: dict = {}
    for k, v in _options(pairs).items():
        if "." not in k:
            raise SystemExit(f"ptmweave: --option {k}=... needs SOURCE.KEY=VALUE, e.g. omnipath.licence=academic")
        src, key = k.split(".", 1)
        out.setdefault(src, {})[key] = v
    return out


def _context(args) -> dict | None:
    """build's context from the --context-* flags, or None without them. Nothing has a default."""
    flags = (args.context_rwr, args.context_omnipath, args.context_string_links, args.context_string_aliases,
             args.context_string_threshold, args.context_expressed)
    if not any(flags):
        return None
    context = {}
    if args.context_rwr:
        parts = args.context_rwr.split(",")
        if len(parts) != 3:
            raise SystemExit("ptmweave: --context-rwr RESTART,TOL,MAX_ITER (three values, no defaults)")
        try:
            context["rwr"] = {"restart": float(parts[0]), "tol": float(parts[1]), "max_iter": int(parts[2])}
        except ValueError:
            raise SystemExit(f"ptmweave: --context-rwr {args.context_rwr!r}: RESTART and TOL are numbers, "
                             "MAX_ITER a whole number") from None
    if args.context_omnipath:
        context["omnipath"] = True
    string = (args.context_string_links, args.context_string_aliases, args.context_string_threshold)
    if any(string):
        if not all(string):
            raise SystemExit("ptmweave: STRING context needs --context-string-links, --context-string-aliases and "
                             "--context-string-threshold")
        context["string"] = {"links": string[0], "aliases": string[1], "threshold": int(string[2])}
    if args.context_expressed:
        context["expressed"] = args.context_expressed
    return context


def cmd_sources(args) -> int:
    from .connectors import sources

    rows = sources()
    print(f"{'source':<18}{'status':<8}{'kind':<12}{'licence':<34}checked")
    for name, e in rows.items():
        lic = e["licence"] if len(e["licence"]) <= 32 else e["licence"][:31] + "…"
        print(f"{name:<18}{e['status']:<8}{e['kind']:<12}{lic:<34}{e['checked']}")
    if args.verbose:
        for name, e in rows.items():
            print(f"\n{name} ({e['title']}, {e['homepage']}): {e['status']}")
            print(f"  licence: {e['licence']} ({e['licence_url']})")
            for key in ("reason", "notes"):
                if e.get(key):
                    print(textwrap.indent(textwrap.fill(" ".join(e[key].split()), 100), "  "))
    else:
        print("\n`ptmweave sources -v` gives the terms and the reason for each status.")
    return 0


def cmd_fetch(args) -> int:
    from .cache import Cache
    from .connectors import module, require_enabled

    require_enabled(args.source)
    cache = Cache(args.cache)
    opts = _options(args.option)
    if args.proteins:
        opts["proteins"] = args.proteins.split(",")
    records = module(args.source).fetch(cache, **opts)
    failed = 0
    for r in records or []:
        if r.get("error"):
            failed += 1
            print(f"{args.source}: FAILED {r.get('file') or r.get('protein') or ''}: {r['error']}", file=sys.stderr)
        else:
            print(f"{args.source}: {r['file']}  {r.get('version') or ''}  sha256 {r['sha256'][:12]}…  {r['url']}")
    print(f"cached in {cache.folder(args.source)}")
    return 1 if failed else 0


def cmd_build(args) -> int:
    from .build import build

    min_score = {k: float(v) for k, v in _options(args.min_score).items()}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        net = build(args.entities, sources=args.sources.split(",") if args.sources else None,
                    min_evidence=args.min_evidence, expand=args.expand, min_score=min_score,
                    expressed_in=args.expressed_in, mapping=args.mapping, cache=args.cache, offline=args.offline,
                    use_index=not args.no_index, edge_resources=args.edge_resources, tf_sites=args.tf_sites,
                    context=_context(args),
                    source_options=_source_options(args.option))
    for w in caught:
        print(f"warning: {w.message}", file=sys.stderr)
    out = net.write(args.output, csv=args.csv)
    net.summary()
    print(f"written to {out}")
    return 0


def cmd_map(args) -> int:
    from .idmap import map_entities

    out = map_entities(args.entities, key=args.key, mapping=args.mapping, cache=args.cache, offline=args.offline,
                       isoforms=args.isoforms)
    out.to_csv(args.output, index=False)
    counts = out["status"].value_counts()
    print(f"{len(out)} rows: " + ", ".join(f"{k} {v}" for k, v in counts.items()))
    print(f"written to {args.output}")
    return 0


def cmd_show(args) -> int:
    from .network import read

    read(args.directory).summary()
    return 0


def cmd_check(args) -> int:
    from .network import check

    problems = check(args.directory)
    for p in problems:
        print(f"check: {p}")
    if problems:
        print(f"check: {len(problems)} problem(s)")
    else:
        from pathlib import Path

        fmt = json.loads((Path(args.directory) / "manifest.json").read_text())["format"]
        print(f"check: valid {fmt}")
    return 1 if problems else 0


def cmd_licences(args) -> int:
    from pathlib import Path

    from ._format import FORMATS, resource_lines

    m = json.loads((Path(args.directory) / "manifest.json").read_text())   # no tables needed: fast, no pandas
    if m.get("format") not in FORMATS:
        raise ValueError(f"{args.directory}: format {m.get('format')!r}, expected one of {', '.join(FORMATS)}")
    if args.json:
        print(json.dumps({"licences": m["licences"], "sources": m["sources"]}, indent=1))
        return 0
    lic = m["licences"]
    print("licences in this network: " + ("; ".join(lic["licences"]) or "none"))
    print(f"non-commercial data: {'YES' if lic['non_commercial'] else 'no'}")
    print(f"data that may not be redistributed, or of unknown terms: {'YES' if lic['no_redistribution'] else 'no'}")
    for name, s in m["sources"].items():
        print(f"\n{name}: {s['title']}, version {s.get('version') or 'not given'}")
        print(f"  licence: {s['licence']} ({s['licence_url']})")
        for line in resource_lines(name, s):
            print(f"  {line}")
        if s.get("citation"):
            print(f"  cite: {s['citation']}")
        for f in s.get("files", []):
            print(f"  file: {f['file']} from {f['url']}, {f['retrieved']}, sha256 {f['sha256']}")
    for n in lic.get("notes", []):
        print(f"\nnote: {n}")
    return 0


def cmd_cache_dir(args) -> int:
    from .cache import Cache

    print(Cache(args.cache).root)
    return 0


def cmd_clear_index(args) -> int:
    from .cache import Cache
    from .index import clear

    n = clear(Cache(args.cache), args.source)
    print(f"removed {n} index file(s); the next build parses the cached files again")
    return 0


def parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="ptmweave", description=__doc__)
    ap.add_argument("--version", action="version", version=f"ptmweave {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)
    cache_help = "cache folder (default: PTMWEAVE_CACHE or the user cache folder)"

    p = sub.add_parser("sources", help="list the connectors, their status and licences")
    p.add_argument("-v", "--verbose", action="store_true", help="show the terms and the reason for each status")
    p.set_defaults(func=cmd_sources)

    p = sub.add_parser("fetch", help="download one source into the cache and record it")
    p.add_argument("source")
    p.add_argument("--cache", help=cache_help)
    p.add_argument("--proteins", help="comma-separated accessions (ProteomicsDB fetches per protein)")
    p.add_argument("-o", "--option", action="append", metavar="KEY=VALUE", help="a connector option, repeatable")
    p.set_defaults(func=cmd_fetch)

    p = sub.add_parser("build", help="build a network on the entities of a table and write format v1")
    p.add_argument("entities", help="CSV or TSV: uniprot or gene; residue, position, ptm for sites")
    p.add_argument("-o", "--output", required=True, help="the network directory to write")
    p.add_argument("--sources", help="comma-separated connectors (default: the edge sources that are on)")
    p.add_argument("--min-evidence", choices=["curated", "high-throughput", "predicted", "co-evolution"])
    p.add_argument("--expand", help="upstream:1 adds regulators one step upstream")
    p.add_argument("--min-score", action="append", metavar="SOURCE=X", help="per-source score threshold, repeatable")
    p.add_argument("--expressed-in", help="keep added regulators expressed in this tissue/cell line (ProteomicsDB)")
    p.add_argument("--mapping", help="identifier mapping table instead of the cached UniProt table")
    p.add_argument("--option", action="append", metavar="SOURCE.KEY=VALUE", help="a connector option, repeatable")
    p.add_argument("--csv", action="store_true", help="also write nodes.csv and edges.csv")
    p.add_argument("--edge-resources", action="store_true",
                   help="also write edge_resources.parquet: the resources behind each edge (OmniPath names them)")
    p.add_argument("--tf-sites", action="store_true",
                   help="also add the kinases of the sites of the network's TFs (enzyme->site edges)")
    g = p.add_argument_group("context (ptmlink; makes the network format 2; no defaults)")
    g.add_argument("--context-rwr", metavar="RESTART,TOL,MAX_ITER", help="random walk with restart parameters")
    g.add_argument("--context-omnipath", action="store_true", help="walk on the whole OmniPath protein-protein layer")
    g.add_argument("--context-string-links", metavar="FILE", help="STRING protein.links file (not downloaded)")
    g.add_argument("--context-string-aliases", metavar="FILE", help="STRING protein.aliases file")
    g.add_argument("--context-string-threshold", metavar="N", help="STRING combined-score threshold")
    g.add_argument("--context-expressed", metavar="FILE", help="expressed proteins, one column uniprot (gate)")
    p.add_argument("--cache", help=cache_help)
    p.add_argument("--offline", action="store_true", help="use only cached files")
    p.add_argument("--no-index", action="store_true",
                   help="parse the cached files instead of reading the sources' indexes (slower; same network)")
    p.set_defaults(func=cmd_build)

    p = sub.add_parser("map", help="map genes, accessions and sites to canonical ids, one row per input row")
    p.add_argument("entities", help="CSV or TSV: uniprot, protein or gene; residue, position, ptm (or site) for sites")
    p.add_argument("-o", "--output", required=True, help="the id table to write (CSV)")
    p.add_argument("--key", metavar="COL", help="an input column to copy into the output, so that you can join on it")
    p.add_argument("--mapping", help="identifier mapping table instead of the cached UniProt table")
    p.add_argument("--isoforms", choices=["window"],
                   help="map sites on isoforms by their 15-residue window (status mapped_from_isoform; opt-in; "
                        "reads an optional peptide column)")
    p.add_argument("--cache", help=cache_help)
    p.add_argument("--offline", action="store_true", help="use only cached files")
    p.set_defaults(func=cmd_map)

    for name, func, text in (("show", cmd_show, "summarise a network"),
                             ("check", cmd_check, "validate a network against the format v1 schema")):
        p = sub.add_parser(name, help=text)
        p.add_argument("directory")
        p.set_defaults(func=func)

    p = sub.add_parser("licences", help="the licences, sources and citations of a network")
    p.add_argument("directory")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=cmd_licences)

    p = sub.add_parser("clear-index", help="remove the sources' indexes (rebuilt on the next build)")
    p.add_argument("source", nargs="?", help="one source; default all")
    p.add_argument("--cache", help="cache folder")
    p.set_defaults(func=cmd_clear_index)

    p = sub.add_parser("cache-dir", help="print the cache folder")
    p.add_argument("--cache", help=cache_help)
    p.set_defaults(func=cmd_cache_dir)
    return ap


def main(argv=None) -> int:
    args = parser().parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, KeyError, RuntimeError, FileNotFoundError, ImportError) as e:
        print(f"ptmweave {args.command}: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
