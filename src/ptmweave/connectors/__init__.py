"""Connectors: one module per source. Each has

- ``fetch(cache, **options) -> list[dict]``: download into the cache, verify, record (URL, version or date, sha256,
  licence) and return the records;
- ``read(cache, resolver, **options) -> DataFrame``: the cached data in ptmweave's columns, identifiers resolved
  (edge sources: the format v1 edge columns, plus ``source_gene`` and ``target_gene`` labels where known);
- ``meta(cache=None, **options) -> dict``: source, version, licence (the manifest entry of the source).

``read`` may set ``df.attrs["dropped"]`` (rows not used, counted by reason) and ``df.attrs["licence_flags"]`` (when the
licence depends on the rows, as for OmniPath). The status, licence and terms of each source are in ``sources.toml``.
"""
from __future__ import annotations

import importlib
import tomllib
from importlib import resources


class SourceDisabled(RuntimeError):
    """The source is off: its terms were not found or not confirmed."""


def sources() -> dict:
    """The entries of sources.toml, by connector name."""
    return tomllib.loads(resources.files("ptmweave").joinpath("sources.toml").read_text())


def info(name: str) -> dict:
    found = sources()
    if name not in found:
        raise KeyError(f"no source {name!r}; known: {', '.join(found)}")
    return found[name]


def module(name: str):
    info(name)
    return importlib.import_module(f"ptmweave.connectors.{name}")


def require_enabled(name: str) -> dict:
    entry = info(name)
    if entry["status"] == "off":
        raise SourceDisabled(f"{name} is off: {' '.join(entry.get('reason', 'terms not confirmed').split())}")
    return entry


def default_sources() -> list[str]:
    """The edge sources used when none are named: those with status "on"."""
    return [n for n, e in sources().items() if e["status"] == "on" and e["kind"] == "edges"]


def source_meta(name: str, cache=None, **override) -> dict:
    """The manifest entry of a source: its terms from sources.toml and the records of its cached files."""
    e = info(name)
    files = [{k: r.get(k) for k in ("file", "url", "version", "retrieved", "sha256", "licence")}
             for r in (cache.records(name) if cache is not None else [])]
    versions = sorted({f["version"] for f in files if f.get("version")})
    out = {"title": e["title"], "status": e["status"], "version": "; ".join(versions) or None,
           "licence": e["licence"], "licence_url": e["licence_url"], "non_commercial": e["non_commercial"],
           "redistribution": e["redistribution"], "files": files, "citation": e.get("citation", ""),
           "score_kind": e["score_kind"],
           "score_range": None if e["score_kind"] == "none" else [e.get("score_min"), e.get("score_max")]}
    out.update(override)
    return out


_OPTION_NAMES = {
    "uniprot": (),
    "uniprot_isoforms": (),
    "omnipath": ("datasets", "licence", "complexes", "exclude_no_redistribution", "min_curated_resources"),
    "ptmcode": ("files", "include_propagated"),
    "dbptm": ("types",),
    "kinet": ("include_unlicensed",),
    "proteomicsdb": ("category",),
    "kinase_library": ("from_installed", "min_percentile"),
}


def validate_options(name: str, options: dict) -> None:
    """Reject unused options before fetching, reading, or consulting a cached index.

    Fetch accepts read-time options too: build passes the same options to both operations.
    """
    known = _OPTION_NAMES.get(name, ())
    extra = sorted(set(options) - set(known))
    if extra:
        raise ValueError(f"{name}: unknown option(s) {', '.join(extra)}; known: {', '.join(known) or '(none)'}")
