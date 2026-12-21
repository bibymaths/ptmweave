# CLAUDE.md: ptmweave

ptmweave builds PTM and regulatory networks from public databases, restricted to a user's entities, and writes
format v1 (`schema/network-v1.schema.json`). It depends on no other ecosystem repository and none imports it:
**chronosptm** (time series), **KinOpt / TFOpt** (weights), **phoskintime** (models), **phoskintime-vis** (viewer),
**phoskintime-models** (fitted results) share only the file format.

## Hard rules
1. **No data in git.** Nothing downloaded from a source is committed, packaged or uploaded. Fixtures in
   `tests/fixtures/` are small and **invented**: they copy a source's format, never its rows. `tools/check_public_safe.py`
   refuses data files elsewhere.
2. **Licence first.** A connector needs its source's licence, URL and date read in `src/ptmweave/sources.toml`. Terms
   not found or not confirmed: the connector stays `off`, with the reason. Non-commercial terms: `opt-in`, never default,
   and every build that uses them says so (warning, manifest licence summary). Not legal advice.
   Owner's exception (2026-12-20): dbPTM states no licence but is opt-in, non-commercial and not redistributed, by the
   owner's decision recorded in its `sources.toml` notes. No other source without stated terms is enabled (KiNet's
   EPSD rows only with `include_unlicensed=True`).
3. **Never invent** a source format, endpoint, licence, version or number. Check it against the source's own
   documentation and say what you checked.
4. **Network calls only in connectors** (and `cache.download`). The test suite runs offline; live tests are marked
   `live` and run only with `uv run pytest -m live`.
5. **Say what was not run.** Tests on fixtures say nothing about the real sources.
6. Never change phoskintime, phoskintime-vis, phoskintime-models, KinOpt, TFOpt or chronosptm. Proposals go in
   `docs/INTEGRATION.md`.
7. Never push, tag, publish or deploy. The owner does that; prepare it and give the exact commands.
8. Unmapped entities are reported (manifest `unmapped`), never dropped silently.

## Commands
`uv sync --locked --extra dev --extra plot`; `uv run pytest -q`; `uv run pytest -m live` (network);
`uvx ruff check`; `python3 tools/check_public_safe.py`; `python3 tools/check_release.py --consistency`;
`uv run --only-group docs zensical build --strict`; `python3 tools/build_brand.py`.
CLI: `ptmweave sources | fetch <source> | build | map <entities> | show <dir> | check <dir> | licences <dir>`.

## Where things are
`src/ptmweave/`: `ids.py` (canonical ids, resolver), `cache.py` (downloads, provenance), `connectors/` (one module per
source: `fetch`, `read`, `meta`), `build.py` (subgraph, expand, filters, manifest), `network.py` (Network, format v1,
check), `plot.py`, `cli.py`, `sources.toml`. The schema exists twice (`schema/` and `src/ptmweave/schema/`) and the two
must be identical (`check_release.py`). Docs in `docs/` (one page per source in `docs/sources/`).
