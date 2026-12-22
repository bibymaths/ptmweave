"""ProteomicsDB: protein expression per tissue, body fluid or cell line, used only to filter regulators.

Fetched from the public API 1.1 (``proteinexpression.xsodata``, no registration; https://www.proteomicsdb.org/api),
one request per protein and tissue category, saved as ``expression_<ACC>_<category>.json``. The responses carry no
release or version header (checked 2026-12-20: only Server, Date, Content-Type, cache-control, expires), so the
version recorded is the retrieval date. ``CALCULATION_METHOD=0`` is the value that returned data; the API page does not
document the codes, so its meaning is unconfirmed.

Licence (https://www.proteomicsdb.org/disclaimer, read 2026-12-20): data under CC BY 2.5 (s6); the service is licensed
"for research purposes" (s3). Opt-in, treated as non-commercial (see sources.toml)."""
from __future__ import annotations

import datetime as dt
import json
import re
import warnings
from urllib.parse import quote

import pandas as pd

from ..cache import OfflineError
from . import info, source_meta, validate_options

NAME = "proteomicsdb"
URL = "https://www.proteomicsdb.org/proteomicsdb/logic/api/proteinexpression.xsodata"
QUERY = ("{url}/InputParams(PROTEINFILTER='{acc}',MS_LEVEL=1,TISSUE_ID_SELECTION='',"
         "TISSUE_CATEGORY_SELECTION='{category}',SCOPE_SELECTION=1,GROUP_BY_TISSUE=1,CALCULATION_METHOD=0,"
         "EXP_ID=-1)/Results?$format=json")
CATEGORY = "tissue;fluid"          # or "cell line"
COLUMNS = ["uniprot", "tissue", "tissue_id", "intensity", "expressed"]
_ACCESSION = re.compile(r"^[A-Z0-9]{6,10}(-\d+)?$")


class FetchWarning(UserWarning):
    """Some proteins could not be fetched from ProteomicsDB."""


def _slug(category: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", category.lower()).strip("-")


def file_name(accession: str, category: str = CATEGORY) -> str:
    return f"expression_{accession}_{_slug(category)}.json"


def url(accession: str, category: str = CATEGORY) -> str:
    return QUERY.format(url=URL, acc=quote(accession, safe=""), category=quote(category, safe=";"))


def meta(cache=None, **options) -> dict:
    return source_meta(NAME, cache)


def _cached(cache, file: str) -> bool:
    try:
        cache.path(NAME, file)
        return True
    except OfflineError:
        return False


def _results(path) -> list[dict]:
    data = json.loads(path.read_text())
    results = data["d"]["results"]
    if not isinstance(results, list):
        raise TypeError("'d.results' is not a list")
    return results


def fetch(cache, proteins=(), category: str = CATEGORY, **options) -> list[dict]:
    """Download the expression profile of each protein not yet cached for ``category``, one request at a time.
    A protein whose request fails is not cached; it is listed in a :class:`FetchWarning` and returned as a record with
    ``error`` (and no sha256), so the other proteins are still fetched."""
    validate_options(NAME, options)
    out, failed = [], []
    for acc in sorted(set(proteins or ())):
        file = file_name(acc, category) if _ACCESSION.match(acc) else None
        if file is None:
            failed.append({"protein": acc, "file": None, "url": None, "error": "not a UniProt accession"})
            continue
        if _cached(cache, file):
            continue
        u = url(acc, category)
        try:
            rec = cache.download(NAME, u, file, licence=info(NAME)["licence"],
                                 version=dt.date.today().isoformat(), timeout=120)
            _results(cache.folder(NAME) / file)
        except OfflineError:
            raise
        except Exception as e:  # noqa: BLE001 -- any failure of one protein is recorded, not fatal
            (cache.folder(NAME) / file).unlink(missing_ok=True)
            failed.append({"protein": acc, "file": file, "url": u, "error": f"{type(e).__name__}: {e}"})
            continue
        out.append(rec)
    if failed:
        warnings.warn(f"{NAME}: {len(failed)} protein(s) not fetched: "
                      + "; ".join(f"{f['protein']} ({f['error']})" for f in failed), FetchWarning, stacklevel=2)
    return out + failed


def read(cache, resolver=None, proteins=(), category: str = CATEGORY, **options) -> pd.DataFrame:
    """The cached expression of ``proteins`` (all cached proteins of ``category`` if none are given): one row per
    protein and tissue, with uniprot, tissue (TISSUE_NAME), tissue_id (TISSUE_ID, a BTO id), intensity (the
    NORMALIZED_INTENSITY of the response, apparently on a log10 scale) and expressed (the protein has a result for
    that tissue with an intensity value: ProteomicsDB detected it there; no threshold is applied). Proteins with no cached response are listed
    in ``df.attrs["no_data"]``; a protein whose response has no results has no rows and is not listed."""
    validate_options(NAME, options)
    slug = _slug(category)
    if proteins:
        wanted = sorted(set(proteins))
    else:
        pat = re.compile(rf"^expression_(.+)_{re.escape(slug)}\.json$")
        wanted = sorted({m.group(1) for r in cache.records(NAME) if (m := pat.match(r["file"]))})
    rows, no_data = [], []
    for acc in wanted:
        file = file_name(acc, category)
        if not _ACCESSION.match(acc) or not _cached(cache, file):
            no_data.append(acc)
            continue
        for r in _results(cache.path(NAME, file)):
            intensity = pd.to_numeric(r.get("NORMALIZED_INTENSITY"), errors="coerce")
            rows.append({"uniprot": acc, "tissue": r.get("TISSUE_NAME"), "tissue_id": r.get("TISSUE_ID"),
                         "intensity": float(intensity)})
    df = pd.DataFrame(rows, columns=COLUMNS[:-1]).astype({"intensity": float})
    df = (df.sort_values("intensity", ascending=False, na_position="last")
            .drop_duplicates(["uniprot", "tissue_id", "tissue"]).sort_values(["uniprot", "tissue_id"])
            .reset_index(drop=True))
    for c in ("tissue", "tissue_id"):
        df[c] = df[c].fillna("").astype(str)
    df["expressed"] = df["intensity"].notna().astype(bool)
    df.attrs["no_data"] = no_data
    return df[COLUMNS]
