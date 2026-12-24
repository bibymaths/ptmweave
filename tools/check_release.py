"""Check that a tag may be released: python3 tools/check_release.py vX.Y.Z [ROOT]. Exit 1 and list every problem.

Run by .github/workflows/release.yml before anything is built or published, and by the maintainer before tagging.
- the version of the tag is the one in pyproject.toml, src/ptmweave/__init__.py, CITATION.cff and .zenodo.json;
- CHANGELOG.md has a section "## [X.Y.Z] - YYYY-MM-DD" with a real date, and CITATION.cff the same date-released;
- release-notes/vX.Y.Z.md exists and has no placeholder left;
- every dependency comes from a package index (PyPI refuses a git or URL dependency);
- schema/network-v1.schema.json, network-v2.schema.json and id-rules-v1.json are the same files as the ones inside the package.
`--consistency` (no tag) checks only that the versions agree and the schema copies are equal; CI runs it on every push.
Standard library only."""
from __future__ import annotations

import datetime as dt
import json
import re
import sys
import tomllib
from pathlib import Path

PLACEHOLDERS = ("RELEASE-DATE", "TODO", "TBD")
SCHEMAS = ("schema/network-v1.schema.json", "src/ptmweave/schema/network-v1.schema.json")
COPIES = (SCHEMAS, ("schema/network-v2.schema.json", "src/ptmweave/schema/network-v2.schema.json"),
          ("schema/id-rules-v1.json", "src/ptmweave/schema/id-rules-v1.json"))


def _cff(text: str, key: str) -> str | None:
    m = re.search(rf"(?m)^{key}:\s*['\"]?([^'\"\n]+?)['\"]?\s*$", text)
    return m.group(1).strip() if m else None


def versions(root: Path) -> dict:
    py = tomllib.loads((root / "pyproject.toml").read_text())
    init = re.search(r'__version__\s*=\s*"([^"]+)"', (root / "src" / "ptmweave" / "__init__.py").read_text())
    zenodo = json.loads((root / ".zenodo.json").read_text())
    return {"pyproject.toml": py["project"]["version"], "src/ptmweave/__init__.py": init.group(1) if init else None,
            "CITATION.cff": _cff((root / "CITATION.cff").read_text(), "version"), ".zenodo.json": zenodo.get("version")}


def consistency(root: Path) -> list[str]:
    out = []
    found = versions(root)
    if len(set(found.values())) != 1:
        out.append("versions disagree: " + ", ".join(f"{k} {v!r}" for k, v in found.items()))
    for pair in COPIES:
        a, b = (root / p for p in pair)
        if not a.exists() and not b.exists():
            continue
        if not a.is_file() or not b.is_file() or a.read_bytes() != b.read_bytes():
            out.append(f"{pair[0]} and {pair[1]} must be identical")
    return out


def problems(tag: str, root: Path) -> list[str]:
    m = re.fullmatch(r"v(\d+\.\d+\.\d+)", tag)
    if not m:
        return [f"tag {tag!r} is not vX.Y.Z"]
    version = m.group(1)
    out = [p for p in consistency(root) if not p.startswith("versions disagree")]
    out += [f"{where} has version {v!r}, the tag {version!r}" for where, v in versions(root).items() if v != version]

    head = re.search(rf"(?m)^## \[{re.escape(version)}\] - (\S+)\s*$", (root / "CHANGELOG.md").read_text())
    date = None
    if not head:
        out.append(f"CHANGELOG.md has no section '## [{version}] - YYYY-MM-DD'")
    else:
        try:
            date = dt.date.fromisoformat(head.group(1)).isoformat()
        except ValueError:
            out.append(f"CHANGELOG.md: the date of [{version}] is {head.group(1)!r}, not YYYY-MM-DD")
    released = _cff((root / "CITATION.cff").read_text(), "date-released")
    if date and released != date:
        out.append(f"CITATION.cff has date-released {released!r}, CHANGELOG.md {date!r}")

    notes = root / "release-notes" / f"{tag}.md"
    if not notes.is_file() or not notes.read_text().strip():
        out.append(f"{notes.relative_to(root)} is missing or empty")
    elif left := [p for p in PLACEHOLDERS if p in notes.read_text()]:
        out.append(f"{notes.relative_to(root)} still has {left}")

    py = tomllib.loads((root / "pyproject.toml").read_text())
    deps = list(py["project"]["dependencies"]) + [d for ds in py["project"].get("optional-dependencies", {}).values() for d in ds]
    for dep in deps:
        if "@" in dep or "://" in dep:
            out.append(f"dependency {dep!r} is not from a package index: PyPI refuses it")
    return out


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) not in (1, 2):
        print(__doc__.splitlines()[0])
        return 2
    root = Path(argv[1] if len(argv) == 2 else Path(__file__).resolve().parents[1])
    found = consistency(root) if argv[0] == "--consistency" else problems(argv[0], root)
    for p in found:
        print(f"release check: {p}")
    print("release check: ok" if not found else f"release check: {len(found)} problem(s); nothing may be released")
    return 1 if found else 0


if __name__ == "__main__":
    raise SystemExit(main())
