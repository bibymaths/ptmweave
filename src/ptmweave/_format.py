"""The format id, in a module without heavy imports (the CLI reads manifests without pandas)."""
FORMAT = "ptmweave-network/1"
FORMAT_2 = "ptmweave-network/2"    # format 1 plus ptmlink's context columns; written only by a build with context
FORMATS = (FORMAT, FORMAT_2)


def resource_lines(name: str, source: dict) -> list[str]:
    """What a source's manifest entry says about resources that do not allow redistribution, as lines of text."""
    lines = []
    blocking = source.get("no_redistribution_resources")
    if blocking:
        lines.append(f"no-redistribution resources in {name}: " + ", ".join(
            f"{r} ({v['sharing']}, {v['edges']} edge{'' if v['edges'] == 1 else 's'})" for r, v in blocking.items()))
    excluded = source.get("excluded_resources")
    if excluded:
        lines.append(f"excluded from {name}: " + ", ".join(f"{r} ({s})" for r, s in excluded.items()))
    return lines
