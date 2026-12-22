"""ptmweave: PTM and regulatory networks from public databases, restricted to the entities in your data."""
__version__ = "0.2.1"

__all__ = ["FORMAT", "Network", "__version__", "build", "check", "read"]   # not "map": `import *` would hide the builtin

# Imported on first use (PEP 562), so that `import ptmweave` and the light CLI commands do not load pandas.
_LAZY = {"build": ".build", "FORMAT": ".network", "Network": ".network", "check": ".network", "read": ".network",
         "map": ".idmap"}


# Submodules, also on first use: `ptmweave.network.schema()` works after a bare `import ptmweave`.
# (`ptmweave.build` is the function, or after `import ptmweave.build` the module, which is callable as the function.)
_SUBMODULES = {"cache", "cli", "connectors", "graph", "idmap", "ids", "index", "network", "plot"}


def __getattr__(name):
    import importlib

    if name in _LAZY:
        value = getattr(importlib.import_module(_LAZY[name], __name__), "map_entities" if name == "map" else name)
        globals()[name] = value
        return value
    if name in _SUBMODULES:
        return importlib.import_module(f".{name}", __name__)
    raise AttributeError(f"module 'ptmweave' has no attribute {name!r}")


def __dir__():
    return sorted({*globals(), *_LAZY, *_SUBMODULES})
