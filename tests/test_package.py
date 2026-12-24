import ptmweave


def test_version():
    assert ptmweave.__version__ == "0.3.1"


def test_submodules_and_exports_load_on_first_use():
    """A fresh interpreter: `import ptmweave` loads no pandas, and submodules and exports still resolve by attribute
    (the release smoke test calls ptmweave.network.schema())."""
    import subprocess
    import sys

    code = ("import sys, json, ptmweave; assert 'pandas' not in sys.modules; "
            "json.dumps(ptmweave.network.schema()); assert callable(ptmweave.build); "
            "assert ptmweave.graph.FORMAT and ptmweave.Network; print('ok')")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "ok"


def test_build_stays_callable_after_its_submodule_is_imported():
    """Importing ptmweave.build binds the module over the lazy function of the same name (0.1.0 bug); the name must
    still work as the function. `from ptmweave import *` must not shadow the builtin map."""
    import subprocess
    import sys

    code = ("import ptmweave as pw, pandas as pd; from ptmweave.build import NonCommercialWarning, build; "
            "assert callable(pw.build);\n"
            "try:\n pw.build(pd.DataFrame({'x': [1]}), sources=[], mapping=pd.DataFrame({'uniprot': ['Q9ZZA1']}))\n"
            "except ValueError: print('ok')\n"
            "ns = {}; exec('from ptmweave import *', ns); assert 'map' not in ns")
    out = subprocess.run([sys.executable, "-c", code], check=False, capture_output=True, text=True)
    assert out.stdout.strip() == "ok", out.stderr
