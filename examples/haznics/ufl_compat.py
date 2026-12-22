"""
\file examples/haznics/ufl_compat.py
To be imported before cbc.block (block).

The Debian/Ubuntu packages of legacy FEniCS use ufl_legacy, because ufl is the
version for dolfinx. cbc.block tests for forms with ufl.Form, so it does not
recognise the forms of legacy FEniCS and does not assemble them. This makes
"import ufl" give ufl_legacy, in the running script only. It does nothing if
there is no ufl_legacy (e.g. FEniCS 2019.1 from other sources).
"""
import sys

try:
    import ufl_legacy
except ImportError:
    pass
else:
    import dolfin  # loads the submodules of ufl_legacy
    for name in [m for m in sys.modules if m.split(".")[0] == "ufl_legacy"]:
        sys.modules["ufl" + name[len("ufl_legacy"):]] = sys.modules[name]
