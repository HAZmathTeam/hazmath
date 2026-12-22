# HAZniCS examples (SWIG module `haznics`, legacy FEniCS)

### Quick start
Use bash. Clone this branch, install what the examples need, and build:
```
git clone -b haznics-swigs https://github.com/HAZmathTeam/hazmath.git hazmath-swig
cd hazmath-swig/examples/haznics
sh install_haznics.sh
source setup.rc
python3 -c "import haznics; print(haznics.__file__)"
```
The last line should print `.../hazmath-swig/swig_files/haznics.py`. In every new
terminal, run `source setup.rc` again.

The script installs [cbc.block](https://github.com/blocknics/cbc.block) and
[baryrat](https://pypi.org/project/baryrat/) with pip. To install them yourself:
```
python3 -m pip install --user --no-deps "git+https://github.com/blocknics/cbc.block.git" baryrat
```
On Debian/Ubuntu, add `--break-system-packages`. Keep `--no-deps`: without it, pip
also tries to install FEniCS.

Run one example:
```
python3 poisson.py
```
or all 13 examples and tests, from `examples/haznics`:
```
for f in *.py tests/test_*.py; do
  [ $f = ufl_compat.py ] && continue
  (cd $(dirname $f) && python3 $(basename $f) > $(basename $f .py).log 2>&1) && echo "ok   $f" || echo "FAIL $f"
done
```
This prints `ok` or `FAIL` for each one. The output of each script is in a `.log`
file next to it, and the Stokes solutions (for ParaView) are in `results/`.

The 3D-1D example calls the metric AMG in the C library; it does not use
`haznics`:
```
cd ../xd_1d_models
make
python3 run_solver.py | grep Num_iter
```
It should converge in 7 iterations.

The rest of this file has the details.

### Requirements
- swig >= 4.0.0 (check [this](http://www.swig.org/download.html) for software download and [this](https://github.com/swig/swig/wiki/Getting-Started) for installing)
- python >= 3.5 (with numpy >= 1.13.3)
- cmake >= 3.12

### Install additional packages (required by HAZniCS demos): 
- Edit, if needed, `install_haznics.sh` to match your system and execute with 
```
/bin/sh ./install_haznics.sh
``` 
(this installs [FEniCS v2019](https://fenicsproject.org/download/archive/) if it is not there, [cbc.block](https://github.com/blocknics/cbc.block) and [baryrat](https://pypi.org/project/baryrat/), and builds hazmath with `haznics=yes`)
### Making `import haznics` work
The Python module is `swig_files/haznics.py` together with `swig_files/_haznics.so`,
built by `make install` with `haznics=yes`. Python only needs to find the
`swig_files` directory; `_haznics.so` finds `lib/libhazmath.so` on its own
(its runpath is set at build time), so `LD_LIBRARY_PATH` is not needed.
Choose one of the following.

- **Per shell session.** Run in bash, from any directory:
```
source /path/to/hazmath/examples/haznics/setup.rc
```
This adds `swig_files` to `PYTHONPATH` (once, even if sourced again) and runs
`dijitso clean` when legacy FEniCS is installed.

- **Every new shell.** Add the same `source` line to `~/.bashrc`.

- **Without environment variables.** Put a `.pth` file in the user
`site-packages` of the Python that will run the demos:
```
SITE=$(/usr/bin/python3 -m site --user-site)
mkdir -p "$SITE"
echo /path/to/hazmath/swig_files > "$SITE/haznics.pth"
```
That Python then finds `haznics` in every shell, script and IDE. Delete
`haznics.pth` to undo.

Check with
```
python3 -c "import haznics; print(haznics.__file__)"
```

Use the Python that matches the installed FEniCS/dolfinx and petsc4py (for the
Debian/Ubuntu packages, `/usr/bin/python3`); see `README_porting2dolfinx.md`.

### Running tests
```
cd tests/
python3 test_haznics.py
python3 test_blockmat.py
python3 test_params.py
python3 test_hxcurl.py
python3 test_rational_approx.py
```
`test_rational_approx.py` needs [baryrat](https://pypi.org/project/baryrat/).

The Debian/Ubuntu packages of legacy FEniCS use `ufl_legacy`, while cbc.block
imports `ufl`. The demos import `ufl_compat.py` before cbc.block for this
reason; do the same in your own scripts.

### Running demos, e.g. Poisson equation
```
python3 poisson.py
```
