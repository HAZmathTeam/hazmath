#!/bin/sh
# A simple shell script to get haznics python dependencies
# Setup by Ana Budisa - 2021-07-15 (what a date this is!)
#
# Usage, from any directory: sh install_haznics.sh
# Then, in bash:             source setup.rc
#
# The python packages are installed for the current user only. The demos here
# do not need FEniCS_ii (xii), quadpy and ulfy, so these are not installed.
set -e
cd "$(dirname "$0")"

# Install legacy fenics, if it is not there
if python3 -c "import dolfin" 2>/dev/null; then
    echo "fenics is already installed."
else
    echo "Installing fenics..."
    sudo apt-get install software-properties-common
    sudo add-apt-repository ppa:fenics-packages/fenics
    sudo apt-get update
    sudo apt-get install fenics
    echo "... Done."
fi

# Install cbc.block, and baryrat (for tests/test_rational_approx.py)
# --no-deps: fenics, numpy and scipy are installed already. The variable is
# needed if the system python is marked as externally managed (Debian/Ubuntu).
echo "Installing cbc.block and baryrat..."
PIP_BREAK_SYSTEM_PACKAGES=1 python3 -m pip install --user --no-deps \
    "git+https://github.com/blocknics/cbc.block.git" baryrat
echo "... Done."

# Install hazmath (with the python interface haznics=yes)
echo "Installing hazmath (with haznics)..."
make -C ../.. config shared=yes suitesparse=yes lapack=yes haznics=yes
make -C ../.. install
echo "... Done."
