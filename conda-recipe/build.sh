#!/bin/bash
set -euxo pipefail

# Install the ecc_finder Python package (scripts are installed via setup.py scripts=glob)
${PYTHON} -m pip install . --no-deps --ignore-installed --no-build-isolation -vv

# Ensure eccFinder_lib is in site-packages (conda-build sometimes misses this with build.sh)
if [ -n "${SP_DIR:-}" ]; then
    if [ ! -d "${SP_DIR}/eccFinder_lib" ]; then
        cp -r eccFinder_lib "${SP_DIR}/"
    fi
fi

mkdir -p ${PREFIX}/bin

# Build and install TideHunter from source
# (not available on bioconda for osx-arm64; PyPI TideHunter is an unrelated package)
git clone --depth 1 https://github.com/yangao07/TideHunter ${SRC_DIR}/_tidehunter
cd ${SRC_DIR}/_tidehunter
git submodule update --init --recursive
make
cp bin/TideHunter ${PREFIX}/bin/

# Build and install Genrich from source
# (not available on bioconda for osx-arm64; not on PyPI)
git clone --depth 1 https://github.com/jsh58/Genrich ${SRC_DIR}/_genrich
cd ${SRC_DIR}/_genrich
cc -g -Wall -std=gnu99 -O2 -o Genrich Genrich.c -lz -lm
cp Genrich ${PREFIX}/bin/
