#!/usr/bin/env bash

# this is meant to be done after a full conda install (or setting up all dependencies)
## making sure we are in the bit-dev conda environment
if [ "${CONDA_DEFAULT_ENV}" != "bit-dev" ]; then
    printf "\n    This should be run in the 'bit-dev' conda environment..\n"
    printf "    You know this, Mike...\n\n"
    return 1 2>/dev/null || exit 1
fi

rm -rf build/ bit.egg-info/

# builds the compiled part (rust/, as bit._native) and installs in editable mode;
# rerun after changing anything in rust/ (needs rust, maturin and cxx-compiler in the env)
pip install --no-build-isolation -e .

if command -v register-python-argcomplete >/dev/null 2>&1; then
    eval "$(register-python-argcomplete bit)"
fi

## docs site (docs/*.md, built with zensical into site/; see docs/build-site.sh)
# pip install zensical
# bash docs/build-site.sh serve               # preview at http://127.0.0.1:8000/bit/
# python docs/update-program-params.py        # refresh the parameter tables of docs/programs.md from the parsers

## if changing conda versions and wanting to install locally entirely (rather than using a prior official conda install of bit)
# conda build -c conda-forge -c bioconda conda-recipe/
# conda create -n bit-dev -c conda-forge -c bioconda --use-local bit rust maturin cxx-compiler
