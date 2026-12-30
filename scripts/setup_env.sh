#!/usr/bin/env bash
# No-sudo environment of the benchmark (Linux x86-64 or WSL2 Ubuntu). The versions named here are those of the published runs, except polars (see below).
# This is a version-specified environment, not a build lock: micromamba itself, package builds and all packages not named come from live channels, and DaliLite, GTalign and Reseek 3.01 are installed separately.
# polars is read only by analysis/code/ (the historical shuffled-name control). The version used there was not recorded; 2.2.0 was chosen later and tested.
set -euo pipefail
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
BIN="$HOME/.local/bin"
VIA_COMMIT=429759f549cd9c59c501ae5212abb82da886b916   # via-align v0.3.1
RESEEK_COMMIT=a89a23b                                  # Reseek 3.01, needs a source build with AVX2 where the CPU has no AVX-512
mkdir -p "$BIN"

if [ ! -x "$BIN/micromamba" ]; then
  curl -fLs -o "$BIN/micromamba" https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64
  chmod +x "$BIN/micromamba"
fi
MM="$BIN/micromamba"

if [ ! -d "$MAMBA_ROOT_PREFIX/envs/vabench" ]; then
  "$MM" create -y -n vabench -c conda-forge -c bioconda \
    gxx_linux-64=13.4.0 make=4.4.1 zlib=1.3.2 dssp=4.6.1 foldseek=11.b853a93 usalign=20241201 tmalign=20240303 reseek=2.6.1 \
    python=3.11.16 numpy=2.4.6 pandas=3.1.2 scipy=1.17.1 scikit-learn=1.9.1 statsmodels=0.15.0 matplotlib=3.11.2 seaborn=0.13.2 \
    gemmi=0.7.5 biopython=1.88 requests=2.34.2 tqdm=4.70.2 polars=2.2.0
fi
# sequence clustering of the holdout (scripts/suiteB, scripts/suiteB2)
[ -d "$MAMBA_ROOT_PREFIX/envs/suiteb" ] || "$MM" create -y -n suiteb -c conda-forge -c bioconda mmseqs2=20.ae60e python=3.11.18 pandas=3.1.2 numpy=2.4.6 gemmi=0.7.5 requests=2.34.2

eval "$("$MM" shell hook -s bash)"
micromamba activate vabench
[ "$(foldseek version)" = 11.b853a93 ] || { echo "wrong foldseek version"; exit 1; }

# via-align at the tested commit, from a clone on the Linux file system
SRC="$HOME/src/via-align"
[ -d "$SRC" ] || { mkdir -p "$HOME/src"; git clone https://github.com/anthropics/via-align "$SRC"; }
cd "$SRC"
git checkout --detach "$VIA_COMMIT"
[ "$(git rev-parse HEAD)" = "$VIA_COMMIT" ] || { echo "via-align is not at $VIA_COMMIT"; exit 1; }
git rev-parse HEAD > "$HOME/via-align.commit"
# conda's compiler is named x86_64-conda-linux-gnu-g++; expose it as g++ for the Makefile
ln -sf "$(command -v x86_64-conda-linux-gnu-g++)" "$CONDA_PREFIX/bin/g++"
ln -sf "$(command -v x86_64-conda-linux-gnu-gcc)" "$CONDA_PREFIX/bin/gcc"
make -j"$(nproc)" install PREFIX="$CONDA_PREFIX"
via-align version
make test || sh test/run.sh build
via-align example/1mbo.cif example/1ash.cif
echo "versions:"; g++ --version | head -1; mkdssp --version | head -1; foldseek version; USalign -h 2>&1 | head -3
echo "Not installed here: DaliLite v5 (ekhidna2.biocenter.helsinki.fi/dali, built with -O2), GTalign 1.1.2 (CPU build, commit 852f491 of the repository named in its paper, doi:10.1038/s41467-024-51669-z), Reseek 3.01 (github.com/rcedgar/reseek, commit $RESEEK_COMMIT)."
