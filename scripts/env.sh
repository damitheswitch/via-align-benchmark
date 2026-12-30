# source me inside WSL: activates the benchmark env
export MAMBA_ROOT_PREFIX="$HOME/micromamba"
eval "$("$HOME/.local/bin/micromamba" shell hook -s bash)"
micromamba activate vabench
export P="${BENCH_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"; export BENCH_ROOT="$P"
export W="$HOME/vabench"
