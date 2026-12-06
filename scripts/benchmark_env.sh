#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
BENCH_PROJECT_DIR="${ROOT_DIR}/benchmarks"
VENV_DIR="${BENCH_VENV_DIR:-"${ROOT_DIR}/.venv-benchmark"}"
PYTHON="${BENCH_PYTHON:-python3.10}"

usage() {
  cat <<'EOF'
Usage: bash scripts/benchmark_env.sh <command> [args...]

Commands:
  env
    Print export lines for uv project environment switching.

  create
    Create/sync a dedicated benchmark environment and build the C++ extension.

  run <cmd> [args...]
    Run a command inside the benchmark environment.

Environment variables:
  BENCH_VENV_DIR   Path to the benchmark venv directory (default: .venv-benchmark)
  BENCH_PYTHON     Python interpreter for the benchmark env (default: python3.10)
EOF
}

cmd="${1:-}"
shift || true

case "$cmd" in
  env)
    printf 'export UV_PROJECT=%q\n' "$BENCH_PROJECT_DIR"
    printf 'export UV_PROJECT_ENVIRONMENT=%q\n' "$VENV_DIR"
    printf 'export UV_PYTHON=%q\n' "$PYTHON"
    ;;
  create)
    UV_PROJECT_ENVIRONMENT="$VENV_DIR" UV_PYTHON="$PYTHON" uv venv --allow-existing "$VENV_DIR"
    # setuptools-scm includes the Git-tracked Hückel modules in the xyz2mol_tm wheel.
    UV_PROJECT_ENVIRONMENT="$VENV_DIR" UV_PYTHON="$PYTHON" uv pip install --python "$VENV_DIR/bin/python" "numpy<2" "setuptools>=77" "setuptools-scm>=8" wheel
    UV_PROJECT_ENVIRONMENT="$VENV_DIR" UV_PYTHON="$PYTHON" SETUPTOOLS_USE_DISTUTILS=stdlib uv sync --frozen --project "$BENCH_PROJECT_DIR" --python "$PYTHON" --no-build-isolation
    UV_PROJECT_ENVIRONMENT="$VENV_DIR" UV_PYTHON="$PYTHON" uv pip install --python "$VENV_DIR/bin/python" -e "$ROOT_DIR"
    "$VENV_DIR/bin/python" -I -c 'from xyz2mol_tm.huckel_to_smiles.xyz2mol_tmc import get_tmc_mol'
    if [[ "$(uname -s)" == Linux ]]; then
      bash "$ROOT_DIR/scripts/install_benchmark_arc.sh" "$VENV_DIR/bin/python"
    fi
    ;;
  run)
    if [ "$#" -lt 1 ]; then
      usage
      exit 2
    fi
    UV_PROJECT_ENVIRONMENT="$VENV_DIR" UV_PYTHON="$PYTHON" uv run --project "$BENCH_PROJECT_DIR" --frozen --no-sync "$@"
    ;;
  -h|--help|help|"")
    usage
    ;;
  *)
    echo "Unknown command: $cmd" >&2
    usage >&2
    exit 2
    ;;
esac
