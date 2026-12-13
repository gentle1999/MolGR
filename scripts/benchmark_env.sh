#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(CDPATH='' cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
BENCH_PROJECT_DIR="${ROOT_DIR}/benchmarks"
VENV_DIR="${BENCH_VENV_DIR:-"${ROOT_DIR}/.venv-benchmark"}"
PYTHON="${BENCH_PYTHON:-3.10.18}"

usage() {
  cat <<'EOF'
Usage: bash scripts/benchmark_env.sh <command> [args...]

Commands:
  env
    Print export lines for uv project environment switching.

  create
    Install the locked MolGR release and benchmark dependencies in one environment.

  check
    Check all ten methods in one interpreter, including the TMC-LewisGen checkout.

  run <cmd> [args...]
    Run a command inside the benchmark environment.

Environment variables:
  BENCH_VENV_DIR   Path to the benchmark venv directory (default: .venv-benchmark)
  BENCH_PYTHON     Python interpreter for the benchmark env (default: 3.10.18)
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
    # Never overlay a development checkout on the release used for reconstruction and scoring.
    UV_PROJECT_ENVIRONMENT="$VENV_DIR" uv sync --locked --project "$BENCH_PROJECT_DIR" --python "$PYTHON"
    "$VENV_DIR/bin/python" -I -c 'from xyz2mol_tm.huckel_to_smiles.xyz2mol_tmc import get_tmc_mol'
    if [[ "$(uname -s)" == Linux ]]; then
      bash "$ROOT_DIR/scripts/install_benchmark_arc.sh" "$VENV_DIR/bin/python"
    fi
    uv pip check --python "$VENV_DIR/bin/python"
    ;;
  check)
    cd "$ROOT_DIR"
    "$VENV_DIR/bin/python" -Es -m benchmarks.check_environment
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
