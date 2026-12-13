#!/usr/bin/env bash
# Run one dataset/method or the full seven-dataset matrix from the repository root.
set -euo pipefail
cd "$(dirname "$0")/.."

if [[ $# -ne 0 && $# -ne 2 ]]; then
    echo "Usage: bash scripts/run_benchmark.sh [DATASET METHOD]" >&2
    exit 2
fi

cases_dir=${CASES_DIR:-.local/datasets/seven-datasets}
results=${RESULTS_DIR:-.local/reports/seven-datasets}
stores=(spin-wbo borylxat geom-qm9 tmqmg-corrected bde geom-drugs)
methods=(molgr_cpp molgr_fallback rdkit_determine_bonds openbabel_read_xyz xyz2mol_tm
         yarp xyzgraph_cheminf_full cell2mol_v2 tmc_lewisgen arc_perceive)
if [[ $# -eq 2 ]]; then
    stores=("$1")
    methods=("$2")
fi

export PYTHONHASHSEED=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python="${BENCH_VENV_DIR:-.venv-benchmark}/bin/python"
bash scripts/benchmark_env.sh check
for store in "${stores[@]}"; do
    if [[ ! -f "$cases_dir/$store.sqlite" ]]; then
        echo "Missing input: $cases_dir/$store.sqlite" >&2
        exit 1
    fi
done

for method in "${methods[@]}"; do
    options=()
    case "$method" in
        molgr_cpp|molgr_fallback|yarp|arc_perceive) options=(--top-k 10) ;;
    esac
    for store in "${stores[@]}"; do
        cases="$cases_dir/$store.sqlite"
        task=$store
        if [[ "$store" == spin-wbo ]]; then task=spin; fi
        out="$results/$task/$method"
        echo "Running $store / $method"
        "$python" -m benchmarks.dataset_xyz_benchmark.run \
            --cases "$cases" --out "$out" --method "$method" "${options[@]}" \
            --workers "${WORKERS:-64}" --timeout 10 --comparison-timeout 5
        "$python" -m benchmarks.dataset_xyz_benchmark.report \
            --cases "$cases" --results "$out/$method.sqlite" --out "$out/summary.json" > /dev/null
    done
done
