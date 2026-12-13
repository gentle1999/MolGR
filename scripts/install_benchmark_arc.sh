#!/usr/bin/env bash
# Install the published ARC perception and resonance implementation into the given Linux venv.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
python=$("$1" -c 'import sys; print(sys.executable)')
prefix=$("$python" -c 'import sys; print(sys.prefix)')
site=$("$python" -c 'import sysconfig; print(sysconfig.get_path("purelib"))')
cache="$root/.local/third-party"
arc_rev=08742a03375eabd0f5f9e4dfaea05271eb9bcdb5
rdl_rev=ab888b96b8b21d61a3cc9f2e2841a702f21088b7
lp_rev=0b42fcd248a6b8b40e5f43ab759904a1f47720d4
mkdir -p "$cache" "$prefix/share" "$prefix/lib"
# A NumPy or Python upgrade can invalidate the compiled modules even when the
# upstream ARC revision stays the same.
recipe=$({
    sha256sum < "$0"
    "$python" -I -c 'import numpy, sys; print(sys.implementation.cache_tag, numpy.__version__)'
} | sha256sum | cut -c1-12)
dest="$prefix/share/molgr-benchmark-arc-$recipe"
if [[ -f "$site/molgr_benchmark_arc.pth" && "$(cat "$site/molgr_benchmark_arc.pth")" == "$dest" ]] &&
    "$python" -I -c 'from arc.species.perceive import perceive_molecule_from_xyz; from arc.molecule.resonance import generate_resonance_structures_safely; from py_rdl.wrapper import DataInternal; from lpsolve55 import lpsolve'; then
    exit 0
fi
work=$(mktemp -d "$prefix/share/.arc-build-XXXXXXXX")
trap 'rm -rf "$work"' EXIT

# Export clean, pinned sources. Never build in or switch an existing checkout.
export_source() {
    local name=$1 url=$2 revision=$3
    local repo="$cache/$name"
    if [[ ! -d "$repo" ]]; then
        git init --bare "$repo"
    fi
    if ! git -C "$repo" cat-file -e "$revision^{commit}" 2>/dev/null; then
        git -C "$repo" fetch --depth=1 "$url" "$revision"
    fi
    mkdir "$work/$name"
    git -C "$repo" archive "$revision" | tar -x -C "$work/$name"
}

export_source RingDecomposerLib https://github.com/DanaResearchGroup/RingDecomposerLib.git "$rdl_rev"
rdl="$work/RingDecomposerLib"
cmake -S "$rdl" -B "$rdl/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_POSITION_INDEPENDENT_CODE=ON
cmake --build "$rdl/build" --target RingDecomposerLibStatic --parallel 4
uv pip install --python "$python" --no-build-isolation --no-deps "$rdl/src/python"

# ARC's Clar resonance search imports both the solver and its Python bindings.
export_source lp_solve_python_3x https://github.com/chandu-atina/lp_solve_python_3x.git "$lp_rev"
lp_sha=6d4abff5cc6aaa933ae8e6c17a226df0fc0b671c438f69715d41d09fe81f902f
archive=lp_solve_5.5.2.11_source.tar.gz
if [[ ! -f "$cache/$archive" ]]; then
    curl --fail --location --retry 2 "https://downloads.sourceforge.net/project/lpsolve/lpsolve/5.5.2.11/$archive" -o "$work/$archive"
    echo "$lp_sha  $work/$archive" | sha256sum -c
    cp "$work/$archive" "$cache/$archive"
fi
echo "$lp_sha  $cache/$archive" | sha256sum -c
tar -xf "$cache/$archive" -C "$work"
# GCC 14+ rejects the implicit-int main in both upstream configure probes.
# A failed isnan probe makes lp_solve redefine isnan before including math.h.
sed -i "s/echo 'main()/echo 'int main(void)/g; s/^c=cc$/c='cc -std=gnu17'/" "$work/lp_solve_5.5/lpsolve55/ccc"
(cd "$work/lp_solve_5.5/lpsolve55" && sh ccc)
install -m 755 "$work"/lp_solve_5.5/lpsolve55/bin/*/liblpsolve55.so "$prefix/lib/"
mkdir "$work/include"
ln -s "$work/lp_solve_5.5" "$work/include/lpsolve"
CFLAGS="${CFLAGS:-} -std=gnu17" C_INCLUDE_PATH="$work/include" LIBRARY_PATH="$prefix/lib" LDFLAGS="-Wl,-rpath,$prefix/lib" \
    uv pip install --python "$python" --no-build-isolation --no-deps "$work/lp_solve_python_3x/extra/Python"

if [[ ! -f "$dest/ARC_REVISION" ]]; then
    export_source ARC https://github.com/ReactionMechanismGenerator/ARC.git "$arc_rev"
    arc="$work/ARC"
    (cd "$arc" && "$python" setup.py build_ext main --inplace -j 4)

    # Full ARC eagerly imports its scheduler and job adapters. Install the molecular
    # package with its own runtime data and defer the two helpers' type annotations.
    runtime="$work/runtime"
    mkdir -p "$runtime/arc/species" "$runtime/data"
    # Import RDKit before Open Babel to match the registry's native library load order.
    echo 'from rdkit import Chem' > "$runtime/arc/__init__.py"
    touch "$runtime/arc/species/__init__.py"
    cp -r "$arc/arc/molecule" "$arc/arc/settings" "$runtime/arc/"
    cp "$arc/arc/"{common.py,constants*.so,exceptions.py,imports.py} "$runtime/arc/"
    cp "$arc/arc/species/"{converter.py,perceive.py,vectors.py,xyz_to_smiles.py,zmat.py,_zmat_kernels.py} "$runtime/arc/species/"
    cp "$arc/data/elements.yml" "$runtime/data/"
    sed -i '/^import ast$/i from __future__ import annotations' "$runtime/arc/common.py"
    sed -i '/^import math$/i from __future__ import annotations' "$runtime/arc/species/zmat.py"
    cp "$arc/LICENSE" "$runtime/ARC-LICENSE"
    printf '%s\n' "$arc_rev" > "$runtime/ARC_REVISION"
    PYTHONPATH="$runtime" "$python" -c 'from arc.species.converter import str_to_xyz; from arc.species.perceive import perceive_molecule_from_xyz; from arc.molecule.resonance import generate_resonance_structures_safely; from lpsolve55 import lpsolve'
    mv -T "$runtime" "$dest"
fi
printf '%s\n' "$dest" > "$site/molgr_benchmark_arc.pth"
