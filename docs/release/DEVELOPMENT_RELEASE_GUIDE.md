# Publish to PyPI

Create a stable tag `vX.Y.Z` from `main`. For documentation or metadata revisions, use `vX.Y.Z.postN`, for example `v0.1.12.post1`. Create a GitHub Release from the tag, clear the pre-release option and select **Publish release**.

After checks pass, the workflow uploads wheels and the source archive to PyPI, attaches them to the release and [archives both documentation languages](../development/DEVELOPMENT.md#publish-the-documentation) from the same tag. Benchmark records retain the version actually tested.

## Check wheels before release

Run **Build, Test, and Deploy** manually with `build_release_wheels` checked and `release_tag` empty. Download the tested wheels from **Artifacts**.

## Resume an interrupted stable release

Run the same workflow from `main` with `release_tag` set to the published stable tag. It verifies that the commit belongs to `main` history and the published stable release targets `main`, then rebuilds and publishes from the tag.

See the [GitHub workflow](../../.github/workflows/ci.yaml) for the platform matrix and publication conditions.

## Benchmark archives

[MolGR v0.1.12](https://github.com/gentle1999/MolGR/releases/tag/v0.1.12) includes the [seven-dataset archive](https://github.com/gentle1999/MolGR/releases/download/v0.1.12/molgr-benchmark-f7f8aa007957bd467218062aad5455ae93db9be3.zip). The ZIP filename identifies the tested release commit. `deployment/project/` contains the benchmark scripts and lockfile used for the run.

Run the [archive script](../../scripts/archive_benchmark.py) from the repository root with Python ≥3.10. Keep the server’s `deployment/`, `results/`, audit tables, figures and workbooks under `run`. Point `case-stores/` to the six original input databases. The script checks the documented values, extracts and recomputes the results, then writes the verified ZIP and SHA-256 sidecar to `.local/exports/`.

```bash
run=.local/reports/unified-20261213
python3 scripts/archive_benchmark.py --run "$run" --cases "$run/case-stores"
```

### Queue a new archive for a future release

[Verify the new archive](../../benchmarks/dataset_xyz_benchmark/README.md) and set `tested_tag` to the tag of the tested release.

```bash
commit=$(git rev-parse "${tested_tag:?}^{}")
out=.local/exports
asset="molgr-benchmark-$commit.zip"
(cd "$out" && sha256sum -c "$asset.sha256") &&
  gh release create benchmark-next --draft --title "Frozen benchmark" --notes "$commit" \
    "$out/$asset" "$out/$asset.sha256"
```

The stable release workflow verifies and uploads both attachments, then renames the staging draft.
