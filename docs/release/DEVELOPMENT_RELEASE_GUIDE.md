# Publish to PyPI

Create a stable tag of the form `vX.Y.Z` and use it to create a GitHub Release. Select `main` as the target, clear the prerelease checkbox, and click **Publish release**. Once checks pass, the workflow uploads the wheels and source distribution to PyPI and attaches them to the release.

After the package is published to PyPI, the release workflow archives the bilingual documentation from the same tag. [Documentation versions](../development/DEVELOPMENT.md#publish-the-documentation)

## Check wheels before release

Run **Build, Test, and Deploy** manually in GitHub Actions. Select `build_release_wheels` and leave `release_tag` empty. The workflow builds and tests the release wheel matrix. Download the wheels from the run’s Artifacts section for inspection.

## Resume an interrupted stable release

If a stable GitHub Release has been published but the build or upload was interrupted, run the same workflow manually from `main` and set `release_tag` to the existing tag. The workflow verifies that the tagged commit is reachable from `main` and that the published release is stable and targets `main`. It then rebuilds and publishes from that tagged commit.

See the [GitHub workflow](../../.github/workflows/ci.yaml) for the platform matrix and publication conditions.

## Queue a benchmark for the next stable release

For the five-dataset Top-k comparison, stage the verified ZIP and its SHA-256 sidecar. The full commit in the filename identifies the measured revision.

```bash
commit=be425cfcfbce2bdcbeaf37411b920316a19d53e3
out=.local/exports
(cd "$out" && sha256sum -c "molgr-benchmark-$commit.zip.sha256")
gh release create benchmark-next --draft --title "Frozen benchmark" --notes "$commit" \
  "$out/molgr-benchmark-$commit.zip" "$out/molgr-benchmark-$commit.zip.sha256"
```

The next stable release job verifies and uploads both files, then renames the staging draft. The draft keeps the files accessible to repository writers until publication.

For the earlier seven-method single-graph format, set `commit`, `cases` and `results` to that run’s revision and directories, then use its exporter.

```bash
python -m benchmarks.dataset_xyz_benchmark.freeze --commit "$commit" --out "$out" \
  --dataset geom-qm9 "$cases/qm9.sqlite" "$results/geom-qm9" \
  --dataset geom-drugs "$cases/drugs.sqlite" "$results/geom-drugs" \
  --dataset borylxat "$cases/borylxat.sqlite" "$results/borylxat" \
  --dataset tmqmg-corrected "$cases/tmqmg.sqlite" "$results/tmqmg-corrected" \
  --dataset bde "$cases/bde.sqlite" "$results/bde"
```
