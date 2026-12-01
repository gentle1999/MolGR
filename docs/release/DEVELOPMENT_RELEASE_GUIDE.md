# Publish to PyPI

Create a stable tag of the form `vX.Y.Z` and use it to create a GitHub Release. Select `main` as the target, clear the prerelease checkbox, and click **Publish release**. Once checks pass, the workflow uploads the wheels and source distribution to PyPI and attaches them to the release.

After the package is published to PyPI, the release workflow archives the bilingual documentation from the same tag. [Documentation versions](../development/DEVELOPMENT.md#publish-the-documentation)

## Check wheels before release

Run **Build, Test, and Deploy** manually in GitHub Actions. Select `build_release_wheels` and leave `release_tag` empty. The workflow builds and tests the release wheel matrix. Download the wheels from the run’s Artifacts section for inspection.

## Resume an interrupted stable release

If a stable GitHub Release has been published but the build or upload was interrupted, run the same workflow manually from `main` and set `release_tag` to the existing tag. The workflow verifies that the tagged commit is reachable from `main` and that the published release is stable and targets `main`. It then rebuilds and publishes from that tagged commit.

See the [GitHub workflow](../../.github/workflows/ci.yaml) for the platform matrix and publication conditions.
