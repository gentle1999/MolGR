# Build and test

## Build prerequisites

A source build requires uv, CMake 3.15 or later, a C++17 compiler, and development headers for the selected Python interpreter. The build reads the Open Babel headers and libraries from the installed Python package. See the [platform-specific build dependencies](../../pyproject.toml).

From the repository root, install development dependencies, build the editable extension and verify the import.

```bash
uv sync --dev --no-install-project
uv pip install -e . --no-build-isolation
uv run --no-sync python -c "import molgr._core"
```

Repeat the second command after editing C++ or pybind11 code. Run `make stubs` when binding signatures change.

## Run tests

PRs test Python 3.8–3.14 on Linux, macOS and Windows (21 combinations). Routine checks cover both backends, the public evaluator, representative SMILES and every listed metal recovery mechanism. GitHub Actions reports test counts, skips, failures and times per module, including fixture setup and teardown.

Use the commands below for routine checks. Run `uv run --no-sync python -m pytest` for all fixtures, legacy Python evaluator regressions, stress tests and coverage.

```bash
uv run ruff check src
uv run ruff format --check src
uv run --no-sync python -m pytest --no-cov -m "not exhaustive and not stress"
```

For changes to candidate generation, scoring, or parallel execution, see [backend validation](backend-validation.md).

## Build and preview the documentation site

Preview both languages from the repository root in isolated Python 3.11 with locked dependencies and existing figures.

```bash
uv run --isolated --locked --only-group docs --python 3.11 mkdocs serve
```

Open the address printed in the terminal. Add English pages to `nav` in [mkdocs.yml](../../mkdocs.yml) and name translations `basename.zh-CN.md` in the same directory. Before submitting, run `uv run --isolated --locked --only-group docs --python 3.11 mkdocs build --strict`.

## Publish the documentation

PRs targeting `main` or `develop` build both languages in strict mode. The header menus switch version and language.

| Path | Contents | Updated when |
| --- | --- | --- |
| `baseline/` | Earliest site snapshot, from the commit that introduced these bilingual docs on `main` | Archived once |
| `dev/` | Development documentation from `main` | Documentation or build inputs change on `main` |
| `vX.Y.Z/` | English and Chinese documentation for a stable release | First archived after publication on PyPI |
| `latest/` | Redirect to the highest archived stable version | Tracks that version |

**Baseline** always builds from the original merge commit. The menu shows its short ID. `properties.commit` in `versions.json` stores the full SHA. For stable releases, this field identifies the tagged software commit. When documentation is updated separately, `properties.docs_commit` identifies its source commit.

The root opens `dev/` until the first stable snapshot, then `latest/`. Cite `baseline/docs/reference/api.html` for the baseline API or replace `baseline` with the full release tag. Source links point to the build commit. [Earlier tags](https://github.com/gentle1999/MolGR/tags)

For initial deployment, select **GitHub Actions** under **Settings → Pages → Build and deployment → Source**. Allow `main` and stable tags if `github-pages` restricts deployments.

To retry, choose `main` under **Actions → Documentation → Run workflow**. Leave `release_tag` empty for development docs or supply a published stable tag to restore that version. Retries reuse archived snapshots. [Workflow](../../.github/workflows/docs.yml)
