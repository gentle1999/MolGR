#!/usr/bin/env bash
set -euo pipefail

export VIRTUAL_ENV="${RUNNER_TEMP:?}/molgr-docs"
uv venv --python 3.11 --allow-existing "$VIRTUAL_ENV"
export PATH="$VIRTUAL_ENV/bin:$PATH"

# Keep the versions and hashes from this checkout without using its mirror URLs.
uv export --offline --locked --only-group docs --python "$VIRTUAL_ENV/bin/python" --no-header |
  uv pip sync --python "$VIRTUAL_ENV/bin/python" --default-index https://pypi.org/simple --require-hashes -
exec "$@"
