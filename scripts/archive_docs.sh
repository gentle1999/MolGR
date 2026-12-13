#!/usr/bin/env bash
set -euo pipefail

version=${1:?expected dev or a stable vX.Y.Z tag}
export MOLGR_DOCS_COMMIT
MOLGR_DOCS_COMMIT=$(git rev-parse HEAD)
catalog=$(mike list --json)
if [[ "$version" == dev ]]; then
  mike deploy --title 'dev (main)' --prop-set-string "commit=$MOLGR_DOCS_COMMIT" dev
else
  [[ "$version" =~ ^v[0-9]+\.[0-9]+\.[0-9]+$ ]]
  [[ "$(git rev-parse "refs/tags/$version^{commit}")" == "$MOLGR_DOCS_COMMIT" ]]
  if jq -e --arg v "$version" 'any(.[]; .version == $v)' <<< "$catalog" > /dev/null; then
    # A retry may publish the archive again, but must preserve the original snapshot.
    jq -e --arg v "$version" --arg sha "$MOLGR_DOCS_COMMIT" \
      'any(.[]; .version == $v and .properties.commit == $sha)' <<< "$catalog" > /dev/null
  else
    mike deploy --title "$version" --prop-set-string "commit=$MOLGR_DOCS_COMMIT" "$version"
  fi
fi

latest=$(mike list --json | jq -r '.[].version | select(test("^v[0-9]+\\.[0-9]+\\.[0-9]+$"))' | sort -V | tail -1)
if [[ -n "$latest" ]]; then
  mike alias --update-aliases --alias-type redirect "$latest" latest
  mike set-default latest
else
  mike set-default dev
fi
