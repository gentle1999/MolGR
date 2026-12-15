#!/usr/bin/env bash
# Run in the stable release job with GH_TOKEN and GH_REPO set.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/release_tags.sh"
release_tag=${1:?expected a stable release tag}
[[ $release_tag =~ $release_tag_pattern ]]
stage=benchmark-next
# Listing drafts also distinguishes an empty queue from a failed GitHub request.
stage_id=$(gh api --paginate "repos/{owner}/{repo}/releases?per_page=100" \
  --jq '.[] | select(.draft and .tag_name == "benchmark-next") | .id')
if [[ -z $stage_id ]]; then
  echo "No frozen benchmark is queued."
  exit 0
fi

stage_time=$(gh api "repos/{owner}/{repo}/releases/$stage_id" --jq .created_at)
release_time=$(gh release view "$release_tag" --json publishedAt --jq .publishedAt)
if [[ $release_time < $stage_time ]]; then
  echo "The queued benchmark was staged after this release."
  exit 0
fi

scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
gh release download "$stage" --dir "$scratch"
cd "$scratch"
shopt -s nullglob
archives=(molgr-benchmark-*.zip)
[[ ${#archives[@]} -eq 1 ]]
archive=${archives[0]}
[[ $archive =~ ^molgr-benchmark-[0-9a-f]{40}\.zip$ ]]
# Compare against a locally generated line, including its filename.
sha256sum "$archive" | diff - "$archive.sha256"
gh release upload "$release_tag" "$archive" "$archive.sha256" --clobber
# Preserve the private draft and retire its queue name after both uploads succeed.
gh api --method PATCH "repos/{owner}/{repo}/releases/$stage_id" \
  -f tag_name="benchmark-attached-${release_tag}" --silent
