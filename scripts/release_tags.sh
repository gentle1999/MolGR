# Shared by the release, benchmark attachment and documentation workflows.
# Keep tags canonical so stripping "v" yields the exact PyPI version.
release_tag_pattern='^v(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)(\.post(0|[1-9][0-9]*))?$'

latest_release_tag() {
  jq -r --arg pattern "$release_tag_pattern" '.[].version | select(test($pattern))' |
    sort -V | tail -1
}
