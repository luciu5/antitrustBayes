#!/usr/bin/env bash
set -euo pipefail
printf '## Verified dependency sources\n' >> "${GITHUB_STEP_SUMMARY}"
printf -- '- antitrustBayes: `%s`\n' "$(git rev-parse HEAD)" >> "${GITHUB_STEP_SUMMARY}"
printf -- '- release_pin_build: `%s`\n' "$RELEASE_PIN_BUILD" >> "${GITHUB_STEP_SUMMARY}"
printf 'release_pin_build=%s\nantitrustBayes_resolved_sha=%s\n' \
  "$RELEASE_PIN_BUILD" "$(git rev-parse HEAD)" >> "$RUNNER_TEMP/dependency-shas.txt"
for dependency in antitrust coordination trade; do
  if [[ "${dependency}" == antitrust ]]; then
    repository="${ANTITRUST_REPO}"
    requested_ref="${ANTITRUST_SELECTED_REF}"
  elif [[ "${dependency}" == coordination ]]; then
    repository="${COORDINATION_REPO}"
    requested_ref="${COORDINATION_SELECTED_REF}"
  else
    repository="${TRADE_REPO}"
    requested_ref="${TRADE_SELECTED_REF}"
  fi
  if [[ "$RELEASE_PIN_BUILD" == true ]]; then
    expected_sha="${requested_ref,,}"
  else
    expected_sha="$(git ls-remote "https://github.com/${repository}.git" "$requested_ref" | awk 'NR == 1 { print $1 }')"
    if [[ -z "$expected_sha" && "$requested_ref" != refs/* ]]; then
      expected_sha="$(git ls-remote "https://github.com/${repository}.git" "refs/heads/${requested_ref}" | awk 'NR == 1 { print $1 }')"
    fi
    if [[ -z "$expected_sha" && "$requested_ref" =~ ^[0-9a-fA-F]{40}$ ]]; then
      expected_sha="$requested_ref"
    fi
  fi
  if [[ ! "$expected_sha" =~ ^[0-9a-fA-F]{40}$ ]]; then
    echo "Could not resolve ${dependency} ref '$requested_ref' to a commit SHA" >&2
    exit 1
  fi
  checkout_dir="$(mktemp -d "$RUNNER_TEMP/dependency-${dependency}.XXXXXX")"
  git -C "${checkout_dir}" init --quiet
  git -C "${checkout_dir}" fetch --depth 1 "https://github.com/${repository}.git" "${expected_sha}"
  git -C "${checkout_dir}" checkout --detach FETCH_HEAD
  test "$(git -C "${checkout_dir}" rev-parse HEAD)" = "${expected_sha}"
  R CMD INSTALL --no-multiarch "${checkout_dir}"
  printf '%s_dir=%s\n%s_sha=%s\n' \
    "$dependency" "$checkout_dir" "$dependency" "$expected_sha" >> "$GITHUB_OUTPUT"
  printf -- '- %s: requested `%s`, resolved `%s`\n' "${dependency}" "$requested_ref" "${expected_sha}" >> "${GITHUB_STEP_SUMMARY}"
  printf '%s_requested_ref=%s\n%s_resolved_sha=%s\n' \
    "$dependency" "$requested_ref" "$dependency" "$expected_sha" >> "$RUNNER_TEMP/dependency-shas.txt"
done
