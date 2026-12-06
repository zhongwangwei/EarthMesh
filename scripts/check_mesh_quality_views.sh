#!/usr/bin/env bash
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
cd "$ROOT"

CARGO=${CARGO:-cargo}
CLI_FEATURES=${CLI_FEATURES---features static-netcdf}
trimmed=${CLI_FEATURES#"${CLI_FEATURES%%[![:space:]]*}"}
FEATURE_ARGS=()
if [ -n "$trimmed" ]; then
  case "$trimmed" in
    -*) read -r -a FEATURE_ARGS <<< "$trimmed" ;;
    *) FEATURE_ARGS=(--features "$trimmed") ;;
  esac
fi
if [ "${#FEATURE_ARGS[@]}" -gt 0 ]; then
  exec "$CARGO" test --manifest-path rust/earthmesh_cli/Cargo.toml "${FEATURE_ARGS[@]}" --test mesh_quality_views -- --nocapture
fi
exec "$CARGO" test --manifest-path rust/earthmesh_cli/Cargo.toml --test mesh_quality_views -- --nocapture
