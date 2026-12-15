#!/usr/bin/env bash
# Test the files a user downloads, independent of the build tree.
set -euo pipefail
archive=${1:?expected a bmb-*.tar.gz archive}
checker="$(cd "$(dirname "$0")" && pwd)/check_evidence.py"
download="$(cd "$(dirname "$archive")" && pwd)"
file=$(basename "$archive")
name=${file%.tar.gz}
cd "$download"
# Require exactly the intended filename as well as a matching digest.
actual=$(shasum -a 256 "$file")
if [[ "$actual" != "$(cat "$file.sha256")" ]]; then
  echo "SHA-256 mismatch for $file" >&2
  exit 1
fi
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
tar -xzf "$file" -C "$work"
cd "$work"
"./$name/bmb" doctor --no-bench
"./$name/bmb" bench --tier quick --out evidence.json
python3 "$checker" evidence.json
