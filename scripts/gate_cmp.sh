# Checked comparison helpers sourced by gate scripts.
# Write each side to a temporary file, verify both producers exited 0 (and
# produced non-empty output when required), then compare. Never compare via
# process substitution, which hides producer crashes as empty == empty.

# Compare two gzip-compressed files by decompressed bytes.
same_gz() {
  [[ -s ${1:-} && -s ${2:-} ]] || return 1
  local d rc=1
  d=$(mktemp -d "${TMPDIR:-/tmp}/gate-cmp.XXXXXX") || return 1
  if gzip -dc "$1" > "$d/a" && gzip -dc "$2" > "$d/b"; then
    cmp -s "$d/a" "$d/b" && rc=0
  fi
  rm -rf "${d:?}"
  return "$rc"
}

# Compare two files after running a command `<cmd...> <file>` on each.
# Requires both commands to exit 0 and produce non-empty output.
same_transformed() {
  local f1=${1:-} f2=${2:-}
  (( $# >= 3 )) || return 1
  shift 2
  [[ -f $f1 && -f $f2 ]] || return 1
  local d rc=1
  d=$(mktemp -d "${TMPDIR:-/tmp}/gate-cmp.XXXXXX") || return 1
  if "$@" "$f1" > "$d/a" && "$@" "$f2" > "$d/b" && [[ -s $d/a && -s $d/b ]]; then
    cmp -s "$d/a" "$d/b" && rc=0
  fi
  rm -rf "${d:?}"
  return "$rc"
}

# Compare two Picard/MarkDuplicates metrics files after dropping lines 2 and 4
# (command line and start timestamp). With --diff, prints diff output on mismatch.
same_md_metrics() {
  local show_diff=0
  if [[ ${1:-} == --diff ]]; then show_diff=1; shift; fi
  local f1=${1:-} f2=${2:-}
  [[ -f $f1 && -f $f2 ]] || return 1
  local d rc=1
  d=$(mktemp -d "${TMPDIR:-/tmp}/gate-cmp.XXXXXX") || return 1
  if sed '2d;4d' "$f1" > "$d/a" && sed '2d;4d' "$f2" > "$d/b" \
     && [[ -s $d/a && -s $d/b ]]; then
    if (( show_diff )); then
      diff "$d/a" "$d/b" && rc=0
    else
      cmp -s "$d/a" "$d/b" && rc=0
    fi
  fi
  rm -rf "${d:?}"
  return "$rc"
}

# Compare the text members (fastqc_data.txt and summary.txt) of two FastQC zip archives.
same_fastqc_zip() {
  local z1=${1:-} z2=${2:-} d rc=1
  [[ -s $z1 && -s $z2 ]] || return 1
  d=$(mktemp -d "${TMPDIR:-/tmp}/gate-cmp.XXXXXX") || return 1
  if unzip -p "$z1" '*/fastqc_data.txt' > "$d/a.data" \
     && unzip -p "$z2" '*/fastqc_data.txt' > "$d/b.data" \
     && unzip -p "$z1" '*/summary.txt' > "$d/a.sum" \
     && unzip -p "$z2" '*/summary.txt' > "$d/b.sum" \
     && [[ -s $d/a.data && -s $d/b.data && -s $d/a.sum && -s $d/b.sum ]] \
     && cmp -s "$d/a.data" "$d/b.data" && cmp -s "$d/a.sum" "$d/b.sum"; then
    rc=0
  fi
  rm -rf "${d:?}"
  return "$rc"
}
