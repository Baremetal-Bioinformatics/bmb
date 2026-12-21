#!/usr/bin/env bash
# Gate `bmb somatic filter-mutect-calls` against GATK 4.6.2.0 FilterMutectCalls on the cases
# made by scripts/somatic_filter_cases.sh (cases.tsv: name, raw calls, contamination table).
# Per case (docs/GATES.md): the filteringStats.tsv by bytes, every VCF record, and the header
# but for the tool's own ##GATKCommandLine line. No reference tool is run here.
#
#   scripts/somatic_filter_gate.sh [CASES_DIR ...]     BMB=path/to/bmb to pick the binary
#   default: ~/omics/runs/somatic/fmc-cases; REF=reference bundle (default ~/omics/ref/GATK.GRCh38)
set -uo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
bin=${BMB:-$REPO/target/release/bmb}
REF=${REF:-$HOME/omics/ref/GATK.GRCh38}/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta
dirs=("$@"); (( ${#dirs[@]} )) || dirs=("$HOME/omics/runs/somatic/fmc-cases")
T=$(mktemp -d "${TMPDIR:-/tmp}/somatic-filter-gate.XXXXXX") || exit 1; trap 'rm -rf "${T:?}"' EXIT
pass=0 fail=0
for D in "${dirs[@]}"; do
  [[ -f $D/cases.tsv ]] || { echo "no $D/cases.tsv"; fail=$((fail + 1)); continue; }
  while IFS=$'\t' read -r name variant contam; do
    g=$D/$name.filtered.vcf.gz; o=$T/$name.vcf.gz
    if ! "$bin" somatic filter-mutect-calls --variant "$D/$variant.vcf.gz" --stats "$D/$variant.vcf.gz.stats" --reference "$REF" \
         --orientation-bias-artifact-priors "$D/priors.tar.gz" --tumor-segmentation "$D/seg.table" \
         --contamination-table "$D/$contam" --output "$o" 2> "$T/log"; then
      fail=$((fail + 1)); echo "FAIL $name  (the port failed: $(tail -n 1 "$T/log"))"; continue
    fi
    problems=()
    n=0; ours=0; same=0; npass=0
    if [[ ! -s $g || ! -s $o ]] || ! gzip -dc "$g" > "$T/g.vcf" || ! gzip -dc "$o" > "$T/o.vcf" || [[ ! -s $T/g.vcf || ! -s $T/o.vcf ]]; then
      problems+=("missing/corrupt VCF")
    else
      if ! awk '!/^#/' "$T/g.vcf" > "$T/g.recs" || ! awk '!/^#/' "$T/o.vcf" > "$T/o.recs"; then
        problems+=("record extraction failed")
      else
        n=$(wc -l < "$T/g.recs" | tr -d ' ')
        ours=$(wc -l < "$T/o.recs" | tr -d ' ')
        if cmp -s "$T/g.recs" "$T/o.recs"; then
          same=$n
        else
          same=$(paste -d '\n' "$T/g.recs" "$T/o.recs" | awk 'NR%2{a=$0; next} a==$0{s++} END{print s+0}')
          problems+=("records $same of $n identical, ours has $ours")
        fi
        npass=$(awk -F'\t' '$7=="PASS"' "$T/o.recs" | wc -l | tr -d ' ')
      fi
      if ! awk '/^#/ && !/^##GATKCommandLine=<ID=FilterMutectCalls/' "$T/g.vcf" > "$T/g.hdr" \
         || ! awk '/^#/ && !/^##GATKCommandLine=<ID=FilterMutectCalls/' "$T/o.vcf" > "$T/o.hdr" \
         || [[ ! -s $T/g.hdr || ! -s $T/o.hdr ]]; then
        problems+=("header extraction failed")
      elif ! cmp -s "$T/g.hdr" "$T/o.hdr"; then
        problems+=("header differs")
      fi
    fi
    cmp -s "$g.filteringStats.tsv" "$o.filteringStats.tsv" || problems+=("filteringStats.tsv differs")
    if (( ${#problems[@]} )); then fail=$((fail + 1)); echo "FAIL $name  (${problems[*]})"
    else pass=$((pass + 1)); echo "PASS $name  ($n records, $npass PASS; stats and header identical)"; fi
  done < "$D/cases.tsv"
done
echo "somatic filter gate: $pass pass, $fail fail"
(( fail == 0 && pass > 0 ))
