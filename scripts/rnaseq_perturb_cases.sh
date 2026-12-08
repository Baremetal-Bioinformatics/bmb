#!/usr/bin/env bash
# Make nf-core/rnaseq 3.27.0 test cases beyond the tier0 golden: altered inputs, each run through the
# reference pipeline. Every case changes what the fitted and order-dependent stages see (Salmon
# VBEM, the dupRadar GLM, tximport sums, RSeQC histograms, STAR junction sets), so a port fitted
# to the one golden does not pass them by construction (except trunc75, below). The gate is scripts/rnaseq_perturb_gate.sh.
#
#   scripts/rnaseq_perturb_cases.sh [OUT_DIR]          (on the Spark, under the resource lock)
#   default OUT_DIR=~/omics/runs/rnaseq-perturb
#
# Cases (OUT_DIR/cases.tsv: name, sample, fastq_1, fastq_2, strandedness):
#   same     tier0 unaltered: this environment must reproduce the existing t1 golden, or nothing
#            below means anything
#   odd      the odd-numbered read pairs of tier0
#   rev      tier0 with strandedness forced to `reverse` (auto infers unstranded on this library)
#   trunc75  meant as tier0 with both mates cut to 75 bases; every tier0 read is already 75 bases,
#            so the decompressed FASTQs equal tier0's. Kept as a tier0 repeat (a second and third
#            single-thread reference run), not an altered input
#   na11832  ERR188217 500k pairs (NA11832, another individual) alone
# Each case runs nf-core/rnaseq twice with STAR and StringTie on one thread (t1a, t1b: the
# golden and its repeat, the same configuration as rnaseq-tier0/t1) and once at default threads
# (d1, to show which files depend on STAR's thread count). Configuration matches rnaseq-tier0:
# -profile arm64, --aligner star_salmon, gencode, skip_bbsplit, docker as uid 1000.
set -uo pipefail
O=${1:-$HOME/omics/runs/rnaseq-perturb}
D=$HOME/omics/data/rnaseq_tier0
UR=${UR:-$HOME/omics/data/rnaseq}
NXF=${NXF:-$HOME/.local/bin/nextflow}
# The goldens' .nextflow.log records "OpenJDK 64-Bit Server VM 17.0.20.1+1" (Temurin, unpacked in
# ~/.local/opt/jdk17); the system java is 1.8, which Nextflow 26 refuses.
export JAVA_HOME=${JAVA_HOME:-$HOME/.local/opt/jdk17}
mkdir -p "$O"; cd "$O" || exit 2
{ echo "nextflow: $("$NXF" -version 2>&1 | grep -m1 -o 'version [0-9.]*')"; "$JAVA_HOME/bin/java" -version 2>&1 | head -1; } > environment.txt

cat > rnaseq-params.config <<'EOF'
params { gencode = true; skip_bbsplit = true }
EOF
cat > spark.config <<'EOF'
docker.enabled = true
docker.runOptions = "-u 1000:1000"
process {
  resourceLimits = [cpus: 20, memory: 100.GB, time: 4.h]
}
EOF
cat > t1.config <<'EOF'
process {
  withName: ".*:STAR_ALIGN" {
    cpus = 1
  }
  withName: ".*:STRINGTIE_STRINGTIE" {
    cpus = 1
  }
}
EOF

# The altered inputs. Plain awk on the host; gzip output (nf-core reads it with zcat).
mk() { [ -s "$2" ] || { zcat "$1" | awk "$3" | gzip -c > "$2.tmp" && mv "$2.tmp" "$2"; }; }
mkdir -p fq
for m in 1 2; do
  mk "$D/tier0_$m.fastq.gz" "fq/odd_$m.fastq.gz" '{r = int((NR - 1) / 4); if (r % 2 == 0) print}'
  mk "$D/tier0_$m.fastq.gz" "fq/trunc75_$m.fastq.gz" '{if (NR % 4 == 2 || NR % 4 == 0) print substr($0, 1, 75); else print}'
done

: > cases.tsv
printf 'same\tTIER0\t%s\t%s\tauto\n' "$D/tier0_1.fastq.gz" "$D/tier0_2.fastq.gz" >> cases.tsv
printf 'odd\tTIER0\t%s\t%s\tauto\n' "$O/fq/odd_1.fastq.gz" "$O/fq/odd_2.fastq.gz" >> cases.tsv
printf 'rev\tTIER0\t%s\t%s\treverse\n' "$D/tier0_1.fastq.gz" "$D/tier0_2.fastq.gz" >> cases.tsv
printf 'trunc75\tTIER0\t%s\t%s\tauto\n' "$O/fq/trunc75_1.fastq.gz" "$O/fq/trunc75_2.fastq.gz" >> cases.tsv
printf 'na11832\tNA11832\t%s\t%s\tauto\n' "$D/err188217_500k_1.fastq.gz" "$D/err188217_500k_2.fastq.gz" >> cases.tsv

fail=0
nfcore() {  # nfcore CASE RUN EXTRA_CONFIG...
  local c=$1 r=$2; shift 2
  local d=$O/$c/$r
  if [ -f "$d/DONE" ]; then echo "$c/$r: done already"; return; fi
  rm -rf "$d"; mkdir -p "$d"
  ( cd "$d" && "$NXF" run nf-core/rnaseq -r 3.27.0 -profile arm64 --input ../samplesheet.csv --outdir results \
      --fasta "$UR/reference/chr20_22.fa" --gtf "$UR/reference/chr20_22.gtf" --star_index "$UR/index/star_chr20_22" \
      --aligner star_salmon -c "$O/rnaseq-params.config" -c "$O/spark.config" "$@" -with-trace trace.txt > run.log 2>&1 ) \
    && touch "$d/DONE" && rm -rf "$d/work" && echo "$c/$r: ok" || { echo "$c/$r: nf-core FAILED (see $d/run.log)"; fail=1; }
}
while IFS=$'\t' read -r name sample f1 f2 strand <&3; do
  mkdir -p "$O/$name"
  printf 'sample,fastq_1,fastq_2,strandedness\n%s,%s,%s,%s\n' "$sample" "$f1" "$f2" "$strand" > "$O/$name/samplesheet.csv"
  nfcore "$name" t1a -c "$O/t1.config"
  [ "$name" = same ] && continue
  nfcore "$name" t1b -c "$O/t1.config"
  nfcore "$name" d1
done 3< cases.tsv

# The environment must reproduce the existing golden on the unaltered input.
G=$HOME/omics/runs/rnaseq-tier0/t1/results
if [ -f same/t1a/DONE ]; then
  n=0 bad=0
  while IFS= read -r f; do
    n=$((n + 1))
    # Not compared: reports, plots and logs that carry run times, dates or paths (MultiQC,
    # pipeline_info, HTML, PDF, STAR/Salmon logs, fq_lint, Salmon meta_info), FastQC zips (the
    # duplication-level table differs in the last digit between reference runs), and RSeQC's
    # junction-saturation R script (unseeded random sampling). Picard metrics lose the date line.
    case $f in multiqc/*|pipeline_info/*|*.html|*.pdf|*.log|*Log.out|*Log.progress.out|*Log.final.out|*_fastqc.zip|fq_lint/*|*/aux_info/meta_info.json|*junctionSaturation_plot.r) continue ;; esac
    if [[ $f == *metrics.txt ]]; then
      cmp -s <(grep -v '^# Started on' "$G/$f") <(grep -v '^# Started on' "same/t1a/results/$f") || { bad=$((bad + 1)); echo "same: differs from golden t1: $f"; }
    else
      cmp -s "$G/$f" "same/t1a/results/$f" || { bad=$((bad + 1)); echo "same: differs from golden t1: $f"; }
    fi
  done < <(cd "$G" && find . -type f | sed 's|^\./||' | sort)
  echo "same: $n golden files, $bad differ outside the reports, logs and unstable files listed above (each listed)"
fi
echo "$(wc -l < cases.tsv) cases in $O"
exit $fail
