#!/usr/bin/env bash
# tier0 FASTQ -> VCF on Apple Silicon, one arm per call, then every stage
# artifact digested and compared with the sarek tier0 golden manifest
# (reference/tier0-wes-20261008-r1.digest.tsv, made on the Spark with
# `nomics dev digest`), so no golden files are needed on the Mac.
#
#   scripts/mac_tier0.sh cpu|metal [output-dir]
#
# SAVE_OUTPUT_AS_BAM=false runs as default sarek (md.cram/recal.cram under
# <out>/preprocessing) and gates both CRAMs with scripts/cram_gate.sh against
# sarek's own (scripts/cram_reference.sh, ~/omics/ref-cram/tier0); the
# digest then has no md/recal BAM entries. RUN_EXTRA adds `nomics run`
# flags (e.g. --spill-prep for the whole-genome streaming path).
#
# Builds into ~/omics/build/<arm> (CPU: default features; Metal: --features
# metal, with seeding, fused extension and mate rescue). Both arms default to
# the original BWA SA for this small input; NOMICS_DENSE_SA_INTERVAL=4 selects
# the dense cache. Set NOMICS_TIMING=1 only for diagnostic counters. Inputs
# mirror the Spark layout under ~/omics (docs/strategy/metal-sprint.md, A8).
set -euo pipefail
exec "$(dirname "$0")/mac_germline.sh" tier0 "$@"
