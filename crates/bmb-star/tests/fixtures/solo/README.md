# Two-lane 10x v3 oracle

`oracle.bam` and all ten `Solo.out` files come from STAR 2.7.11b on the
eight synthetic reads and GTF in `tests/end_to_end/solo.rs`. The chromosomes
are the deterministic sequences from `build_mini_star_index`. The index was
generated from their FASTA with `--genomeChrBinNbits 10 --genomeSAindexNbases 3
--sjdbGTFfile annot.gtf --sjdbOverhang 40`.

The mapping command used the unmodified 2.7.11b source compiled on arm64
macOS with GCC 16 and `-ftrivial-auto-var-init=zero`. The bundled x86 macOS
executable exited trying to read `/geneInfo.tab` on this fixture.

```sh
STAR --genomeDir index \
  --readFilesIn L0R2.fq,L1R2.fq L0R1.fq,L1R1.fq \
  --soloCBwhitelist wl --soloType CB_UMI_Simple --soloFeatures Gene --soloUMIlen 12 \
  --sjdbGTFfile annot.gtf --soloCellFilter CellRanger2.2 1000 0.99 10 \
  --twopassMode Basic --limitSjdbInsertNsj 100 --runThreadN 1 \
  --outSAMtype BAM SortedByCoordinate --outSAMunmapped Within \
  --outSAMattributes NH HI AS nM CR CY UR UY GX GN gx gn CB UB \
  --outFileNamePrefix native.
```

The test consumes the saved BAM only through the BAM counter. It compares
both that result and the independent two-pass FASTQ stream with STAR's ten
output files, byte for byte.
