//! End-to-end synthetic STAR 2.7.11b index + alignment integration tests.
//!
//! Builds a valid miniature STAR 2.7.11b index (with `genomeParameters.txt`, `chr*.txt`,
//! `Genome`, `SA`, `SAindex`, `sjdbInfo.txt`), tests GTF table generation, seeding,
//! windowing, stitching (exact, mismatch, deletion, insertion, annotated & novel GT/AG
//! splice junctions, paired-end + and - strands, multimappers, filters), `SJ.out.tab`,
//! `Log.final.out`, and BAM round-trip decoding via `bmb_io::bam::RecordSet`.

use std::fs::{self, File};
use std::io::Write;
use std::num::NonZeroUsize;
use std::path::Path;

use bmb_io::bam::{RecordSet, RecordView, aux_value_len};

use bmb_star::fastq::{
    DiskFastxSource, InMemoryEncodedSource, InMemoryReadPairSource, RawReadPair, ReadBatchSource,
};
use bmb_star::gtf::{parse_gtf, write_gtf_tables};
use bmb_star::index::StarIndex;
use bmb_star::packed_array::PackedArray;
use bmb_star::params::{QuantTrSamOutput, StarParams, TwoPassMode};
use bmb_star::runner::{
    MappingOptions, run_alignment, run_alignment_with_options, run_single_pass, run_star_to_disk,
    run_star_to_disk_with_options,
};
use bmb_star::seed::{
    CpuSeedBatcher, EncodedRead, SeedResult, WaveReadBatch, WaveSeedBatcher, WaveSeedWorkspace, compare_seq_to_genome,
    mmp_search_single, seed_read,
};
use bmb_star::filter::{AlignResult, select_and_filter};
use bmb_star::sink::CollectingAlignSink;
use bmb_star::sjdb_insert::{SjdbLoci, sjdb_insert_loci};
use bmb_star::stitch::{StitchResult, stitch_all_windows, stitch_windows_that_matter};
use bmb_star::transcriptome::Mt19937;
use bmb_star::window::WindowWorkspace;

/// CPU seeding with batches spread over several wavefront threads.
struct SeveralWorkers;

impl WaveSeedBatcher for SeveralWorkers {
    fn search_wave(
        &self,
        index: &StarIndex,
        params: &StarParams,
        batch: &WaveReadBatch<'_>,
        queries: &[bmb_gpu::StarSeedQuery],
        hits: &mut [bmb_gpu::StarSeedHit],
    ) -> Result<f32, bmb_gpu::GpuError> {
        CpuSeedBatcher.search_wave(index, params, batch, queries, hits)
    }

    fn workers(&self) -> usize {
        3
    }
}

fn assert_wave_seeds_for_fastq(index: &StarIndex, params: &StarParams) {
    let mut source = DiskFastxSource::new(params.read_files_in.clone()).unwrap();
    let mut reads = Vec::new();
    let mut wave = WaveSeedWorkspace::default();
    let mut cpu = SeedResult::default();
    while source.next_batch(3, params, &mut reads).unwrap() != 0 {
        let (seeds, _) = wave
            .seed_batch(&CpuSeedBatcher, index, params, &reads)
            .unwrap();
        for (read, wave_seed) in reads.iter().zip(seeds) {
            seed_read(index, read, params, &mut cpu);
            assert_eq!(
                *wave_seed,
                cpu,
                "seed state for {:?}",
                String::from_utf8_lossy(&read.name)
            );
        }
        #[cfg(any(feature = "cuda", feature = "metal"))]
        assert_gpu_seeds(index, params, &reads);
    }
}

/// Every GPU hit must equal the CPU's, and so must the seeds built from them.
#[cfg(any(feature = "cuda", feature = "metal"))]
fn assert_gpu_seeds(index: &StarIndex, params: &StarParams, reads: &[EncodedRead]) {
    use bmb_star::seed::{GpuSeedBatcher, VerifyingGpuSeedBatcher, WaveSeedBatcher};

    let gpu = VerifyingGpuSeedBatcher(GpuSeedBatcher::new().unwrap());
    let mut workspace = WaveSeedWorkspace::default();
    // Once wrapping the index per launch and once with it registered.
    for shared in [Vec::new(), gpu.index_buffers(index)] {
        bmb_gpu::with_registered(&shared, || {
            let (seeds, _) = workspace.seed_batch(&gpu, index, params, reads).unwrap();
            for (read, seed) in reads.iter().zip(seeds) {
                let mut cpu = SeedResult::default();
                seed_read(index, read, params, &mut cpu);
                assert_eq!(*seed, cpu, "{:?}", String::from_utf8_lossy(&read.name));
            }
        });
    }
}

/// Random pairs over both strands, with mismatches, N runs, repeats, junction
/// and chromosome ends, so every kernel path runs on the device.
#[cfg(any(feature = "cuda", feature = "metal"))]
#[test]
fn gpu_seeds_match_cpu_on_random_pairs() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_gpu_random_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let (chr1, chr2) = build_mini_star_index(&tmp);
    let mut params = StarParams::rnaseq_preset();
    let index = StarIndex::load(&tmp, &mut params).unwrap();
    let spliced = [&chr1[..200], &chr1[400..]].concat();
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut below = |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 16) as usize % n
    };
    let mut reads = Vec::new();
    for i in 0..4000 {
        let mut mates = [0, 1].map(|_| {
            let from = [&chr1, &chr2, &spliced][below(3)];
            let len = 20 + below(131);
            // Include windows that touch either end of the sequence.
            let start = match below(8) {
                0 => 0,
                1 => from.len() - len,
                _ => below(from.len() - len + 1),
            };
            let mut mate = to_ascii(&from[start..start + len]).into_bytes();
            for _ in 0..below(6) {
                mate[below(len)] = b"ACGTN"[below(5)];
            }
            if below(20) == 0 {
                mate.fill(b"ACGTN"[below(5)]);
            }
            if below(2) == 0 {
                mate = revcomp_ascii(std::str::from_utf8(&mate).unwrap()).into_bytes();
            }
            mate
        });
        let second = std::mem::take(&mut mates[1]);
        let first = std::mem::take(&mut mates[0]);
        let quals = [vec![b'I'; first.len()], vec![b'I'; second.len()]];
        let [q1, q2] = quals;
        reads.push(EncodedRead::encode(
            format!("random_{i}").into_bytes(),
            b'N',
            true,
            first,
            q1,
            (i % 4 != 0).then_some((second, q2)),
            &params,
        ));
    }
    assert_gpu_seeds(&index, &params, &reads);
    // Repeats now exceed the limit, so the overflow flag is compared too.
    params.seed_multimap_nmax = 1;
    assert_gpu_seeds(&index, &params, &reads);
    fs::remove_dir_all(tmp).unwrap();
}

fn assert_wave_disk_outputs_match(cpu_params: &StarParams, tmp: &Path) {
    let mut wave_params = cpu_params.clone();
    wave_params.out_file_name_prefix = tmp.join("WAVE.").to_string_lossy().into_owned();
    let pass1_sj = tmp.join("WAVE.pass1.SJ.out.tab");
    if cpu_params.write_pass1_sj_path.is_some() {
        wave_params.write_pass1_sj_path = Some(pass1_sj.clone());
    }
    wave_params.write_sjdb_dir = None;
    let mut wave_index = StarIndex::load(&cpu_params.genome_dir, &mut wave_params).unwrap();
    let summary = run_star_to_disk_with_options(
        &mut wave_index,
        &mut wave_params,
        true,
        MappingOptions {
            batch_size: NonZeroUsize::MIN,
            wavefront: Some(&CpuSeedBatcher),
        },
    )
    .unwrap();
    assert!(summary.final_pass_timing.wavefront.unwrap().queries > 0);
    if let Some(pass1) = summary.pass1_timing {
        assert!(pass1.wavefront.unwrap().queries > 0);
    }
    assert_wave_seeds_for_fastq(&wave_index, &wave_params);

    let mut outputs = vec!["Aligned.out.bam", "SJ.out.tab"];
    if cpu_params.quant_tr_sam {
        outputs.push("Aligned.toTranscriptome.out.bam");
    }
    for output in outputs {
        let cpu = fs::read(format!("{}{output}", cpu_params.out_file_name_prefix)).unwrap();
        let wave = fs::read(format!("{}{output}", wave_params.out_file_name_prefix)).unwrap();
        assert_eq!(wave, cpu, "wavefront output {output}");
    }
    if let Some(cpu_path) = &cpu_params.write_pass1_sj_path {
        assert_eq!(fs::read(pass1_sj).unwrap(), fs::read(cpu_path).unwrap());
    }

    let mut no_genomic_params = wave_params.clone();
    no_genomic_params.out_file_name_prefix = tmp.join("NO_GENOMIC.").to_string_lossy().into_owned();
    no_genomic_params.write_pass1_sj_path = None;
    let mut no_genomic_idx =
        StarIndex::load(&cpu_params.genome_dir, &mut no_genomic_params).unwrap();
    let no_genomic = run_star_to_disk_with_options(
        &mut no_genomic_idx,
        &mut no_genomic_params,
        false,
        MappingOptions {
            batch_size: NonZeroUsize::MIN,
            wavefront: Some(&CpuSeedBatcher),
        },
    )
    .unwrap();
    assert!(!tmp.join("NO_GENOMIC.Aligned.out.bam").exists());
    assert_eq!(summary.junctions, no_genomic.junctions);
    assert_eq!(
        summary.stats.format_log_final(0.0),
        no_genomic.stats.format_log_final(0.0)
    );
    if cpu_params.quant_tr_sam {
        assert_eq!(
            fs::read(tmp.join("NO_GENOMIC.Aligned.toTranscriptome.out.bam")).unwrap(),
            fs::read(tmp.join("WAVE.Aligned.toTranscriptome.out.bam")).unwrap(),
        );
    }
}

/// Build a deterministic synthetic 2-chromosome genome (padded to `2^10 = 1024`-base chr bins)
/// with 1 annotated GT/AG splice junction in SJDB and a real sorted `SA` + `SAindex`.
fn build_mini_star_index(dir: &Path) -> (Vec<u8>, Vec<u8>) {
    fs::create_dir_all(dir).unwrap();

    // Deterministic pseudo-random ACGT sequence for chr1 (len 1000) with two clean GT/AG introns:
    //   Intron 1 (annotated in SJDB): 0-based [200..=399] (len 200): donor G[200..202]=GT, acceptor G[398..400]=AG
    //   Intron 2 (novel, not in SJDB): 0-based [550..=749] (len 200): donor G[550..552]=GT, acceptor G[748..750]=AG
    // And chr2 (len 400) containing a 120-bp exact copy of chr1[20..140] for multimapper testing.
    let g_chr_bin_nbits: u32 = 10;
    let chr_bin_size: usize = 1 << g_chr_bin_nbits; // 1024
    let g_sa_index_nbases: u64 = 5; // 4^5 = 1024 (tiny & fast!)
    let g_strand_bit: u8 = 32;
    let sjdb_overhang: usize = 40;
    let sjdb_length: usize = 2 * sjdb_overhang + 1;

    let mut state: u64 = 0x1234_5678_9ABC_DEF0;
    let mut next_base = || -> u8 {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((state >> 32) & 3) as u8
    };

    let mut chr1 = vec![0u8; 1000];
    for b in &mut chr1 {
        *b = next_base();
    }
    // Place GT/AG for annotated intron [200..=399]
    chr1[200] = 2; // G
    chr1[201] = 3; // T
    chr1[398] = 0; // A
    chr1[399] = 2; // G
    // Break any accidental repeats around intron 1 boundaries
    chr1[199] = 1; // C
    chr1[400] = 3; // T

    // Place GT/AG for novel intron [550..=749]
    chr1[550] = 2; // G
    chr1[551] = 3; // T
    chr1[748] = 0; // A
    chr1[749] = 2; // G
    chr1[549] = 0; // A
    chr1[750] = 1; // C

    let mut chr2 = vec![0u8; 400];
    for b in &mut chr2 {
        *b = next_base();
    }
    // Duplicate chr1[20..140] at chr2[50..170] for multimapping test
    chr2[50..170].copy_from_slice(&chr1[20..140]);

    // Assemble Genome: chr1 padded to 1024 + chr2 padded to 1024 + 1 SJDB entry (81 bytes)
    let chr_starts: [usize; 3] = [0, chr_bin_size, 2 * chr_bin_size];
    let mut genome = vec![5u8; 2 * chr_bin_size + sjdb_length];
    genome[0..chr1.len()].copy_from_slice(&chr1);
    genome[chr_starts[1]..chr_starts[1] + chr2.len()].copy_from_slice(&chr2);

    // SJDB entry 0: intron [200..=399] on chr1 (motif=1 GT/AG, strand=1 '+')
    let sj_d_start = 200 - sjdb_overhang;
    let sj_a_start = 399 + 1;
    let sj_off = chr_starts[2];
    genome[sj_off..sj_off + sjdb_overhang]
        .copy_from_slice(&chr1[sj_d_start..sj_d_start + sjdb_overhang]);
    genome[sj_off + sjdb_overhang..sj_off + 2 * sjdb_overhang]
        .copy_from_slice(&chr1[sj_a_start..sj_a_start + sjdb_overhang]);
    genome[sj_off + 2 * sjdb_overhang] = 5;

    let n_genome = genome.len();

    // Build reverse-complement virtual genome `g_both` of length `2 * n_genome` for SA sorting.
    let mut g_both = vec![5u8; 2 * n_genome + 200];
    g_both[..n_genome].copy_from_slice(&genome);
    for i in 0..n_genome {
        let b = genome[n_genome - 1 - i];
        g_both[n_genome + i] = if b < 4 { 3 - b } else { b };
    }

    // Collect all positions where g_both[p] < 4 and sort suffixes lexicographically.
    let mut suffixes: Vec<usize> = (0..2 * n_genome).filter(|&p| g_both[p] < 4).collect();
    suffixes.sort_by(|&a, &b| {
        let sa = &g_both[a..];
        let sb = &g_both[b..];
        for i in 0..n_genome {
            let ba = sa[i];
            let bb = sb[i];
            if ba != bb {
                return ba.cmp(&bb);
            }
            if ba == 5 {
                break;
            }
        }
        a.cmp(&b)
    });

    let n_sa = suffixes.len() as u64;
    let mut sa = PackedArray::allocate(g_strand_bit as u64 + 1, n_sa).unwrap();
    for (idx, &p) in suffixes.iter().enumerate() {
        let val = if p < n_genome {
            p as u64
        } else {
            ((p - n_genome) as u64) | (1u64 << g_strand_bit)
        };
        sa.set(idx as u64, val);
    }

    // Build SAindex matching `genomeSAindex.cpp`.
    let mut sa_index_start = vec![0u64; g_sa_index_nbases as usize + 1];
    for k in 1..=g_sa_index_nbases as usize {
        sa_index_start[k] = sa_index_start[k - 1] + (1u64 << (2 * k));
    }
    let n_sa_i = sa_index_start[g_sa_index_nbases as usize];
    let mark_n = 1u64 << (g_strand_bit + 1);
    let mark_absent = 1u64 << (g_strand_bit + 2);
    let mut sa_i = PackedArray::allocate(g_strand_bit as u64 + 3, n_sa_i).unwrap();

    for level in 1..=g_sa_index_nbases as usize {
        let base_off = sa_index_start[level - 1];
        let n_kmers = 1usize << (2 * level);
        let mut first_pos: Vec<Option<u64>> = vec![None; n_kmers];
        let mut has_n_after: Vec<bool> = vec![false; n_kmers];
        let mut last_present: Option<usize> = None;

        for (i_sa, &p) in suffixes.iter().enumerate() {
            let mut kmer = 0usize;
            let mut non_acgt = false;
            for j in 0..level {
                let b = g_both[p + j];
                if b > 3 {
                    non_acgt = true;
                    break;
                }
                kmer = (kmer << 2) | (b as usize);
            }
            if non_acgt {
                if let Some(lp) = last_present {
                    has_n_after[lp] = true;
                }
            } else {
                if first_pos[kmer].is_none() {
                    first_pos[kmer] = Some(i_sa as u64);
                }
                last_present = Some(kmer);
            }
        }

        let mut next_i_sa = n_sa;
        for kmer in (0..n_kmers).rev() {
            let val = if let Some(pos) = first_pos[kmer] {
                next_i_sa = pos;
                if has_n_after[kmer] { pos | mark_n } else { pos }
            } else {
                next_i_sa | mark_absent
            };
            sa_i.set(base_off + kmer as u64, val);
        }
    }

    // Write index files.
    fs::write(dir.join("chrName.txt"), "chr1\nchr2\n").unwrap();
    fs::write(
        dir.join("chrLength.txt"),
        format!("{}\n{}\n", chr1.len(), chr2.len()),
    )
    .unwrap();
    fs::write(
        dir.join("chrStart.txt"),
        format!("{}\n{}\n{}\n", chr_starts[0], chr_starts[1], chr_starts[2]),
    )
    .unwrap();
    fs::write(dir.join("Genome"), &genome).unwrap();
    fs::write(dir.join("SA"), sa.as_bytes()).unwrap();
    {
        let mut f = File::create(dir.join("SAindex")).unwrap();
        f.write_all(&g_sa_index_nbases.to_le_bytes()).unwrap();
        for &s in &sa_index_start {
            f.write_all(&s.to_le_bytes()).unwrap();
        }
        f.write_all(sa_i.as_bytes()).unwrap();
    }
    fs::write(
        dir.join("sjdbInfo.txt"),
        format!("1\t{sjdb_overhang}\n200\t399\t1\t0\t0\t1\n"),
    )
    .unwrap();
    fs::write(
        dir.join("genomeParameters.txt"),
        format!(
            "### STAR   --runMode genomeGenerate\n\
             ### GstrandBit {g_strand_bit}\n\
             versionGenome\t2.7.4a\n\
             genomeSAindexNbases\t{g_sa_index_nbases}\n\
             genomeChrBinNbits\t{g_chr_bin_nbits}\n\
             genomeSAsparseD\t1\n\
             sjdbOverhang\t{sjdb_overhang}\n\
             genomeFileSizes\t{} {}\n",
            genome.len(),
            sa.length_byte()
        ),
    )
    .unwrap();

    (chr1, chr2)
}

fn to_ascii(seq: &[u8]) -> String {
    seq.iter()
        .map(|&b| match b {
            0 => 'A',
            1 => 'C',
            2 => 'G',
            3 => 'T',
            _ => 'N',
        })
        .collect()
}

fn revcomp_ascii(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            _ => 'N',
        })
        .collect()
}

#[test]
fn end_to_end_gtf_and_single_pass_alignment() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_e2e_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let idx_dir = tmp.join("index");
    let (chr1, _chr2) = build_mini_star_index(&idx_dir);

    // --- Test Phase 0: Index loading + GTF table generation ---
    let mut params = StarParams::rnaseq_preset();
    params.genome_dir = idx_dir.clone();
    params.set_rg_line(&["ID:TEST".to_string(), "SM:TEST".to_string()]);
    params.finalize_sam_attributes();
    let index = StarIndex::load(&idx_dir, &mut params).unwrap();
    assert_eq!(index.n_chr_real, 2);
    assert_eq!(index.sjdb_n, 1);
    assert_eq!(index.sjdb_overhang, 40);

    let gtf_path = tmp.join("annot.gtf");
    fs::write(
        &gtf_path,
        "# comment line\n\
         chr1\tTEST\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\"; gene_type \"protein_coding\";\n\
         chr1\tTEST\texon\t401\t500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\"; gene_type \"protein_coding\";\n\
         chr1\tTEST\texon\t451\t550\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_biotype \"lncRNA\";\n",
    )
    .unwrap();

    let gtf_tables = parse_gtf(&gtf_path, &index, &params).unwrap();
    assert_eq!(gtf_tables.genes.len(), 2);
    assert_eq!(gtf_tables.genes[0].name, "GENE1");
    assert_eq!(gtf_tables.genes[1].name, "G2"); // fallback to gene_id
    assert_eq!(gtf_tables.genes[1].biotype, "lncRNA"); // gene_biotype fallback
    assert_eq!(gtf_tables.transcripts.len(), 2);
    assert_eq!(gtf_tables.exons.len(), 3);
    assert_eq!(gtf_tables.junctions.len(), 1);
    assert_eq!(gtf_tables.junctions[0].chr, "chr1");
    assert_eq!(gtf_tables.junctions[0].start_1based, 201);
    assert_eq!(gtf_tables.junctions[0].end_1based, 400);
    assert_eq!(gtf_tables.junctions[0].strand, '+');

    let gtf_out = tmp.join("_STARgenome");
    write_gtf_tables(&gtf_tables, &gtf_out).unwrap();
    assert!(gtf_out.join("transcriptInfo.tab").exists());
    assert!(gtf_out.join("exonInfo.tab").exists());
    assert!(gtf_out.join("geneInfo.tab").exists());
    assert!(gtf_out.join("exonGeTrInfo.tab").exists());
    assert!(gtf_out.join("sjdbList.fromGTF.out.tab").exists());

    // --- Test Phases 1 & 2: Paired-end FASTQ alignment covering all cases ---
    let fq1 = tmp.join("R1.fq");
    let fq2 = tmp.join("R2.fq");
    let mut r1_text = String::new();
    let mut r2_text = String::new();
    let mut add_pair = |name: &str, s1: &str, s2: &str| {
        let q1: String = std::iter::repeat_n('I', s1.len()).collect();
        let q2: String = std::iter::repeat_n('I', s2.len()).collect();
        r1_text.push_str(&format!("@{name}/1 1:N:0:AAAA\n{s1}\n+\n{q1}\n"));
        r2_text.push_str(&format!("@{name}/2 2:N:0:AAAA\n{s2}\n+\n{q2}\n"));
    };

    // Read 1: Unique unspliced PE on chr1 + strand (mate1=[760..810), mate2=rc([820..870)))
    add_pair(
        "R_UNIQ_PLUS",
        &to_ascii(&chr1[760..810]),
        &revcomp_ascii(&to_ascii(&chr1[820..870])),
    );

    // Read 2: Unique unspliced PE on chr1 - strand (mate2=[760..810), mate1=rc([820..870)))
    add_pair(
        "R_UNIQ_MINUS",
        &revcomp_ascii(&to_ascii(&chr1[820..870])),
        &to_ascii(&chr1[760..810]),
    );

    // Read 3: Spliced across annotated GT/AG intron [200..=399] (mate1 crosses 175..200 + 400..425)
    let spliced_annot = format!("{}{}", to_ascii(&chr1[175..200]), to_ascii(&chr1[400..425]));
    add_pair(
        "R_SJ_ANNOT",
        &spliced_annot,
        &revcomp_ascii(&to_ascii(&chr1[430..480])),
    );

    // Read 4: Spliced across novel GT/AG intron [550..=749] (mate1 crosses 525..550 + 750..775)
    let spliced_novel = format!("{}{}", to_ascii(&chr1[525..550]), to_ascii(&chr1[750..775]));
    add_pair(
        "R_SJ_NOVEL",
        &spliced_novel,
        &revcomp_ascii(&to_ascii(&chr1[780..830])),
    );

    // Read 5: Single mismatch + 2bp deletion inside mate 1
    let mut mm_del = to_ascii(&chr1[800..825]);
    mm_del.push_str(&to_ascii(&chr1[827..852])); // 2bp deletion at 825..827
    let mut mm_del_bytes = mm_del.into_bytes();
    mm_del_bytes[10] = if mm_del_bytes[10] == b'A' { b'C' } else { b'A' };
    add_pair(
        "R_MM_DEL",
        std::str::from_utf8(&mm_del_bytes).unwrap(),
        &revcomp_ascii(&to_ascii(&chr1[860..910])),
    );

    // Read 6: 2bp insertion inside mate 1
    let ins_seq = format!(
        "{}AC{}",
        to_ascii(&chr1[800..824]),
        to_ascii(&chr1[824..848])
    );
    add_pair(
        "R_INS",
        &ins_seq,
        &revcomp_ascii(&to_ascii(&chr1[860..910])),
    );

    // Read 7: Multimapper hitting both chr1[20..140] and chr2[50..170] (NH=2, MAPQ=3)
    add_pair(
        "R_MULTI",
        &to_ascii(&chr1[25..75]),
        &revcomp_ascii(&to_ascii(&chr1[80..130])),
    );

    // Read 8: Unmapped (all poly-N)
    let ns = "N".repeat(50);
    add_pair("R_UNMAPPED_N", &ns, &ns);

    fs::write(&fq1, r1_text).unwrap();
    fs::write(&fq2, r2_text).unwrap();

    let out_prefix = tmp.join("TEST.");
    params.read_files_in = vec![fq1, fq2];
    params.out_file_name_prefix = out_prefix.to_string_lossy().to_string();
    params.run_thread_n = 2;

    let summary = run_single_pass(&index, &params, true).unwrap();
    assert_eq!(summary.stats.read_n, 8);
    assert_eq!(summary.stats.mapped_reads_u, 6);
    assert_eq!(summary.stats.mapped_reads_m, 1);
    assert_eq!(summary.stats.unmapped_other, 1);
    assert_eq!(summary.stats.splices_n[1], 2); // 2 GT/AG junctions in unique reads
    assert_eq!(summary.stats.splices_n_sjdb, 1); // 1 annotated junction
    assert_eq!(summary.stats.mapped_del_n, 1);
    assert_eq!(summary.stats.mapped_del_l, 2);
    assert_eq!(summary.stats.mapped_ins_n, 1);
    assert_eq!(summary.stats.mapped_ins_l, 2);
    assert_eq!(summary.junctions.len(), 2);

    // Verify SJ.out.tab contents.
    let sj_tab = fs::read_to_string(format!("{}SJ.out.tab", params.out_file_name_prefix)).unwrap();
    let sj_lines: Vec<&str> = sj_tab.lines().collect();
    assert_eq!(sj_lines.len(), 2);
    assert_eq!(sj_lines[0], "chr1\t201\t400\t1\t1\t1\t1\t0\t25");
    assert_eq!(sj_lines[1], "chr1\t551\t750\t1\t1\t0\t1\t0\t25");

    // Verify BAM decodes cleanly with bmb_io::bam::RecordSet and has exact expected records.
    let bam_path =
        Path::new(&format!("{}Aligned.out.bam", params.out_file_name_prefix)).to_path_buf();
    let rs = RecordSet::load(&bam_path, 2).unwrap();
    // 6 unique PE reads * 2 + 1 2x-multimapper PE read * 4 = 16 BAM records.
    assert_eq!(rs.len(), 16);

    let mut seen_spliced_annot = false;
    let mut seen_multi_records = 0usize;
    for i in 0..rs.len() {
        let rv = RecordView::new(rs.record(i)).unwrap();
        assert_eq!(rv.string_tag(b"RG"), Some(b"TEST".as_slice()));
        if rv.read_name() == b"R_SJ_ANNOT" && (rv.flag() & 0x40) != 0 {
            assert_eq!(rv.pos(), 175);
            assert_eq!(rv.mapq(), 255);
            let cigar: Vec<u32> = rv.cigar().collect();
            // 25M 200N 25M
            assert_eq!(cigar, vec![(25 << 4), (200 << 4) | 3, (25 << 4)]);
            seen_spliced_annot = true;
        }
        if rv.read_name() == b"R_MULTI" {
            assert_eq!(rv.mapq(), 3);
            seen_multi_records += 1;
        }
    }
    assert!(seen_spliced_annot);
    assert_eq!(seen_multi_records, 4);

    assert_wave_disk_outputs_match(&params, &tmp);
    let _ = fs::remove_dir_all(&tmp);
}

/// Build a brute-force reference `SA` + `SAindex` from a raw forward `genome` slice
/// to cross-check `sjdb_insert_loci` against from-scratch index generation.
fn build_reference_sa_and_sai(
    genome: &[u8],
    g_strand_bit: u8,
    g_sa_index_nbases: u64,
) -> (Vec<u64>, PackedArray) {
    let n_genome = genome.len();
    let mut g_both = vec![5u8; 2 * n_genome + 200];
    g_both[..n_genome].copy_from_slice(genome);
    for i in 0..n_genome {
        let b = genome[n_genome - 1 - i];
        g_both[n_genome + i] = if b < 4 { 3 - b } else { b };
    }

    let mut suffixes: Vec<usize> = (0..2 * n_genome).filter(|&p| g_both[p] < 4).collect();
    suffixes.sort_by(|&a, &b| {
        let sa = &g_both[a..];
        let sb = &g_both[b..];
        for i in 0..n_genome {
            let ba = sa[i];
            let bb = sb[i];
            if ba != bb {
                return ba.cmp(&bb);
            }
            if ba == 5 {
                break;
            }
        }
        a.cmp(&b)
    });

    let sa_vals: Vec<u64> = suffixes
        .iter()
        .map(|&p| {
            if p < n_genome {
                p as u64
            } else {
                ((p - n_genome) as u64) | (1u64 << g_strand_bit)
            }
        })
        .collect();

    let n_sa = suffixes.len() as u64;
    let mut sa_index_start = vec![0u64; g_sa_index_nbases as usize + 1];
    for k in 1..=g_sa_index_nbases as usize {
        sa_index_start[k] = sa_index_start[k - 1] + (1u64 << (2 * k));
    }
    let n_sa_i = sa_index_start[g_sa_index_nbases as usize];
    let mark_n = 1u64 << (g_strand_bit + 1);
    let mark_absent = 1u64 << (g_strand_bit + 2);
    let mut sa_i = PackedArray::allocate(g_strand_bit as u64 + 3, n_sa_i).unwrap();

    for level in 1..=g_sa_index_nbases as usize {
        let base_off = sa_index_start[level - 1];
        let n_kmers = 1usize << (2 * level);
        let mut first_pos: Vec<Option<u64>> = vec![None; n_kmers];
        let mut has_n_after: Vec<bool> = vec![false; n_kmers];
        let mut last_present: Option<usize> = None;

        for (i_sa, &p) in suffixes.iter().enumerate() {
            let mut kmer = 0usize;
            let mut non_acgt = false;
            for j in 0..level {
                let b = g_both[p + j];
                if b > 3 {
                    non_acgt = true;
                    break;
                }
                kmer = (kmer << 2) | (b as usize);
            }
            if non_acgt {
                if let Some(lp) = last_present {
                    has_n_after[lp] = true;
                }
            } else {
                if first_pos[kmer].is_none() {
                    first_pos[kmer] = Some(i_sa as u64);
                }
                last_present = Some(kmer);
            }
        }

        let mut next_i_sa = n_sa;
        for kmer in (0..n_kmers).rev() {
            let val = if let Some(pos) = first_pos[kmer] {
                next_i_sa = pos;
                if has_n_after[kmer] { pos | mark_n } else { pos }
            } else {
                next_i_sa | mark_absent
            };
            sa_i.set(base_off + kmer as u64, val);
        }
    }

    (sa_vals, sa_i)
}

/// Write an index of `chromosomes`, all with a known GT/AG intron at the same place.
fn write_star_index(dir: &Path, chromosomes: &[Vec<u8>], intron: std::ops::Range<usize>) {
    const BIN_BITS: u32 = 10;
    const STRAND_BIT: u8 = 32;
    const PREFIX: u64 = 5;
    const OVERHANG: usize = 40;

    fs::create_dir_all(dir).unwrap();
    let start = |i: usize| i << BIN_BITS;
    let mut genome = vec![5; start(chromosomes.len())];
    let mut junctions = Vec::new();
    for (i, chromosome) in chromosomes.iter().enumerate() {
        genome[start(i)..][..chromosome.len()].copy_from_slice(chromosome);
        junctions.extend(&chromosome[intron.start - OVERHANG..intron.start]);
        junctions.extend(&chromosome[intron.end..intron.end + OVERHANG]);
        junctions.push(5);
    }
    genome.extend(junctions);
    let (suffixes, prefixes) = build_reference_sa_and_sai(&genome, STRAND_BIT, PREFIX);
    let mut sa = PackedArray::allocate(u64::from(STRAND_BIT) + 1, suffixes.len() as u64).unwrap();
    for (i, &suffix) in suffixes.iter().enumerate() {
        sa.set(i as u64, suffix);
    }
    let mut sa_index = PREFIX.to_le_bytes().to_vec();
    let mut before = 0_u64;
    for length in 0..=PREFIX {
        sa_index.extend(before.to_le_bytes());
        before += 1 << (2 * (length + 1));
    }
    sa_index.extend(prefixes.as_bytes());

    let n = chromosomes.len();
    let lines = |line: &dyn Fn(usize) -> String| (0..n).map(line).collect::<String>();
    let write = |name: &str, text: String| fs::write(dir.join(name), text).unwrap();
    write("chrName.txt", lines(&|i| format!("chr{i}\n")));
    write("chrLength.txt", lines(&|i| format!("{}\n", chromosomes[i].len())));
    write("chrStart.txt", lines(&|i| format!("{}\n", start(i))) + &format!("{}\n", start(n)));
    let junction = |i| format!("{}\t{}\t1\t0\t0\t1\n", start(i) + intron.start, start(i) + intron.end - 1);
    write("sjdbInfo.txt", format!("{n}\t{OVERHANG}\n") + &lines(&junction));
    write(
        "genomeParameters.txt",
        format!(
            "### GstrandBit {STRAND_BIT}\nversionGenome\t2.7.4a\ngenomeSAindexNbases\t{PREFIX}\n\
             genomeChrBinNbits\t{BIN_BITS}\ngenomeSAsparseD\t1\nsjdbOverhang\t{OVERHANG}\n\
             genomeFileSizes\t{} {}\n",
            genome.len(),
            sa.length_byte()
        ),
    );
    fs::write(dir.join("Genome"), &genome).unwrap();
    fs::write(dir.join("SA"), sa.as_bytes()).unwrap();
    fs::write(dir.join("SAindex"), sa_index).unwrap();
}

/// Read pairs from a family of similar chromosomes, some of which share only a part. Many
/// windows of a read then hold one mate, or worse copies of both.
#[test]
fn skipping_windows_keeps_the_reported_alignments() {
    const INTRON: std::ops::Range<usize> = 350..500;

    let tmp = std::env::temp_dir().join(format!("bmb_star_skip_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let mut random = Mt19937::new(11);
    let mut below = |n: usize| random.next_u32() as usize % n;
    let ancestor: Vec<u8> = (0..900).map(|_| below(4) as u8).collect();
    let mut chromosomes = Vec::new();
    for i in 0..14 {
        let mut copy = ancestor.clone();
        for base in &mut copy {
            if below(100) < i {
                *base = below(4) as u8;
            }
        }
        if i % 3 == 1 {
            let from = below(600);
            copy[from..from + 300].fill_with(|| below(4) as u8);
        }
        copy[INTRON.start..INTRON.start + 2].copy_from_slice(&[2, 3]);
        copy[INTRON.end - 2..INTRON.end].copy_from_slice(&[0, 2]);
        chromosomes.push(copy);
    }
    write_star_index(&tmp, &chromosomes, INTRON);

    let mut params = StarParams::rnaseq_preset();
    let index = StarIndex::load(&tmp, &mut params).unwrap();
    let mut windows = WindowWorkspace::new(params.win_bin_n);
    let (mut all, mut some) = (StitchResult::default(), StitchResult::default());
    let (mut expected, mut got) = (AlignResult::default(), AlignResult::default());
    let (mut buffers, mut skipped, mut reported) = (Vec::new(), 0, 0);
    for i in 0..6_000 {
        params.out_filter_multimap_score_range = [1, 1, 0, 12][i % 4];
        let chromosome = &chromosomes[below(14)];
        let template = match below(2) {
            0 => chromosome.clone(),
            _ => [&chromosome[..INTRON.start], &chromosome[INTRON.end..]].concat(),
        };
        let length = 120 + below(250);
        let from = below(template.len() - length);
        let mut lengths = [40 + below(61), 40 + below(61)];
        // A short mate adds little to what the other one scores alone.
        if below(3) == 0 {
            lengths[below(2)] = 5 + below(12);
        }
        let mut starts = [from, from + length - lengths[1]];
        // The seeds of mates in the wrong order share a window, but not an alignment.
        if below(4) == 0 {
            starts = [from + length - lengths[0], from];
        }
        let noise = below(4) == 0;
        let mut mate = |from: usize, bases: usize| {
            let mut mate = template[from..from + bases].to_vec();
            for _ in 0..below(5) {
                mate[below(bases)] = below(5) as u8;
            }
            if noise {
                mate[below(bases)..].fill_with(|| below(4) as u8);
            }
            to_ascii(&mate)
        };
        let first = mate(starts[0], lengths[0]);
        let second = revcomp_ascii(&mate(starts[1], lengths[1]));
        let (first, second) = if below(2) == 0 { (first, second) } else { (second, first) };
        let quality = |mate: &str| vec![b'I'; mate.len()];
        let (quality_1, quality_2) = (quality(&first), quality(&second));
        let second = (below(10) > 0).then(|| (second.into_bytes(), quality_2));
        let name = format!("pair_{i}").into_bytes();
        let read =
            EncodedRead::encode(name, b'N', true, first.into_bytes(), quality_1, second, &params);

        let mut seeds = SeedResult::default();
        seed_read(&index, &read, &params, &mut seeds);
        windows.build_windows(&index, &seeds.pieces, read.l_read, &params);
        stitch_all_windows(&windows, &read, &index, &params, &mut all);
        stitch_windows_that_matter(&windows, &read, &index, &params, &mut some, &mut buffers);
        skipped += usize::from(some.window_transcripts.len() < all.window_transcripts.len());
        let outcome = select_and_filter(&all, &read, &index, &params, &mut expected);
        assert_eq!(select_and_filter(&some, &read, &index, &params, &mut got), outcome);
        assert_eq!(got.n_tr, expected.n_tr);
        assert_eq!(got.alignments, expected.alignments);
        assert_eq!(some.best(), all.best());
        reported += expected.n_tr;
    }
    assert!(skipped > 1_000 && reported > 6_000, "{skipped} skipped, {reported} reported");
    fs::remove_dir_all(tmp).unwrap();
}

#[test]
fn sjdb_insert_matches_from_scratch_sa_and_sai() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_sjdb_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let idx_dir = tmp.join("index");
    let (_chr1, _chr2) = build_mini_star_index(&idx_dir);

    let mut params = StarParams::rnaseq_preset();
    params.genome_dir = idx_dir.clone();
    params.twopass_mode = TwoPassMode::Basic;
    params.limit_sjdb_insert_nsj = 100; // small enough to keep test RAM tiny while using tail-aligned SA!
    params.run_thread_n = 2;

    let mut index = StarIndex::load(&idx_dir, &mut params).unwrap();
    assert!(
        index.sa.start_offset() > 0,
        "expected tail-aligned SA headroom"
    );
    assert_eq!(index.sjdb_n, 1);

    // Load prebuilt junction (chr1:201-400, priority 30), then insert TWO novel junctions:
    //   1) chr1:61-140 (sorts BEFORE existing chr1:201-400 -> exercises oldSJind shifting!)
    //   2) chr1:551-750 (sorts AFTER existing chr1:201-400)
    let mut loci = SjdbLoci::default();
    loci.load_from_index(&index).unwrap();
    loci.chr.push("chr1".to_string());
    loci.start.push(61);
    loci.end.push(140);
    loci.strand.push(b'+');
    loci.priority.push(0);

    loci.chr.push("chr1".to_string());
    loci.start.push(551);
    loci.end.push(750);
    loci.strand.push(b'+');
    loci.priority.push(0);

    let report = sjdb_insert_loci(&mut index, &mut params, &loci, true, None).unwrap();
    assert_eq!(report.total_junctions, 3);
    assert_eq!(report.old_junctions, 1);
    assert_eq!(report.new_junctions, 2);
    assert_eq!(report.new_sa_entries, 2 * 2 * 80); // 2 junctions * 2 strands * 80 ACGT bases
    assert_eq!(
        index.sa.start_offset(),
        0,
        "Pass-2 in-place merge should land at offset 0"
    );

    // Build brute-force reference SA & SAindex from the post-insert Genome.
    let (ref_sa, ref_sai) =
        build_reference_sa_and_sai(index.genome(), index.g_strand_bit, index.g_sa_index_nbases);
    assert_eq!(index.n_sa as usize, ref_sa.len());

    // 1. Verify every adjacent pair in `index.sa` is strictly non-decreasing in suffix order,
    //    and that the set of SA entries equals `ref_sa`.
    let g = index.genome();
    let n_g = g.len();
    let suffix_at = |sa_val: u64| -> Vec<u8> {
        let dir_g = (sa_val >> index.g_strand_bit) == 0;
        let sa_str = (sa_val & index.g_strand_mask) as usize;
        let mut s = Vec::new();
        if dir_g {
            for &b in &g[sa_str..] {
                s.push(b);
                if b == 5 {
                    break;
                }
            }
        } else {
            let mut pos = n_g - 1 - sa_str;
            loop {
                let raw = g[pos];
                let b = if raw < 4 { 3 - raw } else { raw };
                s.push(b);
                if b == 5 {
                    break;
                }
                if pos == 0 {
                    // Guard byte `G[-1] == 5` (`GENOME_SPACING_CHAR`).
                    s.push(5);
                    break;
                }
                pos -= 1;
            }
        }
        s
    };

    let mut got_sa = Vec::with_capacity(index.n_sa as usize);
    let mut prev_suffix: Option<Vec<u8>> = None;
    for i in 0..index.n_sa {
        let v = index.sa.get(i);
        got_sa.push(v);
        let cur = suffix_at(v);
        if let Some(prev) = &prev_suffix {
            assert!(
                prev <= &cur,
                "SA out of order at i={i}: prev={prev:?} > cur={cur:?}"
            );
        }
        prev_suffix = Some(cur);
    }

    let mut got_sorted = got_sa.clone();
    let mut ref_sorted = ref_sa.clone();
    got_sorted.sort_unstable();
    ref_sorted.sort_unstable();
    assert_eq!(
        got_sorted, ref_sorted,
        "SA entry multiset mismatch after sjdbInsert"
    );

    // 2. Verify every single entry of `index.sa_i` matches the from-scratch `ref_sai`!
    // (For absent/present bit and exact iSA start position; SAiMarkN bit may conservatively
    // be set when a new suffix has N/5, so check exact equality on absent bit + position +
    // superset on mark_n.)
    let mark_n = index.sa_i_mark_n_mask_c;
    let mark_absent = index.sa_i_mark_absent_mask_c;
    let pos_mask = index.sa_i_mark_n_mask & index.sa_i_mark_absent_mask;
    for ii in 0..ref_sai.len() {
        let got = index.sa_i.get(ii);
        let exp = ref_sai.get(ii);
        assert_eq!(
            got & mark_absent,
            exp & mark_absent,
            "SAi absent bit mismatch at ii={ii}: got={got:#x} exp={exp:#x}"
        );
        assert_eq!(
            got & pos_mask,
            exp & pos_mask,
            "SAi position mismatch at ii={ii}: got={} exp={}",
            got & pos_mask,
            exp & pos_mask
        );
        if (exp & mark_n) != 0 {
            assert_ne!(
                got & mark_n,
                0,
                "SAi missing mark_n bit at ii={ii}: got={got:#x} exp={exp:#x}"
            );
        }
    }

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn two_pass_discovers_novel_junction_and_maps_short_overhang_read() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_2pass_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let idx_dir = tmp.join("index");
    let (chr1, _chr2) = build_mini_star_index(&idx_dir);

    let fq1 = tmp.join("R1.fq");
    let fq2 = tmp.join("R2.fq");
    let mut r1_text = String::new();
    let mut r2_text = String::new();
    let mut add_pair = |name: &str, s1: &str, s2: &str| {
        let q1: String = std::iter::repeat_n('I', s1.len()).collect();
        let q2: String = std::iter::repeat_n('I', s2.len()).collect();
        r1_text.push_str(&format!("@{name}/1 1:N:0:AAAA\n{s1}\n+\n{q1}\n"));
        r2_text.push_str(&format!("@{name}/2 2:N:0:AAAA\n{s2}\n+\n{q2}\n"));
    };

    // Read 1: Long overhang (25bp + 25bp) across NOVEL GT/AG intron [550..=749].
    // Discovered in Pass 1 (overhang 25 >= 12, unique count 1 >= 1).
    let discover_m1 = format!("{}{}", to_ascii(&chr1[525..550]), to_ascii(&chr1[750..775]));
    add_pair(
        "R_DISCOVER",
        &discover_m1,
        &revcomp_ascii(&to_ascii(&chr1[780..830])),
    );

    // Read 2: SHORT overhang (3bp donor 547..550 + 47bp acceptor 750..797) across [550..=749].
    // In Pass 1 (unannotated, alignSJoverhangMin=5), 3bp cannot splice across [550..=749].
    // In Pass 2 (annotated via sjdbInsertJunctions, alignSJDBoverhangMin=1), it MUST splice as 3M200N47M!
    let short_ovh_m1 = format!("{}{}", to_ascii(&chr1[547..550]), to_ascii(&chr1[750..797]));
    add_pair(
        "R_SHORT_OVH",
        &short_ovh_m1,
        &revcomp_ascii(&to_ascii(&chr1[810..860])),
    );

    fs::write(&fq1, r1_text).unwrap();
    fs::write(&fq2, r2_text).unwrap();

    // First run 1-pass to prove R_SHORT_OVH does NOT splice without Pass 2.
    {
        let mut p1 = StarParams::rnaseq_preset();
        p1.genome_dir = idx_dir.clone();
        p1.read_files_in = vec![fq1.clone(), fq2.clone()];
        p1.out_file_name_prefix = tmp.join("P1.").to_string_lossy().to_string();
        p1.twopass_mode = TwoPassMode::None;
        p1.limit_sjdb_insert_nsj = 100;
        let idx1 = StarIndex::load(&idx_dir, &mut p1).unwrap();
        let sum1 = run_single_pass(&idx1, &p1, true).unwrap();
        assert_eq!(sum1.junctions.len(), 1);
        assert_eq!(sum1.junctions[0].count_unique, 1); // Only R_DISCOVER crossed [550..=749]!
        assert_eq!(sum1.junctions[0].annot, 0);
    }

    // Now run full 2-pass (`--twopassMode Basic`).
    let mut params = StarParams::rnaseq_preset();
    params.genome_dir = idx_dir.clone();
    params.read_files_in = vec![fq1, fq2];
    params.out_file_name_prefix = tmp.join("P2.").to_string_lossy().to_string();
    params.twopass_mode = TwoPassMode::Basic;
    params.limit_sjdb_insert_nsj = 100;
    params.run_thread_n = 2;
    params.write_pass1_sj_path = Some(tmp.join("_STARpass1/SJ.out.tab"));
    params.write_sjdb_dir = Some(tmp.join("_STARgenome"));
    params.set_rg_line(&["ID:S1".to_string(), "SM:S1".to_string()]);
    params.finalize_sam_attributes();

    let cpu_params = params.clone();
    let mut index = StarIndex::load(&idx_dir, &mut params).unwrap();
    let summary = run_star_to_disk(&mut index, &mut params, true).unwrap();

    let p2_ins = summary.pass2_insert.expect("Pass-2 SJDB insert report");
    assert_eq!(p2_ins.old_junctions, 1);
    assert_eq!(p2_ins.new_junctions, 1);
    assert_eq!(p2_ins.total_junctions, 2);
    assert!(tmp.join("_STARpass1/SJ.out.tab").exists());
    assert!(tmp.join("_STARgenome/sjdbInfo.txt").exists());
    assert!(tmp.join("_STARgenome/sjdbList.out.tab").exists());

    // Both R_DISCOVER and R_SHORT_OVH now cross [550..=749] as ANNOTATED (annot=1)!
    assert_eq!(summary.junctions.len(), 1);
    assert_eq!(summary.junctions[0].annot, 1);
    assert_eq!(summary.junctions[0].count_unique, 2);

    let bam_path = tmp.join("P2.Aligned.out.bam");
    let rs = RecordSet::load(&bam_path, 2).unwrap();
    let mut found_short_spliced = false;
    for i in 0..rs.len() {
        let rv = RecordView::new(rs.record(i)).unwrap();
        if rv.read_name() == b"R_SHORT_OVH" && (rv.flag() & 0x40) != 0 {
            assert_eq!(rv.pos(), 547);
            let cigar: Vec<u32> = rv.cigar().collect();
            // 3M 200N 47M!
            assert_eq!(cigar, vec![(3 << 4), (200 << 4) | 3, (47 << 4)]);
            found_short_spliced = true;
        }
    }
    assert!(
        found_short_spliced,
        "R_SHORT_OVH must splice as 3M200N47M in Pass 2"
    );

    assert_wave_disk_outputs_match(&cpu_params, &tmp);
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn transcriptome_sam_plus_minus_strands_ban_single_end_and_sink_parity() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_tr_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let idx_dir = tmp.join("index");
    let (chr1, _chr2) = build_mini_star_index(&idx_dir);

    // GTF with:
    //  - Two overlapping '+' isoforms sharing intron [201..400] (0-based 200..=399):
    //      T_PLUS_A: [101..200] + [401..500] (len 200)
    //      T_PLUS_B: [121..200] + [401..520] (len 200)
    //  - One '-' isoform using novel intron [551..750] (0-based 550..=749):
    //      T_MINUS:  [501..550] + [751..850] (len 150)
    //    Notice T_MINUS is on '-' strand, AND its intron [551..750] is inserted at startup via --sjdbGTFfile!
    let gtf_path = tmp.join("tr.gtf");
    fs::write(
        &gtf_path,
        "chr1\tTEST\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_PLUS_A\";\n\
         chr1\tTEST\texon\t401\t500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_PLUS_A\";\n\
         chr1\tTEST\texon\t121\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_PLUS_B\";\n\
         chr1\tTEST\texon\t401\t520\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_PLUS_B\";\n\
         chr1\tTEST\texon\t501\t550\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T_MINUS\";\n\
         chr1\tTEST\texon\t751\t850\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T_MINUS\";\n",
    )
    .unwrap();

    let fq1 = tmp.join("R1.fq");
    let fq2 = tmp.join("R2.fq");
    let mut r1_text = String::new();
    let mut r2_text = String::new();
    let mut raw_pairs: Vec<RawReadPair> = Vec::new();
    let mut add_pair = |name: &str, s1: &str, s2: &str| {
        let q1: String = std::iter::repeat_n('I', s1.len()).collect();
        let q2: String = std::iter::repeat_n('I', s2.len()).collect();
        r1_text.push_str(&format!("@{name}/1 1:N:0:AAAA\n{s1}\n+\n{q1}\n"));
        r2_text.push_str(&format!("@{name}/2 2:N:0:AAAA\n{s2}\n+\n{q2}\n"));
        raw_pairs.push(RawReadPair {
            header: format!("@{name}/1 1:N:0:AAAA").into_bytes(),
            seq1: s1.as_bytes().to_vec(),
            qual1: q1.into_bytes(),
            mate2: Some((s2.as_bytes().to_vec(), q2.into_bytes())),
            is_fastq: true,
        });
    };

    // Mapped read #0 (consumes mt19937(0) draw #0):
    // Single-mate PE read (mate 1 = 75bp maps to T_PLUS_A/B, mate 2 = 25bp poly-N -> score 75 >= 0.66*100).
    // BanSingleEnd MUST exclude it from Aligned.toTranscriptome.out.bam, yet mt19937(0) MUST draw!
    add_pair("R_SINGLE_MATE", &to_ascii(&chr1[122..197]), &"N".repeat(25));

    // Unmapped read (does NOT consume mt19937(0)!):
    add_pair("R_UNMAPPED", &"N".repeat(50), &"N".repeat(50));

    // Mapped read #1 (consumes mt19937(0) draw #1):
    // Spliced PE compatible with BOTH T_PLUS_A (tr0) and T_PLUS_B (tr1)!
    // Emitted in descending tr1 order: T_PLUS_B first (HI=1), T_PLUS_A second (HI=2).
    let spliced_plus = format!("{}{}", to_ascii(&chr1[175..200]), to_ascii(&chr1[400..425]));
    add_pair(
        "R_BOTH_PLUS",
        &spliced_plus,
        &revcomp_ascii(&to_ascii(&chr1[430..480])),
    );

    // Mapped read #2 (consumes mt19937(0) draw #2):
    // Spliced PE compatible with '-' strand transcript T_MINUS (tr2):
    // Mate 1 crosses [525..550]+[750..775] (+ genomic), Mate 2 = rc([780..830]).
    // On T_MINUS (len 150, exon1=[500..550) len 50, exon2=[750..850) len 100):
    //   Forward-coord mate1 = [25..75) (50M, splice collapsed!), mate2 = [80..130) (50M).
    //   Reversed onto '-' transcript (len 150):
    //     mate2 (leftmost on T_MINUS!) = [150-130..150-80) = [20..70) (pos=20, 50M, forward on T_MINUS!)
    //     mate1 (rightmost on T_MINUS!) = [150-75..150-25) = [75..125) (pos=75, 50M, reverse on T_MINUS!)
    let spliced_minus = format!("{}{}", to_ascii(&chr1[525..550]), to_ascii(&chr1[750..775]));
    add_pair(
        "R_MINUS_TR",
        &spliced_minus,
        &revcomp_ascii(&to_ascii(&chr1[780..830])),
    );

    fs::write(&fq1, r1_text).unwrap();
    fs::write(&fq2, r2_text).unwrap();

    // --- Run 1: DiskFastxSource + DiskBamSink ---
    let mut params = StarParams::rnaseq_preset();
    params.genome_dir = idx_dir.clone();
    params.read_files_in = vec![fq1, fq2];
    params.out_file_name_prefix = tmp.join("DISK.").to_string_lossy().to_string();
    params.sjdb_gtf_file = Some(gtf_path.clone());
    params.twopass_mode = TwoPassMode::Basic;
    params.quant_tr_sam = true;
    params.quant_tr_sam_output = QuantTrSamOutput::BanSingleEnd;
    params.run_rng_seed = 0;
    params.limit_sjdb_insert_nsj = 100;
    params.run_thread_n = 2;
    params.set_rg_line(&["ID:SAMP".to_string(), "SM:SAMP".to_string()]);
    params.finalize_sam_attributes();

    let cpu_params = params.clone();
    let mut index_disk = StarIndex::load(&idx_dir, &mut params).unwrap();
    let sum_disk = run_star_to_disk(&mut index_disk, &mut params, true).unwrap();
    assert_eq!(sum_disk.stats.read_n, 4);
    assert_eq!(sum_disk.stats.mapped_reads_u, 3);
    assert_eq!(sum_disk.stats.unmapped_other, 1);

    // Inspect Aligned.toTranscriptome.out.bam header & records!
    let tr_bam_path = tmp.join("DISK.Aligned.toTranscriptome.out.bam");
    let tr_rs = RecordSet::load(&tr_bam_path, 2).unwrap();
    let hdr_text = std::str::from_utf8(&tr_rs.header.text).unwrap();
    assert!(
        !hdr_text.contains("@HD"),
        "transcriptome BAM must have no @HD"
    );
    assert!(
        !hdr_text.contains("@PG"),
        "transcriptome BAM must have no @PG"
    );
    assert!(
        !hdr_text.contains("@CO"),
        "transcriptome BAM must have no @CO"
    );
    assert!(hdr_text.contains("@SQ\tSN:T_PLUS_A\tLN:200\n"));
    assert!(hdr_text.contains("@SQ\tSN:T_PLUS_B\tLN:200\n"));
    assert!(hdr_text.contains("@SQ\tSN:T_MINUS\tLN:150\n"));
    assert!(hdr_text.contains("@RG\tID:SAMP\tSM:SAMP\n"));

    // Expected records in Aligned.toTranscriptome.out.bam:
    //  - R_SINGLE_MATE: 0 records (filtered by BanSingleEnd!)
    //  - R_UNMAPPED: 0 records
    //  - R_BOTH_PLUS: 2 isoforms * 2 mates = 4 records
    //  - R_MINUS_TR: 1 isoform * 2 mates = 2 records
    // Total = 6 records!
    assert_eq!(tr_rs.len(), 6);

    // Compute exact expected primary index for R_BOTH_PLUS (mapped read #1 -> 2nd Mt19937(0) draw!).
    let mut ref_rng = Mt19937::new(0);
    let _draw0_single_mate = ref_rng.next_uniform_01(); // consumed by R_SINGLE_MATE!
    let draw1_both_plus = ref_rng.next_uniform_01();
    let expected_primary_idx = (draw1_both_plus * 2.0) as usize; // 0 => HI=1 (T_PLUS_B), 1 => HI=2 (T_PLUS_A)

    let tr_names: Vec<&str> = tr_rs
        .header
        .refs
        .iter()
        .map(|r| std::str::from_utf8(&r.name).unwrap())
        .collect();

    let read_int_tag = |rv: &RecordView<'_>, tag: &[u8; 2]| -> Option<i64> {
        let mut aux = rv.aux()?;
        while aux.len() >= 3 {
            let (t, ty) = ([aux[0], aux[1]], aux[2]);
            let body = &aux[3..];
            let len = aux_value_len(ty, body)?;
            if t == *tag {
                return match ty {
                    b'c' => Some(body[0] as i8 as i64),
                    b'C' => Some(body[0] as i64),
                    b's' => Some(i16::from_le_bytes(body[..2].try_into().unwrap()) as i64),
                    b'S' => Some(u16::from_le_bytes(body[..2].try_into().unwrap()) as i64),
                    b'i' => Some(i32::from_le_bytes(body[..4].try_into().unwrap()) as i64),
                    b'I' => Some(u32::from_le_bytes(body[..4].try_into().unwrap()) as i64),
                    _ => None,
                };
            }
            aux = body.get(len..)?;
        }
        None
    };

    // Check R_BOTH_PLUS descending tr1 order (T_PLUS_B first, T_PLUS_A second), tags, and primary bit.
    let r0 = RecordView::new(tr_rs.record(0)).unwrap();
    let r2 = RecordView::new(tr_rs.record(2)).unwrap();
    assert_eq!(r0.read_name(), b"R_BOTH_PLUS");
    assert_eq!(tr_names[r0.ref_id() as usize], "T_PLUS_B");
    assert_eq!(tr_names[r2.ref_id() as usize], "T_PLUS_A");
    assert_eq!(read_int_tag(&r0, b"NH"), Some(2));
    assert_eq!(read_int_tag(&r0, b"HI"), Some(1));
    assert_eq!(r0.string_tag(b"RG"), Some(b"SAMP".as_slice()));
    assert_eq!(
        read_int_tag(&r0, b"AS"),
        None,
        "transcriptome BAM must NOT contain AS"
    );
    assert_eq!(
        read_int_tag(&r0, b"NM"),
        None,
        "transcriptome BAM must NOT contain NM"
    );
    assert_eq!(
        r0.string_tag(b"MD"),
        None,
        "transcriptome BAM must NOT contain MD"
    );
    // Splice junction collapsed: 50M (no N op)!
    assert_eq!(r0.cigar().collect::<Vec<u32>>(), vec![50 << 4]);
    let r0_is_primary = (r0.flag() & 0x100) == 0;
    let r2_is_primary = (r2.flag() & 0x100) == 0;
    assert_eq!(r0_is_primary, expected_primary_idx == 0);
    assert_eq!(r2_is_primary, expected_primary_idx == 1);

    // Check R_MINUS_TR reversal on '-' strand transcript T_MINUS!
    let rm0 = RecordView::new(tr_rs.record(4)).unwrap(); // leftmost on T_MINUS = mate 2!
    let rm1 = RecordView::new(tr_rs.record(5)).unwrap(); // rightmost on T_MINUS = mate 1!
    assert_eq!(rm0.read_name(), b"R_MINUS_TR");
    assert_eq!(tr_names[rm0.ref_id() as usize], "T_MINUS");
    assert_eq!(rm0.pos(), 20);
    assert_eq!(rm0.flag() & 0x80, 0x80); // mate 2
    assert_eq!(rm0.flag() & 0x10, 0); // forward on T_MINUS
    assert_eq!(rm0.flag() & 0x20, 0x20); // mate 1 reverse on T_MINUS
    assert_eq!(rm0.tlen(), 105); // 125 - 20
    assert_eq!(rm0.cigar().collect::<Vec<u32>>(), vec![50 << 4]);
    assert_eq!(rm1.pos(), 75);
    assert_eq!(rm1.flag() & 0x40, 0x40); // mate 1
    assert_eq!(rm1.flag() & 0x10, 0x10); // reverse on T_MINUS
    assert_eq!(rm1.flag() & 0x20, 0); // mate 2 forward on T_MINUS
    assert_eq!(rm1.tlen(), -105);
    assert_eq!(rm1.cigar().collect::<Vec<u32>>(), vec![50 << 4]); // splice collapsed!

    // --- Run 2: InMemoryReadPairSource + CollectingAlignSink parity check ---
    let mut mem_params = StarParams::rnaseq_preset();
    mem_params.genome_dir = idx_dir.clone();
    mem_params.sjdb_gtf_file = Some(gtf_path);
    mem_params.twopass_mode = TwoPassMode::Basic;
    mem_params.quant_tr_sam = true;
    mem_params.quant_tr_sam_output = QuantTrSamOutput::BanSingleEnd;
    mem_params.run_rng_seed = 0;
    mem_params.limit_sjdb_insert_nsj = 100;
    mem_params.run_thread_n = 2;
    mem_params.set_rg_line(&["ID:SAMP".to_string(), "SM:SAMP".to_string()]);
    mem_params.finalize_sam_attributes();

    let mut index_mem = StarIndex::load(&idx_dir, &mut mem_params).unwrap();
    let mut mem_source = InMemoryReadPairSource::new(raw_pairs);
    let mut mem_sink = CollectingAlignSink::with_raw_bam();
    let sum_mem = run_alignment(
        &mut index_mem,
        &mut mem_params,
        &mut mem_source,
        &mut mem_sink,
        false,
    )
    .unwrap();
    assert_eq!(sum_mem.stats.mapped_reads_u, sum_disk.stats.mapped_reads_u);
    assert_eq!(sum_mem.junctions, sum_disk.junctions);
    assert_eq!(mem_sink.reads.len(), 4);

    // Compare EVERY raw BAM record byte-for-byte between DiskBamSink and CollectingAlignSink!
    let gen_rs = RecordSet::load(&tmp.join("DISK.Aligned.out.bam"), 2).unwrap();
    let mut disk_gen_bytes = Vec::new();
    for i in 0..gen_rs.len() {
        let rec = gen_rs.record(i);
        disk_gen_bytes.extend_from_slice(&(rec.len() as u32).to_le_bytes());
        disk_gen_bytes.extend_from_slice(rec);
    }
    assert_eq!(
        mem_sink.genomic_bam_records, disk_gen_bytes,
        "InMemoryReadPairSource + CollectingAlignSink genomic BAM must match DiskBamSink byte-for-byte"
    );

    let mut disk_tr_bytes = Vec::new();
    for i in 0..tr_rs.len() {
        let rec = tr_rs.record(i);
        disk_tr_bytes.extend_from_slice(&(rec.len() as u32).to_le_bytes());
        disk_tr_bytes.extend_from_slice(rec);
    }
    assert_eq!(
        mem_sink.transcriptome_bam_records, disk_tr_bytes,
        "InMemoryReadPairSource + CollectingAlignSink transcriptome BAM must match DiskBamSink byte-for-byte"
    );

    // Single-read batches force the same output slot to handle different
    // mapping outcomes and transcript counts across batches and both passes.
    let mut encoded = Vec::new();
    DiskFastxSource::new(cpu_params.read_files_in.clone())
        .unwrap()
        .next_batch(4, &cpu_params, &mut encoded)
        .unwrap();
    let mut encoded_source = InMemoryEncodedSource::new(encoded);
    mem_source.rewind().unwrap();
    let mut again = encoded_source.clone();
    for (source, backend) in [
        (&mut mem_source as &mut dyn ReadBatchSource, &CpuSeedBatcher as &dyn WaveSeedBatcher),
        (&mut encoded_source, &CpuSeedBatcher),
        (&mut again, &SeveralWorkers),
    ] {
        assert!(source.as_sendable().is_some());
        let mut wave_params = cpu_params.clone();
        wave_params.run_thread_n = 3;
        let mut wave_index = StarIndex::load(&idx_dir, &mut wave_params).unwrap();
        let mut wave_sink = CollectingAlignSink::with_raw_bam();
        let summary = run_alignment_with_options(
            &mut wave_index,
            &mut wave_params,
            source,
            &mut wave_sink,
            false,
            MappingOptions {
                batch_size: NonZeroUsize::MIN,
                wavefront: Some(backend),
            },
        )
        .unwrap();
        assert!(summary.pass1_timing.unwrap().wavefront.unwrap().queries > 0);
        assert!(summary.final_pass_timing.wavefront.unwrap().queries > 0);
        assert_eq!(summary.junctions, sum_disk.junctions);
        assert_eq!(
            summary.stats.format_log_final(0.0),
            sum_disk.stats.format_log_final(0.0)
        );
        assert_eq!(wave_sink.genomic_bam_records, disk_gen_bytes);
        assert_eq!(wave_sink.transcriptome_bam_records, disk_tr_bytes);
    }

    let no_bam_prefix = tmp.join("NO_BAM.");
    let no_bam = std::process::Command::new(star_dev_example())
        .args(["align", "--genome-dir"])
        .arg(&idx_dir)
        .arg("--read-files-in")
        .args(&cpu_params.read_files_in)
        .arg("--sjdb-gtf-file")
        .arg(cpu_params.sjdb_gtf_file.as_ref().unwrap())
        .args([
            "--twopass-mode",
            "Basic",
            "--quant-mode",
            "TranscriptomeSAM",
            "--no-bam",
        ])
        .arg("--out-prefix")
        .arg(&no_bam_prefix)
        .output()
        .unwrap();
    assert!(
        no_bam.status.success(),
        "{}",
        String::from_utf8_lossy(&no_bam.stderr)
    );
    assert!(!tmp.join("NO_BAM.Aligned.out.bam").exists());
    assert!(!tmp.join("NO_BAM.Aligned.toTranscriptome.out.bam").exists());
    assert_eq!(
        fs::read(tmp.join("NO_BAM.SJ.out.tab")).unwrap(),
        fs::read(tmp.join("DISK.SJ.out.tab")).unwrap(),
    );
    let disk_log = fs::read_to_string(tmp.join("DISK.Log.final.out")).unwrap();
    let no_bam_log = fs::read_to_string(tmp.join("NO_BAM.Log.final.out")).unwrap();
    // The counts and percentages follow the elapsed-time-dependent speed line.
    assert_eq!(
        no_bam_log.split_once("Number of input reads").unwrap().1,
        disk_log.split_once("Number of input reads").unwrap().1,
    );

    assert_wave_disk_outputs_match(&cpu_params, &tmp);
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn reverse_prefix_reaching_read_pos_zero_does_not_underflow() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_rev0_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let idx_dir = tmp.join("index");
    let (chr1, _chr2) = build_mini_star_index(&idx_dir);

    let mut params = StarParams::rnaseq_preset();
    params.genome_dir = idx_dir.clone();
    let index = StarIndex::load(&idx_dir, &mut params).unwrap();

    // Exact g_sa_index_nbases (5) length prefix at read position 0:
    // Reverse query starts at piece_start = 4, piece_length = 5 (reaches read pos 0).
    let seq = to_ascii(&chr1[100..105]).into_bytes();
    let qual = vec![b'I'; seq.len()];
    let read = EncodedRead::encode(b"REV0".to_vec(), b'N', true, seq, qual, None, &params);

    // Must not underflow `s - l` in debug mode when `l == n == 5` and `s == 4`!
    let hit = mmp_search_single(&index, &read.read1, 4, 5, false);
    assert_eq!(hit.max_len, 5);
    assert!(hit.sa_start <= hit.sa_end);

    let (matched, comp) = compare_seq_to_genome(&index, &read.read1, 4, 5, 5, hit.sa_start, false);
    assert_eq!((matched, comp), (5, false));

    // The capped searches run in both directions even when seedMapMin skips
    // the ordinary loop. This forces an actual wave query down to position 0.
    params.seed_split_min = 5;
    params.seed_map_min = 5;
    params.seed_search_start_lmax = 0;
    params.seed_search_lmax = 5;
    let mut cpu = SeedResult::default();
    seed_read(&index, &read, &params, &mut cpu);
    let mut wave = WaveSeedWorkspace::default();
    let (seeds, timing) = wave
        .seed_batch(&CpuSeedBatcher, &index, &params, &[read])
        .unwrap();
    assert_eq!(timing.queries, 2);
    assert_eq!(seeds, &[cpu]);

    let _ = fs::remove_dir_all(&tmp);
}

/// A backend that must not be asked for anything.
struct NoDevice;

impl WaveSeedBatcher for NoDevice {
    fn search_wave(
        &self,
        _: &StarIndex,
        _: &StarParams,
        _: &WaveReadBatch<'_>,
        _: &[bmb_gpu::StarSeedQuery],
        _: &mut [bmb_gpu::StarSeedHit],
    ) -> Result<f32, bmb_gpu::GpuError> {
        panic!("the mapper finds these seeds itself");
    }
}

#[test]
fn reads_the_device_cannot_take_are_seeded_on_the_cpu() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_cpu_seeds_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    build_mini_star_index(&tmp);
    // With capped searches a piece can have an N in it. The device has 16-bit lengths.
    for (bases, seed_search_lmax) in [(b"NAAAT".to_vec(), 5), (vec![b'N'; 65_536], 0)] {
        let logs = [None, Some(&NoDevice as &dyn WaveSeedBatcher)].map(|wavefront| {
            let mut params = StarParams::default();
            params.seed_split_min = 4;
            params.seed_search_lmax = seed_search_lmax;
            let mut index = StarIndex::load(&tmp, &mut params).unwrap();
            let quality = vec![b'I'; bases.len()];
            let read =
                EncodedRead::encode(b"r".to_vec(), b'N', true, bases.clone(), quality, None, &params);
            let mut source = InMemoryEncodedSource::new(vec![read]);
            let mut sink = CollectingAlignSink::with_raw_bam();
            let options = MappingOptions { wavefront, ..MappingOptions::default() };
            let summary = run_alignment_with_options(
                &mut index,
                &mut params,
                &mut source,
                &mut sink,
                false,
                options,
            )
            .unwrap();
            summary.stats.format_log_final(0.0)
        });
        assert_eq!(logs[0], logs[1]);
    }
    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn wavefront_continues_forward_seeding_of_short_trimmed_mate_after_mismatch() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_trimmed_seed_{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    let (chr1, _) = build_mini_star_index(&tmp);
    let mut params = StarParams::rnaseq_preset();
    let index = StarIndex::load(&tmp, &mut params).unwrap();

    // In both pairs, a short exact prefix in mate 2's forward orientation
    // clears flagDirMap. STAR continues searching the remaining forward bases.
    let mut reads = Vec::new();
    let mut expected = Vec::new();
    for (mate0_len, mate1_len, mismatches) in
        [(26, 40, &[13, 24][..]), (42, 55, &[12, 22, 34, 42, 54][..])]
    {
        let mut mate0 = chr1[300..300 + mate0_len].to_vec();
        mate0[8] ^= 1;
        mate0[18] ^= 1;
        let mut mate1 = chr1[425..425 + mate1_len].to_vec();
        for &pos in mismatches {
            mate1[pos] ^= 1;
        }
        let read = EncodedRead::encode(
            format!("trimmed_pair_{mate0_len}_{mate1_len}").into_bytes(),
            b'N',
            true,
            to_ascii(&mate0).into_bytes(),
            vec![b'I'; mate0_len],
            Some((
                revcomp_ascii(&to_ascii(&mate1)).into_bytes(),
                vec![b'I'; mate1_len],
            )),
            &params,
        );
        let start = mate0_len + 1;
        let first = mmp_search_single(&index, &read.read1, start, mate1_len, true);
        assert_eq!(start + usize::from(first.max_len), mate1_len);
        let mut cpu = SeedResult::default();
        seed_read(&index, &read, &params, &mut cpu);
        assert!(
            cpu.pieces
                .iter()
                .any(|p| p.i_frag == 1 && p.dir == 0 && p.r_start >= mate1_len)
        );
        reads.push(read);
        expected.push(cpu);
    }
    let mut wave = WaveSeedWorkspace::default();
    let (seeds, _) = wave
        .seed_batch(&CpuSeedBatcher, &index, &params, &reads)
        .unwrap();
    assert_eq!(seeds, expected);

    fs::remove_dir_all(tmp).unwrap();
}

#[path = "end_to_end/solo.rs"]
mod solo;

#[test]
fn wavefront_preserves_star_empty_seed_interval() {
    let tmp = std::env::temp_dir().join(format!("bmb_star_empty_seed_{}", std::process::id()));
    build_mini_star_index(&tmp);
    let genome_path = tmp.join("Genome");
    let mut genome = fs::read(&genome_path).unwrap();
    genome[..12].copy_from_slice(&[0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 5, 5]);
    fs::write(genome_path, genome).unwrap();
    let mut params = StarParams::scrnaseq_preset();
    params.seed_map_min = 10;
    let mut index = StarIndex::load(&tmp, &mut params).unwrap();
    let level = index.g_sa_index_nbases as usize;
    let depth_base = index.sa_index_start[level - 1];
    let shared_rank = 1;
    // Recreate the adjacent SAi entries emitted by STAR when junction insertion
    // records an all-A prefix whose suffix ends in a spacer. The next prefix
    // starts at the same rank, giving the all-A query zero SA occurrences.
    index.sa_i.set(depth_base, shared_rank);
    index
        .sa_i
        .set(depth_base + 1, shared_rank | index.sa_i_mark_n_mask_c);
    index.sa.set(0, 0);
    index.sa.set(1, 6);

    let sequence = b"AAAAAAAAAAAAN".to_vec();
    let read = EncodedRead::encode(
        b"single_end".to_vec(),
        b'N',
        true,
        sequence.clone(),
        vec![b'I'; sequence.len()],
        None,
        &params,
    );
    let hit = mmp_search_single(&index, &read.read1, 0, 12, true);
    assert_eq!((hit.sa_start, hit.sa_end, hit.max_len), (1, 0, 5));
    let mut expected = SeedResult::default();
    seed_read(&index, &read, &params, &mut expected);
    assert!(expected.pieces.iter().any(|piece| {
        (
            piece.r_start,
            piece.length,
            piece.n_rep,
            piece.sa_start,
            piece.sa_end,
        ) == (0, 5, 0, 1, 0)
    }));

    let reads = [read];
    let mut workspace = WaveSeedWorkspace::default();
    let (seeds, _) = workspace
        .seed_batch(&CpuSeedBatcher, &index, &params, &reads)
        .unwrap();
    assert_eq!(seeds, std::slice::from_ref(&expected));

    #[cfg(any(feature = "cuda", feature = "metal"))]
    {
        use bmb_star::seed::{GpuSeedBatcher, VerifyingGpuSeedBatcher};

        let gpu = VerifyingGpuSeedBatcher(GpuSeedBatcher::new().unwrap());
        let (seeds, _) = workspace.seed_batch(&gpu, &index, &params, &reads).unwrap();
        assert_eq!(seeds, std::slice::from_ref(&expected));
    }

    fs::remove_dir_all(tmp).unwrap();
}

/// The `star_dev` example, which `cargo test` builds under
/// `target/<profile>/examples/`, an ancestor of this test binary's directory.
/// A run that selects only this test target (`--test end_to_end`) does not
/// build it; add `--example star_dev`.
fn star_dev_example() -> std::path::PathBuf {
    let test_exe = std::env::current_exe().unwrap();
    test_exe
        .ancestors()
        .map(|dir| dir.join("examples").join("star_dev"))
        .find(|example| example.is_file())
        .unwrap_or_else(|| {
            panic!(
                "no examples/star_dev above {}: build it with `cargo build -p bmb-star --example star_dev`",
                test_exe.display()
            )
        })
}
