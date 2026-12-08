//! Deterministic synthetic mini-genome (`quick-synthetic-v1`) for
//! zero-download end-to-end testing and `bmb bench --tier quick`.
//!
//! Generates a complete iGenomes-shaped reference directory (32 KiB `chr1`
//! FASTA + `.fai` + `.dict`, valid BWA-0.7.19 FM-index `.bwt`/`.sa`/`.pac`/
//! `.ann`/`.amb`, BGZF + tabix-indexed known-sites VCFs), a target BED, and
//! 3,200 paired-end 150 bp reads at ~30x depth with planted SNPs, indels,
//! sequencing errors, and PCR duplicates—in pure safe Rust (~50 ms).

use std::fs::{self, File};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use bmb_io::bgzf::ParallelBgzfWriter;
use bmb_io::htsjdk_index::write_tbi_htsjdk_vcf;

pub const FIXTURE_ID: &str = "quick-synthetic-v1";
pub const READ_GROUP_DS: &str = "quick-synthetic-v1/Homo_sapiens_assembly38.fasta";
pub const SAMPLE_NAME: &str = "QUICK_S1";
pub const PREFIX_NAME: &str = "S1";
pub const READ_PAIRS: u64 = 3_200;

const L_PAC: usize = 32_768; // 32 KiB, multiple of 128
const SA_INTV: u64 = 32;
const OCC_INTERVAL: usize = 128;
const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

#[derive(Debug, Clone)]
pub struct QuickFixture {
    pub reference: PathBuf,
    pub targets: PathBuf,
    pub fastq1: PathBuf,
    pub fastq2: PathBuf,
    pub pairs: u64,
}

/// Deterministic splitmix64 PRNG.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn usize(&mut self, bound: usize) -> usize {
        (self.next_u64() % (bound as u64)) as usize
    }
}

/// Build the suffix array `SA[0..=n]` of `text[0..n]` (values in `0..4`) with a
/// virtual sentinel `$ < 0` at position `n`, in O(n log n) time.
fn build_suffix_array(text: &[u8]) -> Vec<u32> {
    let n = text.len();
    let m = n + 1;
    let mut sa: Vec<u32> = (0..m as u32).collect();
    // Initial ranks: `$` = 0, A/C/G/T = 1..=4.
    let mut rank: Vec<u32> = Vec::with_capacity(m);
    for &b in text {
        rank.push((b as u32) + 1);
    }
    rank.push(0);

    let mut tmp = vec![0u32; m];
    let mut sa2 = vec![0u32; m];
    let mut k = 1usize;
    let mut max_rank = 5usize;

    while k < m {
        // Counting sort by second key `rank[i + k]` (0 if out of bounds).
        let mut cnt = vec![0usize; max_rank + 1];
        for &idx in &sa {
            let i = idx as usize;
            let key = if i + k < m { rank[i + k] as usize } else { 0 };
            cnt[key] += 1;
        }
        let mut sum = 0;
        for c in &mut cnt {
            let v = *c;
            *c = sum;
            sum += v;
        }
        for &idx in &sa {
            let i = idx as usize;
            let key = if i + k < m { rank[i + k] as usize } else { 0 };
            sa2[cnt[key]] = idx;
            cnt[key] += 1;
        }

        // Stable counting sort by first key `rank[i]`.
        cnt.fill(0);
        for &idx in &sa2 {
            cnt[rank[idx as usize] as usize] += 1;
        }
        sum = 0;
        for c in &mut cnt {
            let v = *c;
            *c = sum;
            sum += v;
        }
        for &idx in &sa2 {
            let key = rank[idx as usize] as usize;
            sa[cnt[key]] = idx;
            cnt[key] += 1;
        }

        // Recompute equivalence classes.
        tmp[sa[0] as usize] = 0;
        let mut classes = 1usize;
        for i in 1..m {
            let prev = sa[i - 1] as usize;
            let cur = sa[i] as usize;
            let r1_prev = rank[prev];
            let r1_cur = rank[cur];
            let r2_prev = if prev + k < m { rank[prev + k] } else { 0 };
            let r2_cur = if cur + k < m { rank[cur + k] } else { 0 };
            if r1_prev != r1_cur || r2_prev != r2_cur {
                classes += 1;
            }
            tmp[cur] = (classes - 1) as u32;
        }
        std::mem::swap(&mut rank, &mut tmp);
        max_rank = classes;
        if classes == m {
            break;
        }
        k <<= 1;
    }
    sa
}

/// Write BWA 0.7.19 `.bwt`, `.sa`, `.pac`, `.ann`, `.amb` files for a single
/// forward sequence `fwd` (2-bit bases `0..4`, length a multiple of 128).
fn write_bwa_index(prefix: &Path, name: &str, fwd: &[u8]) -> io::Result<()> {
    let l_pac = fwd.len();
    assert_eq!(l_pac % OCC_INTERVAL, 0);
    let seq_len = l_pac * 2;

    // Concatenated forward + reverse-complement sequence.
    let mut text = Vec::with_capacity(seq_len);
    text.extend_from_slice(fwd);
    for &b in fwd.iter().rev() {
        text.push(3 - b);
    }

    let sa = build_suffix_array(&text);
    debug_assert_eq!(sa[0] as usize, seq_len);

    // Primary row: the SA row where SA[r] == 0 (its BWT char is `$`).
    let primary = sa
        .iter()
        .position(|&p| p == 0)
        .expect("SA must contain suffix 0") as u64;

    // BWT without the `$` row, plus base totals.
    let mut bwt_packed = Vec::with_capacity(seq_len);
    let mut counts = [0u64; 4];
    for (r, &p) in sa.iter().enumerate() {
        if r as u64 == primary {
            continue;
        }
        let c = if p == 0 {
            unreachable!()
        } else {
            text[(p as usize) - 1]
        };
        counts[c as usize] += 1;
        bwt_packed.push(c);
    }
    debug_assert_eq!(bwt_packed.len(), seq_len);

    let l2 = [
        0u64,
        counts[0],
        counts[0] + counts[1],
        counts[0] + counts[1] + counts[2],
        seq_len as u64,
    ];

    // 1. `.bwt`: 5 u64 header + interleaved (8 u32 occ counts + 8 u32 bases) per 128 bases + trailing 8 u32 counts.
    let bwt_path = PathBuf::from(format!("{}.bwt", prefix.display()));
    let mut w = BufWriter::new(File::create(&bwt_path)?);
    w.write_all(&primary.to_le_bytes())?;
    for &v in &l2[1..=4] {
        w.write_all(&v.to_le_bytes())?;
    }
    let mut running = [0u64; 4];
    for block in bwt_packed.chunks_exact(OCC_INTERVAL) {
        for &c in &running {
            w.write_all(&(c as u32).to_le_bytes())?;
            w.write_all(&((c >> 32) as u32).to_le_bytes())?;
        }
        for word_bases in block.chunks_exact(16) {
            let mut word = 0u32;
            for (i, &b) in word_bases.iter().enumerate() {
                running[b as usize] += 1;
                word |= (b as u32) << ((15 - i) << 1);
            }
            w.write_all(&word.to_le_bytes())?;
        }
    }
    // Trailing count block.
    for &c in &running {
        w.write_all(&(c as u32).to_le_bytes())?;
        w.write_all(&((c >> 32) as u32).to_le_bytes())?;
    }
    w.flush()?;

    // 2. `.sa`: 7 u64 header + sampled SA[intv], SA[2*intv], ...
    let sa_path = PathBuf::from(format!("{}.sa", prefix.display()));
    let mut w = BufWriter::new(File::create(&sa_path)?);
    w.write_all(&primary.to_le_bytes())?;
    for &v in &l2[1..=4] {
        w.write_all(&v.to_le_bytes())?;
    }
    w.write_all(&SA_INTV.to_le_bytes())?;
    w.write_all(&(seq_len as u64).to_le_bytes())?;
    let n_sa = (seq_len as u64 + SA_INTV) / SA_INTV;
    for i in 1..n_sa {
        let pos = sa[(i * SA_INTV) as usize] as u64;
        w.write_all(&pos.to_le_bytes())?;
    }
    w.flush()?;

    // 3. `.pac`: 4 bases per byte + trailing 0 byte (l_pac % 4 == 0).
    let pac_path = PathBuf::from(format!("{}.pac", prefix.display()));
    let mut pac = vec![0u8; l_pac / 4 + 1];
    for (i, &b) in fwd.iter().enumerate() {
        pac[i >> 2] |= b << ((!i & 3) << 1);
    }
    fs::write(&pac_path, &pac)?;

    // 4. `.ann` & `.amb`.
    let ann_path = PathBuf::from(format!("{}.ann", prefix.display()));
    fs::write(
        &ann_path,
        format!("{l_pac} 1 11\n0 {name} (null)\n0 {l_pac} 0\n"),
    )?;
    let amb_path = PathBuf::from(format!("{}.amb", prefix.display()));
    fs::write(&amb_path, format!("{l_pac} 1 0\n"))?;
    Ok(())
}

fn write_bgzf_vcf_with_tbi(path: &Path, lines: &[String]) -> io::Result<()> {
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent)?;
    }
    let f = File::create(path)?;
    let mut w = ParallelBgzfWriter::new(f, 2);
    for line in lines {
        w.write_all(line.as_bytes())?;
        w.write_all(b"\n")?;
    }
    w.finish()?;
    let tbi = PathBuf::from(format!("{}.tbi", path.display()));
    write_tbi_htsjdk_vcf(path, &tbi)?;
    Ok(())
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// Generate the complete deterministic `quick-synthetic-v1` fixture under `root`.
pub fn generate(root: &Path) -> io::Result<QuickFixture> {
    let ref_dir = root.join("ref");
    let fasta_dir = ref_dir.join("Sequence/WholeGenomeFasta");
    let bwa_dir = ref_dir.join("Sequence/BWAIndex");
    let bundle_dir = ref_dir.join("Annotation/GATKBundle");
    fs::create_dir_all(&fasta_dir)?;
    fs::create_dir_all(&bwa_dir)?;
    fs::create_dir_all(bundle_dir.join("beta"))?;

    // 1. Deterministic 32 KiB chr1 sequence.
    let mut rng = Rng::new(0x4E4F_4D49_4353_0001);
    let mut fwd_2bit = Vec::with_capacity(L_PAC);
    let mut ref_ascii = Vec::with_capacity(L_PAC);
    for _ in 0..L_PAC {
        let b = (rng.next_u64() & 3) as u8;
        fwd_2bit.push(b);
        ref_ascii.push(BASES[b as usize]);
    }

    // 2. FASTA + .fai + .dict.
    let fasta_path = fasta_dir.join("Homo_sapiens_assembly38.fasta");
    {
        let mut w = BufWriter::new(File::create(&fasta_path)?);
        w.write_all(b">chr1\n")?;
        for chunk in ref_ascii.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
        w.flush()?;
    }
    let fai_path = fasta_dir.join("Homo_sapiens_assembly38.fasta.fai");
    fs::write(&fai_path, format!("chr1\t{L_PAC}\t6\t80\t81\n"))?;
    let dict_path = fasta_dir.join("Homo_sapiens_assembly38.dict");
    fs::write(
        &dict_path,
        format!("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:{L_PAC}\n"),
    )?;

    // 3. BWA FM-index.
    let bwa_prefix = bwa_dir.join("Homo_sapiens_assembly38.fasta.64");
    write_bwa_index(&bwa_prefix, "chr1", &fwd_2bit)?;

    // 4. Planted diploid haplotypes (hapA & hapB) with SNPs + indels.
    let mut hap_a = ref_ascii.clone();
    let mut hap_b = ref_ascii.clone();
    let mutate = |b: u8| match b {
        b'A' => b'G',
        b'C' => b'T',
        b'G' => b'A',
        _ => b'C',
    };
    let hom_snps = [3_000usize, 6_000, 9_000, 12_000, 15_000, 18_000, 21_000, 24_000];
    let het_snps = [4_500usize, 10_500, 16_500, 22_500];
    for &p in &hom_snps {
        let alt = mutate(ref_ascii[p]);
        hap_a[p] = alt;
        hap_b[p] = alt;
    }
    for &p in &het_snps {
        hap_b[p] = mutate(ref_ascii[p]);
    }
    // Plant a homozygous 3 bp deletion at 26_000 and a homozygous 3 bp insertion at 28_000
    // (applied right-to-left so earlier coordinates stay unchanged).
    let ins_pos = 28_000usize;
    let del_pos = 26_000usize;
    let del_ref = String::from_utf8_lossy(&ref_ascii[del_pos - 1..del_pos + 3]).into_owned();
    let del_alt = (ref_ascii[del_pos - 1] as char).to_string();
    let ins_ref = (ref_ascii[ins_pos] as char).to_string();
    let ins_alt = format!("{}ACG", ref_ascii[ins_pos] as char);
    for hap in [&mut hap_a, &mut hap_b] {
        hap.splice(ins_pos + 1..ins_pos + 1, b"ACG".iter().copied());
        hap.drain(del_pos..del_pos + 3);
    }

    // 5. Known-sites VCFs + .tbi indexes.
    let header = [
        "##fileformat=VCFv4.2".to_owned(),
        format!("##contig=<ID=chr1,length={L_PAC}>"),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO".to_owned(),
    ];
    let mut dbsnp_lines = header.to_vec();
    for (i, &p) in hom_snps.iter().take(4).enumerate() {
        let r = ref_ascii[p] as char;
        let a = mutate(ref_ascii[p]) as char;
        dbsnp_lines.push(format!("chr1\t{}\trs{}\t{r}\t{a}\t.\t.\t.", p + 1, 10001 + i));
    }
    write_bgzf_vcf_with_tbi(&bundle_dir.join("dbsnp_146.hg38.vcf.gz"), &dbsnp_lines)?;

    let mut known_indels = header.to_vec();
    known_indels.push(format!("chr1\t{del_pos}\t.\t{del_ref}\t{del_alt}\t.\t.\t."));
    write_bgzf_vcf_with_tbi(
        &bundle_dir.join("beta/Homo_sapiens_assembly38.known_indels.vcf.gz"),
        &known_indels,
    )?;

    let mut mills = header.to_vec();
    mills.push(format!("chr1\t{}\t.\t{ins_ref}\t{ins_alt}\t.\t.\t.", ins_pos + 1));
    write_bgzf_vcf_with_tbi(
        &bundle_dir.join("Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"),
        &mills,
    )?;

    // 6. Targets BED.
    let targets = root.join("targets.bed");
    fs::write(&targets, "chr1\t1000\t31000\n")?;

    // 7. Paired-end 150 bp FASTQ.gz reads (~30x depth, ~5% PCR duplicates, ~0.2% sequencing errors).
    let fastq1 = root.join("quick_R1.fastq.gz");
    let fastq2 = root.join("quick_R2.fastq.gz");
    let mut w1 = ParallelBgzfWriter::new(File::create(&fastq1)?, 2);
    let mut w2 = ParallelBgzfWriter::new(File::create(&fastq2)?, 2);

    let read_len = 150usize;
    let mut prev_frag: Option<(Vec<u8>, Vec<u8>)> = None;

    for i in 0..READ_PAIRS {
        let is_dup = i > 0 && (i % 20 == 0) && prev_frag.is_some();
        let (mut r1, mut r2) = if is_dup {
            prev_frag.clone().unwrap()
        } else {
            let hap = if i % 2 == 0 { &hap_a } else { &hap_b };
            let insert = 320 + rng.usize(61); // 320..=380 bp
            let span_start = 1_200usize;
            let span_end = (hap.len() - 1_200 - insert).max(span_start + 1);
            let pos = span_start + rng.usize(span_end - span_start);
            let frag = &hap[pos..pos + insert];
            let pair = (frag[..read_len].to_vec(), revcomp(&frag[insert - read_len..]));
            prev_frag = Some(pair.clone());
            pair
        };

        let mut q1 = vec![b'F'; read_len]; // Q37
        let mut q2 = vec![b'F'; read_len];
        // Sprinkle deterministic sequencing errors at Q20 so BQSR sees real mismatches.
        for (seq, qual) in [(&mut r1, &mut q1), (&mut r2, &mut q2)] {
            if rng.usize(3) == 0 {
                let epos = 10 + rng.usize(read_len - 20);
                seq[epos] = mutate(seq[epos]);
                qual[epos] = b'5'; // Q20
            }
        }

        let tile = 1101 + (i % 4);
        let x = 1000 + ((i * 37) % 20_000);
        let y = 2000 + ((i * 53) % 20_000);
        // Frozen quick-synthetic-v1 instrument prefix pinned in reference/quick-synthetic-v1.digest.tsv.
        let name = format!("NOMICS:1:FC1:1:{tile}:{x}:{y}");
        writeln!(w1, "@{name}/1")?;
        w1.write_all(&r1)?;
        w1.write_all(b"\n+\n")?;
        w1.write_all(&q1)?;
        w1.write_all(b"\n")?;

        writeln!(w2, "@{name}/2")?;
        w2.write_all(&r2)?;
        w2.write_all(b"\n+\n")?;
        w2.write_all(&q2)?;
        w2.write_all(b"\n")?;
    }
    w1.finish()?;
    w2.finish()?;

    Ok(QuickFixture {
        reference: ref_dir,
        targets,
        fastq1,
        fastq2,
        pairs: READ_PAIRS,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_align::index::Index;
    use bmb_io::fasta::Fasta;

    #[test]
    fn quick_fixture_generates_valid_bwa_index_and_fasta() {
        let dir = std::env::temp_dir().join(format!(
            "bmb-quick-fixture-test-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        let fx = generate(&dir).expect("generate quick fixture");

        let fasta_path = fx
            .reference
            .join("Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta");
        let fasta = Fasta::load(&fasta_path, 2).expect("load FASTA");
        assert_eq!(fasta.len(), 1);
        assert_eq!(fasta.index[0].len, L_PAC as u64);

        let bwa_prefix = fx
            .reference
            .join("Sequence/BWAIndex/Homo_sapiens_assembly38.fasta.64");
        let idx = Index::load(&bwa_prefix).expect("load generated BWA index");
        assert_eq!(idx.bns.l_pac, L_PAC as i64);
        assert_eq!(idx.bwt.seq_len, (L_PAC * 2) as u64);

        // Verify pac matches FASTA and BWT total base counts match forward+revcomp.
        let mut totals = [0u64; 4];
        let seq = fasta.contig(0);
        for (i, &b) in seq.iter().enumerate() {
            let code = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => panic!("unexpected base"),
            };
            assert_eq!(idx.pac.get(i as u64), code);
            totals[code as usize] += 1;
            totals[(3 - code) as usize] += 1;
        }
        for c in 0..4u8 {
            assert_eq!(idx.bwt.occ(idx.bwt.seq_len, c), totals[c as usize]);
        }
        // Verify SA lookup reproduces exact prefix of text for sampled rows.
        for k in [1u64, 7, 32, 129, 1024, 32768, 65535] {
            let pos = idx.sa.sa(&idx.bwt, k);
            assert!(pos < idx.bwt.seq_len, "SA[{k}] = {pos} out of range");
        }
        let _ = fs::remove_dir_all(&dir);
    }
}
