use nomics_io::{
    bam::{self, BinRule, Header, Record, Reference, Value},
    bgzf::{BgzfWriter, Profile, Stored},
    gzip::GzReader,
    htsjdk_index,
};
use std::{
    fs::{self, File},
    io::{Read, Write},
    path::Path,
    process::Command,
};

#[test]
fn small_fixture_chain_matches_subcommands() {
    let status = Command::new("python3")
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../scripts/somatic_chain_fixture.py"
        ))
        .arg(env!("CARGO_BIN_EXE_nomics"))
        .status()
        .unwrap();
    assert!(status.success());
}

fn synthetic_seq(seed: u64, len: usize) -> Vec<u8> {
    let mut x = seed;
    (0..len)
        .map(|_| {
            x = x
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            b"ACGT"[((x >> 32) & 3) as usize]
        })
        .collect()
}

fn alt_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

fn write_bam(
    path: &Path,
    sample: &str,
    contigs: &[(&str, &[u8])],
    mut records: Vec<Record>,
) {
    records.sort_by_key(|r| (r.ref_id, r.pos));
    let mut header_text = format!("@HD\tVN:1.6\tSO:coordinate\n@RG\tID:rg1\tSM:{sample}\n");
    for (name, seq) in contigs {
        header_text.push_str(&format!("@SQ\tSN:{name}\tLN:{}\n", seq.len()));
    }
    let header = Header {
        text: header_text.into_bytes(),
        refs: contigs
            .iter()
            .map(|(name, seq)| Reference {
                name: name.as_bytes().to_vec(),
                len: seq.len() as u32,
            })
            .collect(),
    };
    let mut w = BgzfWriter::new(File::create(path).unwrap(), Stored, Profile::HTSJDK);
    header.write(&mut w).unwrap();
    let mut raw = Vec::new();
    for r in &records {
        raw.clear();
        r.encode(BinRule::Htsjdk, &mut raw).unwrap();
        bam::write_raw_record(&mut w, &raw).unwrap();
    }
    w.finish().unwrap();
    htsjdk_index::write_bai_htsjdk(path, &path.with_extension("bam.bai")).unwrap();
}

fn write_bgzf_vcf(path: &Path, text: &str) {
    let mut w = BgzfWriter::new(File::create(path).unwrap(), Stored, Profile::HTSJDK);
    w.write_all(text.as_bytes()).unwrap();
    w.finish().unwrap();
    let mut tbi = path.as_os_str().to_os_string();
    tbi.push(".tbi");
    htsjdk_index::write_tbi_htsjdk_vcf(path, Path::new(&tbi)).unwrap();
}

fn build_pair_reads(
    contigs: &[(&str, &[u8])],
    // (tid, 0-based pos, alt, every_n, phase, f1r2_only)
    mutations: &[(usize, usize, u8, usize, usize, bool)],
    prefix: &str,
) -> Vec<Record> {
    let read_len = 60usize;
    let insert = 180usize;
    let mut records = Vec::new();
    let mut id = 0u64;
    for (tid, (_, seq)) in contigs.iter().enumerate() {
        // Tile overlapping read pairs across [40..500] at ~24x depth.
        for rep in 0..4usize {
            let mut start = 40 + rep * 2;
            while start + insert <= seq.len() - 40 {
                let mate = start + insert - read_len;
                let make_seq = |s: usize, idx: usize, f1r2: bool| {
                    let mut out = seq[s..s + read_len].to_vec();
                    for &(m_tid, m_pos, m_alt, every, phase, f1r2_only) in mutations {
                        if m_tid == tid
                            && m_pos >= s
                            && m_pos < s + read_len
                            && (!f1r2_only || f1r2)
                            && (idx + phase).is_multiple_of(every)
                        {
                            out[m_pos - s] = m_alt;
                        }
                    }
                    out
                };
                id += 1;
                let rname = format!("{prefix}_{tid}_{id}").into_bytes();
                let f1r2 = id.is_multiple_of(2);
                let idx = id as usize;
                let (flag1, flag2) = if f1r2 {
                    (0x1 | 0x2 | 0x20 | 0x40, 0x1 | 0x2 | 0x10 | 0x80)
                } else {
                    (0x1 | 0x2 | 0x20 | 0x80, 0x1 | 0x2 | 0x10 | 0x40)
                };
                records.push(Record {
                    ref_id: tid as i32,
                    pos: start as i32,
                    mapq: 60,
                    flag: flag1,
                    next_ref_id: tid as i32,
                    next_pos: mate as i32,
                    tlen: insert as i32,
                    read_name: rname.clone(),
                    cigar: vec![(read_len as u32) << 4],
                    seq: make_seq(start, idx, f1r2),
                    qual: vec![35; read_len],
                    tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
                });
                records.push(Record {
                    ref_id: tid as i32,
                    pos: mate as i32,
                    mapq: 60,
                    flag: flag2,
                    next_ref_id: tid as i32,
                    next_pos: start as i32,
                    tlen: -(insert as i32),
                    read_name: rname,
                    cigar: vec![(read_len as u32) << 4],
                    seq: make_seq(mate, idx, f1r2),
                    qual: vec![35; read_len],
                    tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
                });
                start += 20;
            }
        }
    }
    records
}

fn read_gz_text(path: &Path) -> String {
    let mut s = String::new();
    GzReader::open(path).unwrap().read_to_string(&mut s).unwrap();
    s
}

fn read_tar_members(path: &Path) -> Vec<(String, Vec<u8>)> {
    let mut members = Vec::new();
    nomics_somatic::orientation::tar::read(path, |name, data| {
        members.push((name.to_owned(), data.to_vec()));
        Ok(())
    })
    .unwrap();
    members
}

fn list_files(root: &Path) -> std::collections::BTreeSet<String> {
    fn walk(base: &Path, dir: &Path, out: &mut std::collections::BTreeSet<String>) {
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                walk(base, &path, out);
            } else if path.is_file() {
                out.insert(
                    path.strip_prefix(base)
                        .unwrap()
                        .to_string_lossy()
                        .replace('\\', "/"),
                );
            }
        }
    }
    let mut out = std::collections::BTreeSet::new();
    walk(root, root, &mut out);
    out
}

#[test]
fn fused_somatic_chain_matches_keep_intermediates_bit_exact_with_no_work_dir() {
    let dir = std::env::temp_dir().join(format!(
        "nomics-somatic-fused-parity-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut s1 = synthetic_seq(0x1111_2222_3333_4444, 600);
    let mut s2 = synthetic_seq(0x5555_6666_7777_8888, 600);
    let mut s3 = synthetic_seq(0x9999_aaaa_bbbb_cccc, 600);
    // Plant shared `ACG` trinucleotide contexts across all three contigs so g0
    // (chr1+chr2) and g1 (chr3) both contribute distinct multi-alt F1R2 records
    // to the same context, making `--orientation-order` observably order-sensitive.
    for seq in [&mut s1, &mut s2, &mut s3] {
        for &pos in &[140usize, 180, 220, 290] {
            seq[pos - 1..=pos + 1].copy_from_slice(b"ACG");
        }
    }
    let contigs: Vec<(&str, &[u8])> = vec![("chr1", &s1), ("chr2", &s2), ("chr3", &s3)];

    // Write reference FASTA, .fai, and .dict.
    let ref_fa = dir.join("ref.fasta");
    {
        let mut fa = File::create(&ref_fa).unwrap();
        let mut fai = File::create(dir.join("ref.fasta.fai")).unwrap();
        let mut dict = File::create(dir.join("ref.dict")).unwrap();
        writeln!(dict, "@HD\tVN:1.6\tSO:unsorted").unwrap();
        let mut offset = 0u64;
        for (name, seq) in &contigs {
            let hdr = format!(">{name}\n");
            fa.write_all(hdr.as_bytes()).unwrap();
            offset += hdr.len() as u64;
            fa.write_all(seq).unwrap();
            fa.write_all(b"\n").unwrap();
            writeln!(
                fai,
                "{name}\t{}\t{offset}\t{}\t{}",
                seq.len(),
                seq.len(),
                seq.len() + 1
            )
            .unwrap();
            offset += seq.len() as u64 + 1;
            writeln!(dict, "@SQ\tSN:{name}\tLN:{}", seq.len()).unwrap();
        }
    }

    // Common germline het sites (for pileup summaries / contamination / segmentation)
    // plus somatic SNVs on every contig (chr1, chr2, chr3) so both interval groups emit calls.
    let mut normal_muts = Vec::new();
    let mut tumour_muts = Vec::new();
    let mut gnomad = String::from(
        "##fileformat=VCFv4.2\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n",
    );
    let mut pon = String::from("##fileformat=VCFv4.2\n");
    for (name, seq) in &contigs {
        let line = format!("##contig=<ID={name},length={}>\n", seq.len());
        gnomad.push_str(&line);
        pon.push_str(&line);
    }
    gnomad.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    pon.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");

    for (tid, (name, seq)) in contigs.iter().enumerate() {
        // Somatic SNV at 0-based position 250 (1-based 251): present in ~50% of tumour reads only.
        let som_pos = 250usize;
        tumour_muts.push((tid, som_pos, alt_base(seq[som_pos]), 2, 0, false));

        // Shared-context (`ACG`, ref='C') alt sites with distinct allele fractions
        // and strand biases between g0 (tid 0,1) and g1 (tid 2) to exercise
        // floating-point summation order in LearnReadOrientationModel.
        for &(pos, every, phase, f1r2_only) in match tid {
            0 => &[
                (140usize, 2usize, 0usize, true),
                (180, 3, 1, false),
                (220, 4, 2, true),
                (290, 5, 0, false),
            ][..],
            1 => &[
                (140, 3, 0, false),
                (180, 4, 1, true),
                (220, 2, 1, false),
                (290, 3, 2, true),
            ][..],
            _ => &[
                (140, 4, 0, false),
                (180, 2, 0, true),
                (220, 5, 1, false),
                (290, 2, 1, false),
            ][..],
        } {
            tumour_muts.push((tid, pos, b'T', every, phase, f1r2_only));
        }

        // Common germline SNP sites (AF in (0.01, 0.2)) for GetPileupSummaries + contamination.
        for (k, &pos) in [120usize, 160, 340, 380, 420].iter().enumerate() {
            let ref_b = seq[pos] as char;
            let alt_b = alt_base(seq[pos]);
            let af = if k % 2 == 0 { "0.08" } else { "0.14" };
            gnomad.push_str(&format!(
                "{name}\t{}\t.\t{ref_b}\t{}\t.\t.\tAF={af}\n",
                pos + 1,
                alt_b as char
            ));
            // Make some sites hom-alt and some het in both normal and tumour.
            if k % 2 == 0 {
                normal_muts.push((tid, pos, alt_b, 1, 0, false));
                tumour_muts.push((tid, pos, alt_b, 1, 0, false));
            } else {
                normal_muts.push((tid, pos, alt_b, 2, 0, false));
                tumour_muts.push((tid, pos, alt_b, 2, 0, false));
            }
        }
    }
    // Add one PoN entry far from the somatic calls so PoN lookup is exercised.
    pon.push_str(&format!(
        "chr1\t100\t.\t{}\t{}\t.\t.\t.\n",
        s1[99] as char,
        alt_base(s1[99]) as char
    ));

    let gnomad_vcf = dir.join("gnomad.vcf.gz");
    let pon_vcf = dir.join("pon.vcf.gz");
    write_bgzf_vcf(&gnomad_vcf, &gnomad);
    write_bgzf_vcf(&pon_vcf, &pon);

    let normal_bam = dir.join("normal.bam");
    let tumour_bam = dir.join("tumour.bam");
    write_bam(
        &normal_bam,
        "PAT_N",
        &contigs,
        build_pair_reads(&contigs, &normal_muts, "n"),
    );
    write_bam(
        &tumour_bam,
        "PAT_T",
        &contigs,
        build_pair_reads(&contigs, &tumour_muts, "t"),
    );

    // Group 0 covers chr1 + chr2 (multi-contig group); group 1 covers chr3.
    let g0 = dir.join("g0.bed");
    let g1 = dir.join("g1.bed");
    fs::write(&g0, "chr1\t80\t460\nchr2\t80\t460\n").unwrap();
    fs::write(&g1, "chr3\t80\t460\n").unwrap();

    let run_chain = |outdir: &Path, keep: bool, threads: usize, order: &str| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_nomics"));
        cmd.args([
            "somatic",
            "chain",
            "--tumour",
            tumour_bam.to_str().unwrap(),
            "--normal",
            normal_bam.to_str().unwrap(),
            "--reference",
            ref_fa.to_str().unwrap(),
            "--panel-of-normals",
            pon_vcf.to_str().unwrap(),
            "--germline-resource",
            gnomad_vcf.to_str().unwrap(),
            "--pileup-resource",
            gnomad_vcf.to_str().unwrap(),
            "--tumour-label",
            "T",
            "--normal-label",
            "N",
            "--intervals",
            g0.to_str().unwrap(),
            "--intervals",
            g1.to_str().unwrap(),
            "--orientation-order",
            order,
            "--threads",
            &threads.to_string(),
            "--outdir",
            outdir.to_str().unwrap(),
        ]);
        if keep {
            cmd.arg("--keep-intermediates");
        }
        let out = cmd.output().unwrap();
        assert!(
            out.status.success(),
            "chain (keep={keep}, threads={threads}, order={order}) failed:\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
    };

    let kept_par = dir.join("kept-par");
    let kept_ser = dir.join("kept-ser");
    let fused_par = dir.join("fused-par");
    let fused_ser = dir.join("fused-ser");
    let kept_fwd = dir.join("kept-fwd");
    let fused_fwd = dir.join("fused-fwd");

    run_chain(&kept_par, true, 4, "g1,g0");
    run_chain(&kept_ser, true, 1, "g1,g0");
    run_chain(&fused_par, false, 4, "g1,g0");
    run_chain(&fused_ser, false, 1, "g1,g0");
    run_chain(&kept_fwd, true, 4, "g0,g1");
    run_chain(&fused_fwd, false, 4, "g0,g1");

    let pair = "variant_calling/mutect2/T_vs_N/T_vs_N.mutect2";
    let exact_files: Vec<String> = vec![
        format!("{pair}.vcf.gz"),
        format!("{pair}.vcf.gz.stats"),
        format!("{pair}.contamination.table"),
        format!("{pair}.segmentation.table"),
        format!("{pair}.filtered.vcf.gz"),
        format!("{pair}.filtered.vcf.gz.filteringStats.tsv"),
        "variant_calling/mutect2/T/T.mutect2.pileups.table".into(),
        "variant_calling/mutect2/N/N.mutect2.pileups.table".into(),
    ];
    let priors_rel = format!("{pair}.artifactprior.tar.gz");
    let mut expected_published: std::collections::BTreeSet<String> =
        exact_files.iter().cloned().collect();
    expected_published.insert(priors_rel.clone());
    expected_published.insert("chain-timings.tsv".into());

    let mut expected_kept = expected_published.clone();
    for g in ["g0", "g1"] {
        for name in [
            format!("work/T_vs_N.mutect2.{g}.vcf.gz"),
            format!("work/T_vs_N.mutect2.{g}.vcf.gz.stats"),
            format!("work/T_vs_N.mutect2.{g}.f1r2.tar.gz"),
            format!("work/T.mutect2.{g}.pileups.table"),
            format!("work/N.mutect2.{g}.pileups.table"),
        ] {
            expected_kept.insert(name);
        }
    }

    // 1. Default fused mode must publish the exact expected file set with zero work/ dir.
    for fused in [&fused_par, &fused_ser, &fused_fwd] {
        assert!(!fused.join("work").exists());
        assert_eq!(list_files(fused), expected_published);
    }
    // 2. --keep-intermediates must keep the exact 5 per-group files per group and no .contigs/ dir.
    for kept in [&kept_par, &kept_ser, &kept_fwd] {
        assert!(kept.join("work").is_dir());
        assert!(!kept.join("work/.contigs").exists());
        assert_eq!(list_files(kept), expected_kept);
    }

    // 3. Confirm our synthetic fixture actually emitted somatic calls across all 3 contigs
    //    and populated pileup/contamination/segmentation tables.
    let filtered_text = read_gz_text(&fused_par.join(format!("{pair}.filtered.vcf.gz")));
    let call_lines: Vec<&str> = filtered_text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect();
    assert!(
        call_lines.len() >= 3,
        "expected >= 3 somatic calls across 3 contigs, got:\n{filtered_text}"
    );
    for chrom in ["chr1\t251\t", "chr2\t251\t", "chr3\t251\t"] {
        assert!(
            call_lines.iter().any(|l| l.starts_with(chrom)),
            "missing expected somatic call at {chrom} in:\n{filtered_text}"
        );
    }

    // 4. Every published artifact must match byte-for-byte across all four modes (order g1,g0).
    for other in [&kept_ser, &fused_par, &fused_ser] {
        for rel in &exact_files {
            assert_eq!(
                fs::read(kept_par.join(rel)).unwrap(),
                fs::read(other.join(rel)).unwrap(),
                "byte mismatch for {rel} between kept-par and {}",
                other.display()
            );
        }
        assert_eq!(
            read_tar_members(&kept_par.join(&priors_rel)),
            read_tar_members(&other.join(&priors_rel)),
            "orientation priors mismatch between kept-par and {}",
            other.display()
        );
    }

    // 5. Order-sensitive `--orientation-order` parity on the fused path:
    //    reversing `g1,g0` -> `g0,g1` must change the learned priors bytes on the
    //    fused path in exact lockstep with `--keep-intermediates` and standalone
    //    `somatic learn-read-orientation-model`.
    let rev_priors = read_tar_members(&fused_par.join(&priors_rel));
    let fwd_priors = read_tar_members(&fused_fwd.join(&priors_rel));
    assert_eq!(
        fwd_priors,
        read_tar_members(&kept_fwd.join(&priors_rel)),
        "fused forward orientation priors must match --keep-intermediates"
    );
    for rel in &exact_files {
        assert_eq!(
            fs::read(kept_fwd.join(rel)).unwrap(),
            fs::read(fused_fwd.join(rel)).unwrap(),
            "byte mismatch for {rel} between kept-fwd and fused-fwd"
        );
    }
    let standalone_fwd = dir.join("standalone-fwd.artifactprior.tar.gz");
    let status = Command::new(env!("CARGO_BIN_EXE_nomics"))
        .args([
            "somatic",
            "learn-read-orientation-model",
            "--input",
            kept_par
                .join("work/T_vs_N.mutect2.g0.f1r2.tar.gz")
                .to_str()
                .unwrap(),
            "--input",
            kept_par
                .join("work/T_vs_N.mutect2.g1.f1r2.tar.gz")
                .to_str()
                .unwrap(),
            "--output",
            standalone_fwd.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(status.success());
    assert_eq!(fwd_priors, read_tar_members(&standalone_fwd));
    assert_ne!(
        rev_priors, fwd_priors,
        "synthetic fixture must produce order-sensitive orientation priors so fused --orientation-order is genuinely exercised"
    );

    let _ = fs::remove_dir_all(&dir);
}
