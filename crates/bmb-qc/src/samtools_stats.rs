//! samtools 1.24 `stats --threads 1 --reference REF INPUT` (BAM mode).
//! `--reference` is the global decoder option, NOT stats' `--ref-seq`.
//! Source audit and boundary quirks: docs/spec/qc-bam-stats.md.
mod report;
mod ring;
mod stats;

use bmb_io::{bam, bgzf::ParallelBgzfReader};
pub use stats::{Record, Stats};
use std::{
    fs::File,
    io::{self, BufReader},
    path::Path,
};

fn invalid(s: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, s)
}

const SEQ_CODES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// Synthesize the `NM` tag value as htslib 1.24's CRAM decoder computes it
/// (`cram_decode_seq` with `decode_md`) for a mapped record lacking `NM`:
///
/// - Within the contig (`rpos < reference.len()`), every aligned base (`M`/`=`/`X`)
///   counts as a mismatch when `read_base != ref_base` OR `read_base == 'N'`
///   (so `N`-on-`N` counts as a mismatch, whereas non-`N` IUPAC matches like
///   `R`-on-`R` do not).
/// - Aligned bases extending past the contig end are not counted as mismatches.
/// - Insertions (`I`) and deletions (`D`) add their CIGAR length; `N`/`S`/`H`/`P`
///   contribute 0.
fn synthesize_cram_nm(reference: &[u8], pos0: usize, packed: &[u8], cigar: &[u32]) -> i64 {
    let ref_len = reference.len();
    let mut nm = 0i64;
    let mut rpos = pos0;
    let mut spos = 0usize;
    for &c in cigar {
        let op = c & 0xf;
        let len = (c >> 4) as usize;
        match op {
            0 | 7 | 8 => {
                let cmp_len = len.min(ref_len.saturating_sub(rpos));
                for l in 0..cmp_len {
                    let b = packed[(spos + l) / 2];
                    let nib = if (spos + l).is_multiple_of(2) {
                        b >> 4
                    } else {
                        b & 0xf
                    };
                    let sb = SEQ_CODES[nib as usize];
                    let rb = reference[rpos + l].to_ascii_uppercase();
                    if sb != rb || sb == b'N' {
                        nm += 1;
                    }
                }
                rpos += len;
                spos += len;
            }
            1 => {
                nm += len as i64;
                spos += len;
            }
            2 => {
                nm += len as i64;
                rpos += len;
            }
            3 => rpos += len,
            4 => spos += len,
            _ => {}
        }
    }
    nm
}

impl Stats {
    /// Decode one raw BAM record (without its 4-byte `block_size`) and account
    /// for it, matching [`bam_stats`] byte-for-byte (including `CG` long-CIGAR
    /// promotion, `NM`, and barcode tags).
    pub fn add_raw_bam(&mut self, raw: &[u8]) -> io::Result<()> {
        self.add_raw_bam_inner(raw, None)
    }

    /// Like [`Stats::add_raw_bam`], but with htslib 1.24 CRAM-decoded semantics
    /// for a record encoded under sarek's CRAM profiles (`SarekMd`/`SarekRecal`):
    ///
    /// - Odd-length packed sequence padding nibbles are zeroed (as htslib's CRAM
    ///   decoder writes them, affecting `CHK`).
    /// - Mapped records lacking an `NM` tag receive the `NM` value htslib's CRAM
    ///   decoder synthesizes from `refs[tid]`, unless auxiliary tag `cF` has
    ///   bit `2` set (matching htslib 1.24 `cram/cram_decode.c`).
    pub fn add_raw_bam_as_cram(
        &mut self,
        raw: &[u8],
        refs: &[Option<&[u8]>],
    ) -> io::Result<()> {
        self.add_raw_bam_inner(raw, Some(refs))
    }

    fn add_raw_bam_inner(
        &mut self,
        raw: &[u8],
        cram_refs: Option<&[Option<&[u8]>]>,
    ) -> io::Result<()> {
        let v = bam::RecordView::new(raw)?;
        let quals = v
            .quals()
            .ok_or_else(|| invalid("truncated BAM sequence/qualities"))?;
        let mut cigar = std::mem::take(&mut self.cigar);
        let mut packed_scratch = std::mem::take(&mut self.packed_scratch);
        cigar.clear();
        cigar.extend(v.cigar());
        let res = (|| -> io::Result<()> {
            let mut nm = None;
            let mut cf_no_nm = false;
            let mut cg_seen = false;
            let mut barcode_seen = [false; 4];
            let mut barqual_seen = [false; 4];
            let mut barcode = [None; 4];
            let mut barqual = [None; 4];
            let mut aux = v.aux().ok_or_else(|| invalid("truncated BAM tags"))?;
            while aux.len() >= 3 {
                let tag = &aux[..2];
                let ty = aux[2];
                let b = &aux[3..];
                let len = (if ty == b'd' {
                    Some(8)
                } else {
                    bam::aux_value_len(ty, b)
                })
                .filter(|&n| n <= b.len())
                .ok_or_else(|| invalid("invalid BAM auxiliary field"))?;
                if tag == b"NM" && nm.is_none() {
                    nm = Some(match ty {
                        b'c' => b[0] as i8 as i64,
                        b'C' => b[0] as i64,
                        b's' => i16::from_le_bytes(b[..2].try_into().unwrap()) as i64,
                        b'S' => u16::from_le_bytes(b[..2].try_into().unwrap()) as i64,
                        b'i' => i32::from_le_bytes(b[..4].try_into().unwrap()) as i64,
                        b'I' => u32::from_le_bytes(b[..4].try_into().unwrap()) as i64,
                        _ => 0,
                    });
                }
                if tag == b"cF" {
                    let cf = match ty {
                        b'c' => Some(b[0] as i8 as i64),
                        b'C' => Some(b[0] as i64),
                        b's' => Some(i16::from_le_bytes(b[..2].try_into().unwrap()) as i64),
                        b'S' => Some(u16::from_le_bytes(b[..2].try_into().unwrap()) as i64),
                        b'i' => Some(i32::from_le_bytes(b[..4].try_into().unwrap()) as i64),
                        b'I' => Some(u32::from_le_bytes(b[..4].try_into().unwrap()) as i64),
                        _ => None,
                    };
                    if let Some(cf) = cf {
                        cf_no_nm |= (cf & 2) != 0;
                    }
                }
                if tag == b"CG"
                    && !cg_seen
                    && v.ref_id() >= 0
                    && v.pos() >= 0
                    && ty == b'B'
                    && matches!(b[0], b'I' | b'i')
                    && cigar.first().copied() == Some((v.len() as u32) << 4 | 4)
                {
                    let n = u32::from_le_bytes(b[1..5].try_into().unwrap()) as usize;
                    if n >= cigar.len() && n < (1 << 29) {
                        cigar.clear();
                        cigar.extend(
                            b[5..len]
                                .as_chunks::<4>()
                                .0
                                .iter()
                                .map(|s| u32::from_le_bytes(*s)),
                        );
                    }
                }
                if tag == b"CG" {
                    cg_seen = true;
                }
                for (i, (bt, qt)) in [
                    (b"BC", b"QT"),
                    (b"CR", b"CY"),
                    (b"OX", b"BZ"),
                    (b"RX", b"QX"),
                ]
                .iter()
                .enumerate()
                {
                    if tag == *bt && !barcode_seen[i] {
                        barcode_seen[i] = true;
                        if matches!(ty, b'Z' | b'H') {
                            barcode[i] = Some(&b[..len - 1]);
                        }
                    }
                    if tag == *qt && !barqual_seen[i] {
                        barqual_seen[i] = true;
                        if matches!(ty, b'Z' | b'H') {
                            barqual[i] = Some(&b[..len - 1]);
                        }
                    }
                }
                aux = &b[len..];
            }
            if v.flag() & 4 == 0 && !v.is_empty() && !cigar.is_empty() {
                let consumed: u64 = cigar
                    .iter()
                    .filter(|c| matches!(**c & 15, 0 | 1 | 4 | 7 | 8))
                    .map(|c| (c >> 4) as u64)
                    .sum();
                if consumed != v.len() as u64 {
                    return Err(invalid("CIGAR and query sequence lengths differ"));
                }
            }
            if raw[8] == 0 {
                return Err(invalid("empty BAM qname field"));
            }
            let name = &raw[32..32 + raw[8] as usize];
            let name = name.split(|&b| b == 0).next().unwrap_or_default();
            let end = v.aux_offset() - v.len();
            let raw_packed = &raw[end - v.len().div_ceil(2)..end];
            let packed = if let Some(refs) = cram_refs {
                if nm.is_none()
                    && !cf_no_nm
                    && v.flag() & 4 == 0
                    && !v.is_empty()
                    && v.ref_id() >= 0
                    && v.pos() >= 0
                {
                    let reference = refs
                        .get(v.ref_id() as usize)
                        .copied()
                        .flatten()
                        .ok_or_else(|| {
                            invalid("CRAM stats: reference contig missing from FASTA")
                        })?;
                    nm = Some(synthesize_cram_nm(
                        reference,
                        v.pos() as usize,
                        raw_packed,
                        &cigar,
                    ));
                }
                if v.len() % 2 == 1 && (raw_packed[raw_packed.len() - 1] & 0x0f) != 0 {
                    packed_scratch.clear();
                    packed_scratch.extend_from_slice(raw_packed);
                    *packed_scratch.last_mut().unwrap() &= 0xf0;
                    packed_scratch.as_slice()
                } else {
                    raw_packed
                }
            } else {
                raw_packed
            };
            self.add(&Record {
                name,
                packed,
                quals,
                cigar: &cigar,
                tid: v.ref_id(),
                pos: v.pos() as i64,
                mate_tid: v.mate_ref_id(),
                mate_pos: v.mate_pos() as i64,
                tlen: v.tlen() as i64,
                flag: v.flag(),
                mapq: v.mapq(),
                nm,
                barcode,
                barqual,
            })
        })();
        self.cigar = cigar;
        self.packed_scratch = packed_scratch;
        res
    }
}

/// Stream BAM through bmb-io. The reference is only a provenance name in
/// this BAM command; upstream never opens it (unlike `stats -r`).
pub fn bam_stats(
    bam_path: &Path,
    reference: &Path,
    out: &Path,
    input_name: Option<&str>,
    reference_name: Option<&str>,
) -> io::Result<()> {
    let basename = |p: &Path| {
        p.file_name()
            .and_then(|s| s.to_str())
            .map(str::to_owned)
            .ok_or_else(|| invalid("input basename is not UTF-8"))
    };
    let input_name = input_name
        .map(str::to_owned)
        .map(Ok)
        .unwrap_or_else(|| basename(bam_path))?;
    let reference_name = reference_name
        .map(str::to_owned)
        .map(Ok)
        .unwrap_or_else(|| basename(reference))?;
    let file = BufReader::with_capacity(1 << 20, File::open(bam_path)?);
    let mut reader = ParallelBgzfReader::new(file, 2);
    let _header = bam::Header::read(&mut reader)?;
    let mut stats = Stats::new();
    let mut raw = Vec::new();
    while bam::read_raw_record(&mut reader, &mut raw)? {
        stats.add_raw_bam(&raw)?;
    }
    let text = stats.render(&input_name, &reference_name)?;
    std::fs::write(out, text)
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_io::{
        bam::{ArrayValue, BinRule, IntType, Value},
        bgzf::{BgzfWriter, Profile, Stored},
    };
    use std::io::Write;
    #[test]
    fn without_duplicates_matches_the_records_before_marking() {
        let flags = [0x43, 0x93, 0x443, 0x493, 0x543, 0xc43, 0x643, 0x445, 0x400, 0];
        let stats = |clear: u16| {
            let mut stats = Stats::new();
            let mut shares = [Stats::new(), Stats::new()];
            let mut ordered = Stats::new();
            let mut flagstat = crate::samtools_flagstat::Flagstat::new();
            for (i, flag) in flags.into_iter().enumerate() {
                let flag = flag & !clear;
                let mapq = [60, 3][i % 2];
                flagstat.add(flag, 0, 0, mapq);
                let quals = vec![30 + i as u8; 4 + 80 * i];
                let packed: Vec<u8> = (0..quals.len().div_ceil(2)).map(|j| [0x12, 0x48][j % 2]).collect();
                let record = Record {
                    name: b"read",
                    packed: &packed,
                    quals: &quals,
                    cigar: &[(quals.len() as u32) << 4],
                    tid: 0,
                    pos: i as i64,
                    mate_tid: 0,
                    mate_pos: 20,
                    tlen: 24,
                    flag,
                    mapq,
                    nm: Some(0),
                    barcode: [None; 4],
                    barqual: [None; 4],
                };
                stats.add(&record).unwrap();
                ordered.add_ordered(&record).unwrap();
                shares[i % 2].add_counts(&record).unwrap();
            }
            // Reads longer than 300 bases grow the buffers in both parts.
            for share in &shares {
                ordered.merge_counts(share);
            }
            let text = |stats: &Stats| stats.clone().render("in.bam", "ref.fa").unwrap();
            assert_eq!(text(&ordered), text(&stats));
            (stats, flagstat)
        };
        let render = |stats: Stats| stats.render("in.bam", "ref.fa").unwrap();
        let (marked, marked_flagstat) = stats(0);
        let (before, before_flagstat) = stats(0x400);
        assert_eq!(marked_flagstat.without_duplicates(), before_flagstat);
        assert_eq!(render(marked.without_duplicates()), render(before.clone()));
        assert_eq!(render(before.without_duplicates()), render(before.clone()));
        assert_ne!(render(marked), render(before));
    }

    #[test]
    fn bam_adapter_promotes_cg_and_keeps_packed_padding_without_loading_reference() {
        let dir = std::env::temp_dir().join(format!("bmb-bam-adapter-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("physical.bam");
        let output = dir.join("out.stats");
        let mut stream = Vec::new();
        bam::Header {
            text: b"@HD\tVN:1.6\n@RG\tID:a\n@RG\tID:b\n".to_vec(),
            refs: vec![
                bam::Reference {
                    name: b"one".to_vec(),
                    len: 1000,
                },
                bam::Reference {
                    name: b"unused".to_vec(),
                    len: 1000,
                },
            ],
        }
        .write(&mut stream)
        .unwrap();
        let mut r = bam::Record {
            ref_id: 0,
            pos: 10,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"read".to_vec(),
            cigar: vec![52, 51],
            seq: b"ACG".to_vec(),
            qual: vec![255; 3],
            tags: vec![
                (*b"RG", Value::String(b"a".to_vec())),
                (
                    *b"CG",
                    Value::Array(ArrayValue::Int(IntType::U32, vec![16, 16, 16])),
                ),
                (*b"NM", Value::Int(IntType::U8, 2)),
            ],
        };
        let mut raw_records = Vec::new();
        let mut raw = Vec::new();
        r.encode(BinRule::Sam, &mut raw).unwrap();
        let v = bam::RecordView::new(&raw).unwrap();
        let end = v.aux_offset() - v.len();
        raw[end - 1] |= 0xf; // nonzero padding nibble participates in CHK.
        let packed_crc = bmb_io::crc32::crc32(&raw[end - 2..end]);
        bam::write_raw_record(&mut stream, &raw).unwrap();
        raw_records.push(raw.clone());
        r.pos = 20;
        r.tags = vec![(*b"RG", Value::String(b"b".to_vec()))];
        r.cigar = vec![48];
        raw.clear();
        r.encode(BinRule::Sam, &mut raw).unwrap();
        bam::write_raw_record(&mut stream, &raw).unwrap();
        raw_records.push(raw);
        let mut writer = BgzfWriter::new(Vec::new(), Stored, Profile::HTSJDK);
        writer.write_all(&stream).unwrap();
        std::fs::write(&input, writer.finish().unwrap()).unwrap();
        bam_stats(
            &input,
            &dir.join("nonexistent.fasta"),
            &output,
            Some("logical.bam"),
            Some("logical.fa"),
        )
        .unwrap();
        let text = std::fs::read_to_string(output).unwrap();
        let mut streamed = Stats::new();
        for rec in &raw_records {
            streamed.add_raw_bam(rec).unwrap();
        }
        assert_eq!(streamed.render("logical.bam", "logical.fa").unwrap(), text);
        assert!(text.contains("--reference logical.fa logical.bam\n"));
        assert!(text.contains("SN\tsequences:\t2\n"));
        assert!(text.contains("SN\tmismatches:\t2\t"));
        assert!(text.contains("SN\tbases mapped (cigar):\t6\t"));
        let expected = packed_crc.wrapping_add(bmb_io::crc32::crc32(&[0x12, 0x40]));
        assert_eq!(
            text.lines()
                .find(|s| s.starts_with("CHK\t"))
                .unwrap()
                .split('\t')
                .nth(2)
                .unwrap(),
            format!("{expected:08x}")
        );
        assert!(!text.contains("MPC\t"));
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn cram_mode_synthesizes_nm_and_normalizes_padding_matching_cram_decode() {
        use bmb_io::cram::{CramOptions, TagMode, write_cram};
        use bmb_io::fasta::Fasta;

        let dir = std::env::temp_dir().join(format!(
            "bmb-cram-stats-parity-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let ref_seq = b"acgtACGTNNNNACGTACGT";
        let fa_path = dir.join("ref.fa");
        let fai_path = dir.join("ref.fa.fai");
        std::fs::write(&fa_path, format!(">chr1\n{}\n", std::str::from_utf8(ref_seq).unwrap()))
            .unwrap();
        std::fs::write(&fai_path, format!("chr1\t{}\t6\t{}\t{}\n", ref_seq.len(), ref_seq.len(), ref_seq.len() + 1)).unwrap();
        let fasta = Fasta::load(&fa_path, 1).unwrap();

        let header = bam::Header {
            text: format!(
                "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{}\n@RG\tID:rg1\n",
                ref_seq.len()
            )
            .into_bytes(),
            refs: vec![bam::Reference {
                name: b"chr1".to_vec(),
                len: ref_seq.len() as u32,
            }],
        };

        let encode = |r: &bam::Record| {
            let mut raw = Vec::new();
            r.encode(BinRule::Sam, &mut raw).unwrap();
            raw
        };

        // 1. Mapped odd-length read with 1 mismatch, MISSING NM, and nonzero padding nibble.
        let mut r1 = encode(&bam::Record {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r1_missing_nm".to_vec(),
            cigar: vec![5 << 4], // 5M: ATGTA vs ACGTA -> 1 mismatch
            seq: b"ATGTA".to_vec(),
            qual: vec![30; 5],
            tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
        });
        {
            let v = bam::RecordView::new(&r1).unwrap();
            let end = v.aux_offset() - v.len();
            r1[end - 1] |= 0x0f; // nonzero odd padding nibble: BAM keeps it, CRAM zeros it
        }
        // 2. Mapped N-on-N read WITHOUT NM -> CRAM decode synthesizes NM:i:4.
        let r2 = encode(&bam::Record {
            ref_id: 0,
            pos: 8,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r2_nn_missing_nm".to_vec(),
            cigar: vec![4 << 4],
            seq: b"NNNN".to_vec(),
            qual: vec![30; 4],
            tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
        });
        // 3. Mapped N-on-N read WITH explicit NM:i:0 -> preserved verbatim through CRAM.
        let r3 = encode(&bam::Record {
            ref_id: 0,
            pos: 8,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r3_nn_explicit_nm".to_vec(),
            cigar: vec![4 << 4],
            seq: b"NNNN".to_vec(),
            qual: vec![30; 4],
            tags: vec![
                (*b"RG", Value::String(b"rg1".to_vec())),
                (*b"NM", Value::Int(IntType::U8, 0)),
            ],
        });
        // 4. Mapped read with explicit non-matching NM:i:7 -> preserved verbatim through CRAM.
        let r4 = encode(&bam::Record {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r4_explicit_nm7".to_vec(),
            cigar: vec![5 << 4],
            seq: b"ATGTA".to_vec(),
            qual: vec![30; 5],
            tags: vec![
                (*b"RG", Value::String(b"rg1".to_vec())),
                (*b"NM", Value::Int(IntType::U8, 7)),
            ],
        });
        // 5. Mapped read with 2M2I2D2M (AC vs AC, 2I=+2, 2D=+2, AC vs GG=+2 -> NM=6), missing NM.
        let r5 = encode(&bam::Record {
            ref_id: 0,
            pos: 0,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r5_indel_missing_nm".to_vec(),
            cigar: vec![2 << 4, (2 << 4) | 1, (2 << 4) | 2, 2 << 4],
            seq: b"ACGGGG".to_vec(),
            qual: vec![30; 6],
            tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
        });
        // 6. Mapped read extending past contig end (pos 18, 4M -> GT + 2 past end), missing NM -> NM=0.
        let r6 = encode(&bam::Record {
            ref_id: 0,
            pos: 18,
            mapq: 60,
            flag: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r6_past_end".to_vec(),
            cigar: vec![4 << 4],
            seq: b"GTAA".to_vec(),
            qual: vec![30; 4],
            tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
        });
        // 7. Unmapped read without NM -> NM stays None (0).
        let r7 = encode(&bam::Record {
            ref_id: -1,
            pos: -1,
            mapq: 0,
            flag: 4,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r7_unmapped".to_vec(),
            cigar: vec![],
            seq: b"ACGT".to_vec(),
            qual: vec![30; 4],
            tags: vec![(*b"RG", Value::String(b"rg1".to_vec()))],
        });

        // Coordinate-sorted order.
        let raw_records = vec![r1, r4, r5, r2, r3, r6, r7];

        // Encode a real CRAM with SarekMd TagMode::Htslib.
        let cram_path = dir.join("sample.md.cram");
        let opts = CramOptions {
            tags: TagMode::Htslib,
            ..CramOptions::default()
        };
        let cram_file = File::create(&cram_path).unwrap();
        write_cram(cram_file, &header, &fasta, &opts, |sink| {
            for rec in &raw_records {
                sink.push(rec)?;
            }
            Ok(())
        })
        .unwrap();

        let refs: Vec<Option<&[u8]>> = header
            .refs
            .iter()
            .map(|r| {
                fasta
                    .index_of(&String::from_utf8_lossy(&r.name))
                    .map(|i| fasta.contig(i))
            })
            .collect();
        let mut cram_stats = Stats::new();
        let mut bam_only_stats = Stats::new();
        for rec in &raw_records {
            cram_stats.add_raw_bam_as_cram(rec, &refs).unwrap();
            bam_only_stats.add_raw_bam(rec).unwrap();
        }
        let cram_text = cram_stats.render("sample.md.cram", "ref.fa").unwrap();
        let bam_text = bam_only_stats.render("sample.md.bam", "ref.fa").unwrap();

        // Expected mismatches: BAM sees only explicit NM (0 + 7 = 7), while CRAM
        // synthesizes NM on missing mapped reads (1 + 4 + 0 + 7 + 6 + 0 = 18).
        assert!(bam_text.contains("SN\tmismatches:\t7\t"));
        assert!(cram_text.contains("SN\tmismatches:\t18\t"));
        assert!(cram_text.contains("--reference ref.fa sample.md.cram\n"));
        // CHK sequence checksum differs because BAM preserved the nonzero odd padding nibble
        // whereas CRAM decode zeroes it.
        assert_ne!(
            bam_text.lines().find(|l| l.starts_with("CHK\t")).unwrap(),
            cram_text.lines().find(|l| l.starts_with("CHK\t")).unwrap(),
        );

        // If `samtools` is available in PATH, decode the real CRAM back to BAM via htslib
        // and prove byte-for-byte identical `samtools stats` output. Only skip when the
        // `samtools` binary itself is absent (`NotFound`); nonzero exits must fail loudly.
        match std::process::Command::new("samtools")
            .args([
                "view",
                "-b",
                "-T",
                fa_path.to_str().unwrap(),
                "-o",
                dir.join("decoded.bam").to_str().unwrap(),
                cram_path.to_str().unwrap(),
            ])
            .output()
        {
            Ok(out) => {
                assert!(
                    out.status.success(),
                    "samtools view failed ({}): {}",
                    out.status,
                    String::from_utf8_lossy(&out.stderr)
                );
                let decoded_stats_path = dir.join("decoded.cram.stats");
                bam_stats(
                    &dir.join("decoded.bam"),
                    &fa_path,
                    &decoded_stats_path,
                    Some("sample.md.cram"),
                    Some("ref.fa"),
                )
                .unwrap();
                let decoded_text = std::fs::read_to_string(&decoded_stats_path).unwrap();
                assert_eq!(
                    cram_text, decoded_text,
                    "in-flight CRAM stats must match htslib CRAM-decoded stats byte for byte"
                );
            }
            Err(e) if e.kind() == io::ErrorKind::NotFound => {}
            Err(e) => panic!("failed to run samtools: {e}"),
        }

        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn cram_stats_respects_cf_no_nm_flag() {
        let ref_seq = b"ACGTACGT";
        let refs: [Option<&[u8]>; 1] = [Some(ref_seq.as_slice())];
        let make_rec = |name: &[u8], cf: u8| {
            let mut raw = Vec::new();
            bam::Record {
                ref_id: 0,
                pos: 0,
                mapq: 60,
                flag: 0,
                next_ref_id: -1,
                next_pos: -1,
                tlen: 0,
                read_name: name.to_vec(),
                cigar: vec![8 << 4],
                seq: b"TTTTTTTT".to_vec(), // 6 mismatches vs ACGTACGT
                qual: vec![30; 8],
                tags: vec![(*b"cF", Value::Int(IntType::U8, cf as i64))],
            }
            .encode(BinRule::Sam, &mut raw)
            .unwrap();
            raw
        };

        // cF:C:2 (suppress NM) and cF:C:3 (suppress MD+NM) must synthesize 0 mismatches.
        for cf in [2u8, 3u8] {
            let mut stats = Stats::new();
            stats.add_raw_bam_as_cram(&make_rec(b"r_no_nm", cf), &refs).unwrap();
            let text = stats.render("sample.cram", "ref.fa").unwrap();
            assert!(
                text.contains("SN\tmismatches:\t0\t"),
                "cF:C:{cf} should suppress NM synthesis, got:\n{text}"
            );
        }

        // cF:C:1 (suppress MD only, bit 2 clear) still synthesizes NM (6 mismatches).
        let mut stats = Stats::new();
        stats.add_raw_bam_as_cram(&make_rec(b"r_no_md_only", 1), &refs).unwrap();
        let text = stats.render("sample.cram", "ref.fa").unwrap();
        assert!(
            text.contains("SN\tmismatches:\t6\t"),
            "cF:C:1 should still synthesize NM, got:\n{text}"
        );
    }
}
