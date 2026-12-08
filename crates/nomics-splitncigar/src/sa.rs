//! Exact port of GATK 4.6.2.0 `SATagBuilder` and `SplitNCigarReads.repairSupplementaryTags`,
//! plus htsjdk `SAMBinaryTagAndValue` tag key sorting.

use nomics_io::bam::{Header, Record};

use crate::cigar::{format_cigar_into, get_string_tag, set_string_tag, start_1, write_u32_ascii};

const FLAG_REVERSE: u16 = 0x10;
const FLAG_SUPPLEMENTARY: u16 = 0x800;

/// Tags removed by `SplitNCigarReads.TAGS_TO_REMOVE`.
const TAGS_TO_REMOVE: [[u8; 2]; 3] = [*b"NM", *b"MD", *b"NH"];

#[derive(Clone, Debug)]
struct SaEntry {
    formatted: Vec<u8>,
}

impl SaEntry {
    fn from_existing(part: &[u8]) -> Self {
        let mut formatted = Vec::with_capacity(part.len() + 1);
        formatted.extend_from_slice(part);
        formatted.push(b';');
        Self { formatted }
    }

    fn from_read(rec: &Record, header: &Header) -> Self {
        let contig: &[u8] = if rec.ref_id >= 0 {
            header
                .refs
                .get(rec.ref_id as usize)
                .map(|r| r.name.as_slice())
                .unwrap_or(b"*")
        } else {
            b"*"
        };
        let pos = start_1(rec);
        let strand = if rec.flag & FLAG_REVERSE != 0 {
            b'-'
        } else {
            b'+'
        };
        let nm: &[u8] = get_string_tag(rec, b"NM").unwrap_or(b"*");

        let mut formatted = Vec::with_capacity(contig.len() + 32);
        formatted.extend_from_slice(contig);
        formatted.push(b',');
        if pos >= 0 {
            write_u32_ascii(pos as u32, &mut formatted);
        } else {
            formatted.push(b'-');
            write_u32_ascii(pos.unsigned_abs(), &mut formatted);
        }
        formatted.push(b',');
        formatted.push(strand);
        formatted.push(b',');
        format_cigar_into(&rec.cigar, &mut formatted);
        formatted.push(b',');
        write_u32_ascii(rec.mapq as u32, &mut formatted);
        formatted.push(b',');
        formatted.extend_from_slice(nm);
        formatted.push(b';');
        Self { formatted }
    }
}

struct SaBuilder {
    entries: Vec<SaEntry>,
    this_entry: SaEntry,
    is_primary: bool,
}

impl SaBuilder {
    fn new(rec: &Record, header: &Header) -> Self {
        let mut entries = Vec::new();
        if let Some(existing) = get_string_tag(rec, b"SA") {
            // Java `String.split(";")` drops trailing empty strings after final `;`.
            for part in existing.split(|&b| b == b';') {
                if !part.is_empty() {
                    entries.push(SaEntry::from_existing(part));
                }
            }
        }
        Self {
            entries,
            this_entry: SaEntry::from_read(rec, header),
            is_primary: (rec.flag & FLAG_SUPPLEMENTARY) == 0,
        }
    }

    fn add_tag(&mut self, other_is_primary: bool, other_entry: &SaEntry) {
        if other_is_primary {
            self.entries.insert(0, other_entry.clone());
        } else {
            self.entries.push(other_entry.clone());
        }
    }

    fn apply(self, rec: &mut Record) {
        if self.entries.is_empty() {
            return;
        }
        let total: usize = self.entries.iter().map(|e| e.formatted.len()).sum();
        let mut buf = Vec::with_capacity(total);
        for e in self.entries {
            buf.extend_from_slice(&e.formatted);
        }
        set_string_tag(rec, *b"SA", buf);
    }
}

/// Exact port of `SplitNCigarReads.repairSupplementaryTags(readFamily, header)`.
pub fn repair_supplementary_tags(family: &mut [Record], header: &Header) {
    for rec in family.iter_mut() {
        rec.tags.retain(|(t, _)| !TAGS_TO_REMOVE.contains(t));
    }
    if family.len() <= 1 {
        return;
    }

    // Mark group[1..] as supplementary; group[0] retains its original supplementary bit.
    for rec in &mut family[1..] {
        rec.flag |= FLAG_SUPPLEMENTARY;
    }

    let mut builders: Vec<SaBuilder> = family
        .iter()
        .map(|rec| SaBuilder::new(rec, header))
        .collect();

    let n = builders.len();
    for i in 0..n {
        for j in 0..n {
            if i != j {
                let other_primary = builders[j].is_primary;
                let other_entry = builders[j].this_entry.clone();
                builders[i].add_tag(other_primary, &other_entry);
            }
        }
    }

    for (rec, builder) in family.iter_mut().zip(builders) {
        builder.apply(rec);
    }
}

/// htsjdk `SAMTagUtil.makeBinaryTag`: `(second_byte << 8) | first_byte`.
#[inline]
pub fn htsjdk_tag_key(tag: &[u8; 2]) -> u16 {
    ((tag[1] as u16) << 8) | (tag[0] as u16)
}

/// Sort tags in htsjdk's `SAMBinaryTagAndValue` order.
pub fn sort_tags_htsjdk(rec: &mut Record) {
    rec.tags.sort_by_key(|(t, _)| htsjdk_tag_key(t));
}

/// htsjdk's BAM attribute decoder replaces any earlier tag with the same name.
pub(crate) fn canonicalize_input_tags(rec: &mut Record) {
    sort_tags_htsjdk(rec);
    rec.tags.dedup_by(|later, earlier| {
        if later.0 != earlier.0 {
            return false;
        }
        std::mem::swap(later, earlier);
        true
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cigar::parse_cigar_str;
    use nomics_io::bam::{Reference, Value};

    #[test]
    fn duplicate_input_tags_keep_the_last_value() {
        let mut record = mk(1, "10M", 0);
        record.tags = vec![
            (*b"MC", Value::String(b"5M".to_vec())),
            (*b"RG", Value::String(b"first".to_vec())),
            (*b"MC", Value::String(b"8M".to_vec())),
            (*b"MC", Value::String(b"10M".to_vec())),
        ];
        canonicalize_input_tags(&mut record);
        assert_eq!(record.tags, [
            (*b"MC", Value::String(b"10M".to_vec())),
            (*b"RG", Value::String(b"first".to_vec())),
        ]);
    }

    fn test_header() -> Header {
        Header {
            text: Vec::new(),
            refs: vec![Reference {
                name: b"chr1".to_vec(),
                len: 100_000,
            }],
        }
    }

    fn mk(pos_1: i32, cigar: &str, flag: u16) -> Record {
        Record {
            ref_id: 0,
            pos: pos_1 - 1,
            mapq: 60,
            flag,
            cigar: parse_cigar_str(cigar.as_bytes()).unwrap(),
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            read_name: b"r1".to_vec(),
            seq: vec![b'A'; 10],
            qual: vec![30; 10],
            tags: vec![
                (*b"NM", Value::Int(nomics_io::bam::IntType::U8, 1)),
                (*b"NH", Value::Int(nomics_io::bam::IntType::U8, 1)),
                (*b"MD", Value::String(b"10".to_vec())),
                (*b"RG", Value::String(b"S1".to_vec())),
            ],
        }
    }

    #[test]
    fn three_way_split_sets_sa_tags_and_strips_nm_md_nh() {
        let header = test_header();
        let mut fam = vec![
            mk(100, "4M6S", 0),
            mk(200, "4S3M3S", 0),
            mk(300, "7S3M", 0),
        ];
        repair_supplementary_tags(&mut fam, &header);

        assert_eq!(fam[0].flag & FLAG_SUPPLEMENTARY, 0);
        assert_ne!(fam[1].flag & FLAG_SUPPLEMENTARY, 0);
        assert_ne!(fam[2].flag & FLAG_SUPPLEMENTARY, 0);

        for rec in &fam {
            assert!(rec.tags.iter().all(|(t, _)| !TAGS_TO_REMOVE.contains(t)));
        }

        assert_eq!(
            get_string_tag(&fam[0], b"SA").unwrap(),
            b"chr1,200,+,4S3M3S,60,*;chr1,300,+,7S3M,60,*;"
        );
        assert_eq!(
            get_string_tag(&fam[1], b"SA").unwrap(),
            b"chr1,100,+,4M6S,60,*;chr1,300,+,7S3M,60,*;"
        );
        assert_eq!(
            get_string_tag(&fam[2], b"SA").unwrap(),
            b"chr1,100,+,4M6S,60,*;chr1,200,+,4S3M3S,60,*;"
        );
    }
}
