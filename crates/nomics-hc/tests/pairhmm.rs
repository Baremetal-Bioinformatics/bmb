//! LoglessPairHMM port vs the reference jar (reference/oracle/hc/GatkPairHmm.java).
use std::io::{BufRead, BufReader};

use nomics_hc::pairhmm::PairHmm;
use nomics_io::gzip::GzReader;

fn quals(s: &str) -> Vec<u8> {
    s.split(',').map(|x| x.parse().unwrap()).collect()
}

#[test]
fn matches_gatk_jar() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/pairhmm.tsv.gz");
    let r = BufReader::new(GzReader::open(std::path::Path::new(path)).unwrap());
    let mut hmm = PairHmm::default();
    let (mut n, mut bad) = (0, 0);
    for line in r.lines() {
        let line = line.unwrap();
        let f: Vec<&str> = line.split(' ').collect();
        let got = hmm.log10_likelihood(
            f[0].as_bytes(),
            f[1].as_bytes(),
            &quals(f[2]),
            &quals(f[3]),
            &quals(f[4]),
            &quals(f[5]),
        );
        let want = u64::from_str_radix(f[6], 16).unwrap();
        n += 1;
        if got.to_bits() != want {
            bad += 1;
            if bad <= 5 {
                eprintln!(
                    "case {n}: got {got:e} want {:e} (hap {} read {})",
                    f64::from_bits(want),
                    f[0].len(),
                    f[1].len()
                );
            }
        }
    }
    assert_eq!(bad, 0, "{bad} of {n} differ");
    assert_eq!(n, 20006);
}

/// Exercise checkpoint reuse across identical haplotypes, prefix branches,
/// length groups and a final partial SIMD pass with shorter reads.
#[test]
fn shared_prefix_checkpoints_match_independent_pairs() {
    use nomics_hc::pairhmm_trie::{HmmRead, likelihoods};

    let haps: &[&[u8]] = &[b"ACGTA", b"ACGT", b"ACGTA", b"ACGTT", b"ACCAA", b"TTTTT"];
    let bases = b"ACNGTACGTTAC";
    let qual = [30; 12];
    let gap = [10; 12];
    let reads: Vec<_> = (1..=bases.len())
        .rev()
        .map(|len| HmmRead {
            bases: &bases[..len],
            quals: &qual[..len],
            ins: &qual[..len],
            del: &qual[..len],
            gcp: &gap[..len],
        })
        .collect();
    let actual = likelihoods(haps, &reads);
    let mut scalar = PairHmm::default();
    for (hap, values) in haps.iter().zip(actual) {
        for (read, value) in reads.iter().zip(values) {
            let expected =
                scalar.log10_likelihood(hap, read.bases, read.quals, read.ins, read.del, read.gcp);
            assert_eq!(value.to_bits(), expected.to_bits());
        }
    }
}

#[test]
fn large_alphabet_uses_bounded_row_cache() {
    use nomics_hc::pairhmm_trie::{HmmRead, likelihoods};

    let hap: Vec<u8> = (0..=255).collect();
    let bases = [b'N', 0, 255, 127];
    let qual = [32; 4];
    let gap = [10; 4];
    let read = HmmRead {
        bases: &bases,
        quals: &qual,
        ins: &qual,
        del: &qual,
        gcp: &gap,
    };
    let expected = PairHmm::default().log10_likelihood(&hap, &bases, &qual, &qual, &qual, &gap);
    assert_eq!(
        likelihoods(&[&hap], &[read])[0][0].to_bits(),
        expected.to_bits()
    );
}
