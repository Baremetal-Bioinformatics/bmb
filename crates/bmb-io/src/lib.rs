//! Bioinformatics file formats, written from the specs (SAMv1, VCFv4.2, BGZF,
//! CRAMv3).
//!
//! Byte-identical BAM/VCF output is a gate, so the encoders must reproduce the
//! reference writers exactly, including BGZF block boundaries, deflate level and
//! implementation, header text and tag order. BAMs are gated on records and the
//! uncompressed stream, so by default they keep htsjdk's block boundaries but
//! use a faster deflater (`bgzf::BamCompression`); htsjdk's exact bytes stay
//! available with `BMB_BAM_COMPRESSION=htsjdk`. Normalizations allowed by
//! `docs/GATES.md` (e.g. `@PG`, `@SQ UR:` paths) are applied by `bmb-gate`,
//! never by the writers.

pub mod bam;
pub mod bam_query;
pub mod bamstream;
pub mod bgzf;
pub mod cram;
pub mod crc32;
pub mod deflate;
pub mod fasta;
pub mod gzip;
pub mod htsjdk_index;
pub mod inflate;
pub mod samtools_bai;
pub mod spill;
pub mod tabix;
pub mod vcf;
pub mod zip;

#[cfg(test)]
mod read_ahead_tests {
    use std::io::{self, Read};
    use std::sync::mpsc::{self, Receiver, Sender};
    use std::time::Duration;

    pub(crate) struct BlockedRead {
        entered: Sender<()>,
        release: Receiver<()>,
    }

    impl Read for BlockedRead {
        fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
            let _ = self.entered.send(());
            // Block indefinitely until the test releases the gate for cleanup.
            let _ = self.release.recv();
            Ok(0)
        }
    }

    pub(crate) fn assert_drop_while_read_is_blocked<T: Send + 'static>(
        open: impl FnOnce(BlockedRead) -> T,
    ) {
        let timeout = Duration::from_secs(5);
        let (entered, reading) = mpsc::channel();
        let (release, gate) = mpsc::channel();
        let stream = open(BlockedRead {
            entered,
            release: gate,
        });
        if let Err(error) = reading.recv_timeout(timeout) {
            drop(release);
            panic!("worker did not enter read: {error}");
        }

        let (done, dropped) = mpsc::channel();
        let dropper = std::thread::spawn(move || {
            drop(stream);
            let _ = done.send(());
        });
        let result = dropped.recv_timeout(timeout);
        drop(release);
        result.expect("stream dropped while read was blocked");
        dropper.join().unwrap();
    }
}
