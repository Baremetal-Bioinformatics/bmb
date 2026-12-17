use std::io;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use bmb_io::bam::{self, Header, RecordSet, RecordView};

use bmb_quant::{FragmentBatch, FragmentSink, TranscriptAlignment, TranscriptInfo, fragment_name};
use bmb_star::bam::{
    build_genomic_header, encode_mapped_read_bam, encode_mapped_read_transcriptome_bam,
};
use bmb_star::filter::MapOutcome;
use bmb_star::index::StarIndex;
use bmb_star::params::StarParams;
use bmb_star::seed::EncodedRead;
use bmb_star::sink::{AlignOutputSink, DiskBamSink, MappedRead};
use bmb_star::transcriptome::Transcriptome;
use rayon::prelude::*;

use super::postalign::Shards;

pub(super) struct Sink<'a> {
    pool: &'a Arc<rayon::ThreadPool>,
    debug: Option<(DiskBamSink, PathBuf)>,
    genomic: Vec<u8>,
    spill: Option<Shards>,
    genomic_header: Option<Header>,
    transcripts: Vec<TranscriptInfo>,
    fragments: Option<FragmentSink>,
    pending_fragment: Option<NamedFragment>,
}

impl<'a> Sink<'a> {
    pub(super) fn new(
        pool: &'a Arc<rayon::ThreadPool>,
        root: &Path,
        sample: &str,
        emit: bool,
    ) -> Self {
        Self {
            pool,
            debug: emit.then(|| {
                (
                    DiskBamSink::new(true, true),
                    root.join(format!("{sample}.")),
                )
            }),
            genomic: Vec::new(),
            spill: None,
            genomic_header: None,
            transcripts: Vec::new(),
            fragments: None,
            pending_fragment: None,
        }
    }

    pub(super) fn with_spill(mut self, spill: Shards) -> Self {
        self.spill = Some(spill);
        self
    }

    pub(super) fn into_parts(self) -> io::Result<(Vec<TranscriptInfo>, FragmentSink, Genomic)> {
        let fragments = self.fragments.ok_or_else(missing_transcriptome)?;
        Ok((
            self.transcripts,
            fragments,
            match self.spill {
                Some(shards) => Genomic::Spill(
                    self.genomic_header
                        .ok_or_else(|| io::Error::other("missing STAR header"))?,
                    shards,
                ),
                None => Genomic::Memory(RecordSet::from_stream(self.genomic)?),
            },
        ))
    }
}

pub(super) enum Genomic {
    Memory(RecordSet),
    Spill(Header, Shards),
}

fn missing_transcriptome() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "STAR did not initialize the transcriptome",
    )
}

impl AlignOutputSink for Sink<'_> {
    fn on_start(
        &mut self,
        index: &StarIndex,
        transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        let header = build_genomic_header(index, params);
        header.write(&mut self.genomic)?;
        if self.spill.is_some() {
            self.genomic_header = Some(header);
        }
        let tr = transcriptome.ok_or_else(missing_transcriptome)?;
        // STAR's transcript lengths are the sums of spliced exon lengths
        // from the filtered GTF, in the same order as its transcriptome BAM.
        self.transcripts = tr
            .tr_id
            .iter()
            .zip(&tr.tr_len)
            .map(|(name, &len)| TranscriptInfo {
                name: name.clone(),
                len,
            })
            .collect();
        self.fragments = Some(FragmentSink::new(self.transcripts.len()));
        if let Some((sink, prefix)) = &mut self.debug {
            let mut params = params.clone();
            params.out_file_name_prefix = super::path_str(prefix)?.to_owned();
            sink.on_start(index, transcriptome, &params)?;
        }
        Ok(())
    }

    fn on_batch(
        &mut self,
        reads: &[EncodedRead],
        mapped: &[MappedRead],
        index: &StarIndex,
        transcriptome: Option<&Transcriptome>,
        params: &StarParams,
    ) -> io::Result<()> {
        let fragments = self.fragments.as_mut().ok_or_else(missing_transcriptome)?;
        let n_transcripts = fragments.num_transcripts();
        let chunk_len = (mapped.len() / self.pool.current_num_threads().saturating_mul(8)).max(64);
        // Indexed parallel collection retains STAR's commit order. In particular,
        // Salmon's fragment groups and Picard's sort ties depend on this order.
        let chunks: Vec<_> = self.pool.install(|| {
            mapped
                .par_chunks(chunk_len)
                .map(|chunk| encode_chunk(reads, chunk, index, params, n_transcripts))
                .collect()
        });
        for chunk in chunks {
            let (genomic, batch) = chunk?;
            self.genomic.extend_from_slice(&genomic);
            if let (Some(spill), Some(header)) = (&mut self.spill, &self.genomic_header)
                && !genomic.is_empty()
                && self.genomic.len() >= spill.limit
            {
                spill.flush(header, &mut self.genomic, self.pool)?;
            }
            batch.commit(fragments, &mut self.pending_fragment)?;
        }
        if let Some((sink, _)) = &mut self.debug {
            sink.on_batch(reads, mapped, index, transcriptome, params)?;
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        if let Some(pending) = self.pending_fragment.take() {
            self.fragments
                .as_mut()
                .ok_or_else(missing_transcriptome)?
                .push_fragment(&pending.alignments)?;
        }
        if let (Some(spill), Some(header)) = (&mut self.spill, &self.genomic_header) {
            spill.flush(header, &mut self.genomic, self.pool)?;
            spill.wait()?;
            self.genomic = Vec::new();
        }
        if let Some((sink, _)) = &mut self.debug {
            sink.finish()?;
        }
        Ok(())
    }
}

struct NamedFragment {
    name: Vec<u8>,
    alignments: Vec<TranscriptAlignment>,
}

struct ChunkFragments {
    first: Option<NamedFragment>,
    interior: FragmentBatch,
    last: Option<NamedFragment>,
}

impl ChunkFragments {
    fn commit(
        mut self,
        sink: &mut FragmentSink,
        pending: &mut Option<NamedFragment>,
    ) -> io::Result<()> {
        let Some(mut first) = self.first else {
            return Ok(());
        };
        if let Some(mut previous) = pending.take() {
            if previous.name == first.name {
                previous.alignments.append(&mut first.alignments);
                first = previous;
            } else {
                sink.push_fragment(&previous.alignments)?;
            }
        }
        // Interior groups have both boundaries inside this chunk. The last
        // group is held back until we see the next QNAME or end of input.
        *pending = if let Some(last) = self.last {
            sink.push_fragment(&first.alignments)?;
            sink.commit(&mut self.interior)?;
            Some(last)
        } else {
            Some(first)
        };
        Ok(())
    }
}

fn encode_chunk(
    reads: &[EncodedRead],
    mapped: &[MappedRead],
    index: &StarIndex,
    params: &StarParams,
    n_transcripts: usize,
) -> io::Result<(Vec<u8>, ChunkFragments)> {
    let mut genomic = Vec::new();
    let mut encoded = Vec::new();
    let mut raw = Vec::new();
    let mut placements = Vec::new();
    let mut batch = ChunkFragments {
        first: None,
        interior: FragmentBatch::new(n_transcripts),
        last: None,
    };
    let mut current_name = None;
    for m in mapped.iter().filter(|m| m.outcome == MapOutcome::Mapped) {
        let read = &reads[m.read_idx];
        encode_mapped_read_bam(read, &m.genomic, index, params, &mut genomic);
        if m.transcriptome.is_empty() {
            continue;
        }

        // Reuse STAR's exact BAM geometry/FLAG/HI rules in per-read scratch,
        // then discard the scratch bytes as soon as Salmon has the fragment.
        encoded.clear();
        encode_mapped_read_transcriptome_bam(read, &m.transcriptome, index, params, &mut encoded);
        if encoded.is_empty() {
            continue;
        }
        let name = fragment_name(&read.name);
        if let Some(previous) = current_name.replace(name)
            && previous != name
        {
            if batch.first.is_none() {
                batch.first = Some(NamedFragment {
                    name: previous.to_vec(),
                    alignments: std::mem::take(&mut placements),
                });
            } else {
                batch.interior.push_fragment(&placements)?;
                placements.clear();
            }
        }
        let mut input = encoded.as_slice();
        while bam::read_raw_record(&mut input, &mut raw)? {
            let record = RecordView::new(&raw)?;
            placements.push(TranscriptAlignment {
                tid: record.ref_id() as u32,
                pos: record.pos(),
                flag: record.flag(),
                mate_tid: record.mate_ref_id(),
                mate_pos: record.mate_pos(),
                tlen: record.tlen(),
                ref_span: record.reference_length(),
                score: None, // STAR TranscriptomeSAM has NH, HI and RG, no AS.
                hi: super::postalign::integer_tag(record, b"HI")
                    .and_then(|n| i32::try_from(n).ok()),
            });
        }
    }
    if let Some(name) = current_name {
        let tail = Some(NamedFragment {
            name: name.to_vec(),
            alignments: placements,
        });
        if batch.first.is_some() {
            batch.last = tail;
        } else {
            batch.first = tail;
        }
    }
    Ok((genomic, batch))
}

#[cfg(test)]
mod tests {
    use super::*;
    use bmb_star::stitch::{Exon, Transcript};

    #[test]
    fn encode_chunk_groups_consecutive_canonical_names_across_boundaries() {
        let mut params = StarParams::rnaseq_preset();
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/rnaseq-spill/index");
        let index = StarIndex::load(&path, &mut params).unwrap();
        let names = ["same/1", "same/2", "mid", "mid", "tail/1", "tail/2", "same/1"];
        let reads: Vec<_> = names.iter().map(|name| {
            EncodedRead::encode(name.as_bytes().to_vec(), b'N', true, vec![b'A'; 20],
                vec![b'I'; 20], None, &params)
        }).collect();
        let mapped: Vec<_> = names.iter().enumerate().map(|(read_idx, _)| {
            let mut tr = Transcript { n_exons: 1, primary_flag: true, ..Transcript::default() };
            tr.exons[0] = Exon { g_start: (read_idx * 20) as u64, len: 20, ..Exon::default() };
            MappedRead { read_idx, outcome: MapOutcome::Mapped, genomic: Vec::new(), transcriptome: vec![tr] }
        }).collect();

        let (_, first) = encode_chunk(&reads, &mapped[..5], &index, &params, 1).unwrap();
        let same = first.first.as_ref().unwrap();
        assert_eq!(same.name, b"same");
        assert_eq!(same.alignments.iter().map(|a| a.pos).collect::<Vec<_>>(), [0, 20]);
        assert_eq!(first.interior.len(), 1);

        let (_, second) = encode_chunk(&reads, &mapped[5..6], &index, &params, 1).unwrap();
        let (_, third) = encode_chunk(&reads, &mapped[6..], &index, &params, 1).unwrap();
        let (mut sink, mut pending) = (FragmentSink::new(1), None);
        first.commit(&mut sink, &mut pending).unwrap();
        second.commit(&mut sink, &mut pending).unwrap();
        let tail = pending.as_ref().unwrap();
        assert_eq!(tail.name, b"tail");
        assert_eq!(tail.alignments.iter().map(|a| a.pos).collect::<Vec<_>>(), [80, 100]);

        third.commit(&mut sink, &mut pending).unwrap();
        let final_group = pending.unwrap();
        assert_eq!(final_group.name, b"same");
        sink.push_fragment(&final_group.alignments).unwrap();
        assert_eq!(sink.num_fragments(), 4);
    }
    #[test]
    fn same_qname_stays_open_across_star_batches() {
        let alignment = TranscriptAlignment {
            tid: 0,
            pos: 20,
            flag: 0,
            mate_tid: -1,
            mate_pos: -1,
            tlen: 0,
            ref_span: 45,
            score: None,
            hi: None,
        };
        let fragment = |name: &[u8]| NamedFragment {
            name: fragment_name(name).to_vec(),
            alignments: vec![alignment],
        };
        let mut sink = FragmentSink::new(1);
        let mut pending = None;
        let chunk = |first, last| ChunkFragments {
            first,
            interior: FragmentBatch::new(1),
            last,
        };
        chunk(Some(fragment(b"read/1")), None)
            .commit(&mut sink, &mut pending)
            .unwrap();
        chunk(None, None).commit(&mut sink, &mut pending).unwrap();
        chunk(Some(fragment(b"read/2")), Some(fragment(b"other")))
            .commit(&mut sink, &mut pending)
            .unwrap();
        assert_eq!(sink.num_fragments(), 1);
        chunk(Some(fragment(b"read")), None)
            .commit(&mut sink, &mut pending)
            .unwrap();
        // A non-consecutive occurrence is a new fragment.
        sink.push_fragment(&pending.unwrap().alignments).unwrap();
        assert_eq!(sink.num_fragments(), 3);
    }
}
