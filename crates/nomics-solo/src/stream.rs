//! Intake for aligners that already group all alignments of a read together.
use super::*;
use nomics_mem::HostBuf;
use std::collections::HashSet;

#[derive(Debug)]
pub struct SoloStreamConfig {
    pub whitelist: PathBuf,
    pub features: Vec<(String, String, String)>,
    pub output: PathBuf,
    pub expected_cells: u32,
    /// Alignment concurrency is controlled by the upstream mapper.
    pub threads: usize,
}

impl SoloStreamConfig {
    pub fn new(
        whitelist: PathBuf,
        features: Vec<(String, String, String)>,
        output: PathBuf,
    ) -> Self {
        Self {
            whitelist,
            features,
            output,
            expected_cells: 1000,
            threads: 1,
        }
    }
}

/// One input molecule, including unmapped reads (NH=0). All qualities are FASTQ ASCII.
/// gene_ids contains distinct zero-based features across the reported alignments.
pub struct SoloReadEvent<'a> {
    pub cb_seq: &'a [u8],
    pub cb_qual: &'a [u8],
    pub umi_seq: &'a [u8],
    pub umi_qual: &'a [u8],
    pub rna_qual: &'a [u8],
    pub nh: u32,
    pub gene_ids: &'a [u32],
}

const RECORDS_PER_CHUNK: usize = 131072;

pub struct SoloStream {
    features: String,
    n_features: usize,
    output: PathBuf,
    expected_cells: u32,
    wl: Whitelist,
    stats: Stats,
    chunks: Vec<HostBuf>,
    records: usize,
    start: Instant,
}

impl SoloStream {
    pub fn new(config: SoloStreamConfig) -> io::Result<Self> {
        let start = Instant::now();
        let n_features = config.features.len();
        if !(1..=1 << 17).contains(&n_features) || config.expected_cells == 0 {
            return Err(invalid("invalid feature count or expected cell count"));
        }
        if config.output.exists() {
            return Err(io::ErrorKind::AlreadyExists.into());
        }
        let mut ids = HashSet::new();
        let mut features = String::new();
        for (id, name, kind) in &config.features {
            if [id, name]
                .iter()
                .any(|v| v.is_empty() || v.contains(['\t', '\n', '\r']))
                || kind != "Gene Expression"
                || !ids.insert(id)
            {
                return Err(invalid("invalid or duplicate feature"));
            }
            use std::fmt::Write;
            writeln!(features, "{id}\t{name}\t{kind}").unwrap();
        }
        Ok(Self {
            features,
            n_features,
            output: config.output,
            expected_cells: config.expected_cells,
            wl: Whitelist::load(&config.whitelist)?,
            stats: Stats::default(),
            chunks: Vec::new(),
            records: 0,
            start,
        })
    }

    pub fn push(&mut self, e: SoloReadEvent<'_>) -> io::Result<()> {
        if e.cb_seq.len() != 16
            || e.cb_qual.len() != 16
            || e.umi_seq.len() != 12
            || e.umi_qual.len() != 12
            || e.cb_qual
                .iter()
                .chain(e.umi_qual)
                .chain(e.rna_qual)
                .any(|q| !(33..=126).contains(q))
            || e.gene_ids.iter().any(|&g| g as usize >= self.n_features)
            || (e.nh == 0 && !e.gene_ids.is_empty())
        {
            return Err(invalid(
                "invalid Solo read lengths, qualities or gene evidence",
            ));
        }
        let m = self.wl.match_read(e.cb_seq, e.cb_qual, e.umi_seq);
        if e.nh > 0 {
            record_gene(e.gene_ids, e.nh > 1, &m, &mut self.stats, |gene| {
                let offset = self.records % RECORDS_PER_CHUNK;
                if offset == 0 {
                    self.chunks.push(HostBuf::new(48 * RECORDS_PER_CHUNK)?);
                }
                let chunk = self.chunks.last_mut().unwrap().as_mut_slice();
                let record = &mut chunk.as_chunks_mut::<48>().0[offset];
                record[..4].copy_from_slice(&gene.to_le_bytes());
                record[4..20].copy_from_slice(e.cb_seq);
                record[20..36].copy_from_slice(e.cb_qual);
                record[36..].copy_from_slice(e.umi_seq);
                self.records += 1;
                Ok(())
            })?;
        }
        self.stats.observe(
            &mut self.wl,
            &m,
            e.cb_qual,
            e.umi_qual,
            e.rna_qual,
            63,
            e.nh,
        );
        Ok(())
    }

    pub fn finish(self) -> io::Result<Report> {
        let scratch = Scratch::new(&self.output)?;
        // Consume and release each chunk while resolving barcodes.
        let records = self
            .chunks
            .into_iter()
            .flat_map(|chunk| {
                (0..RECORDS_PER_CHUNK).map(move |i| Ok(chunk.as_slice().as_chunks::<48>().0[i]))
            })
            .take(self.records);
        finish_count(
            &self.output,
            self.expected_cells,
            self.features,
            self.wl,
            self.stats,
            scratch,
            self.start,
            self.records,
            records,
        )
    }
}
