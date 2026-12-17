//! STAR 2.7.11b prebuilt genome index loader (`Genome_genomeLoad.cpp`, `Genome.cpp`).
//!
//! Loads `genomeParameters.txt`, `chrName.txt`, `chrLength.txt`, `chrStart.txt`,
//! `Genome` (with 200-byte `5` guards before and after in a 2 MiB-aligned `HostBuf`),
//! `SA`, `SAindex`, and `sjdbInfo.txt`.

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use bmb_mem::HostBuf;

use crate::packed_array::PackedArray;
use crate::params::{GENOME_GUARD_LEN, GENOME_SPACING_CHAR, StarParams};

/// Parsed fields from `genomeParameters.txt`.
#[derive(Debug, Clone)]
pub struct GenomeParameters {
    pub version_genome: String,
    pub g_strand_bit: u8,
    pub g_sa_index_nbases: u64,
    pub g_chr_bin_nbits: u32,
    pub g_sa_sparse_d: u64,
    pub sjdb_overhang: u64,
    pub genome_file_sizes: Vec<u64>,
}

/// Loaded STAR 2.7.11b genome index, ready for CPU or GPU seed search and alignment.
pub struct StarIndex {
    pub genome_dir: PathBuf,
    pub version_genome: String,
    /// Number of real reference contigs (`nChrReal`).
    pub n_chr_real: usize,
    pub chr_name: Vec<String>,
    pub chr_length: Vec<u64>,
    /// Length `n_chr_real + 1`; `chr_start[n_chr_real]` is the end of real chromosomes.
    pub chr_start: Vec<u64>,
    pub chr_name_index: HashMap<String, usize>,
    pub g_chr_bin_nbits: u32,
    pub genome_chr_bin_nbases: u64,
    /// Fast chromosome lookup: `chr_bin[g >> g_chr_bin_nbits]` gives `0..n_chr_real`.
    pub chr_bin: Vec<u32>,

    /// Total length of `Genome` on disk (real chromosomes + SJDB region).
    pub n_genome: u64,
    /// `HostBuf` of size `GENOME_GUARD_LEN + n_genome + GENOME_GUARD_LEN`.
    /// Bytes `[0..200)` and `[200 + n_genome..)` are filled with `5` (`GENOME_SPACING_CHAR`).
    genome_buf: HostBuf,

    /// Suffix array bit parameters.
    pub g_strand_bit: u8,
    pub g_strand_mask: u64,
    pub n_sa: u64,
    pub g_sa_sparse_d: u64,
    pub sa: PackedArray,

    /// Suffix array k-mer prefix index (`SAindex`).
    pub g_sa_index_nbases: u64,
    pub sa_index_start: Vec<u64>,
    pub sa_i_mark_n_bit: u8,
    pub sa_i_mark_absent_bit: u8,
    pub sa_i_mark_n_mask_c: u64,
    pub sa_i_mark_n_mask: u64,
    pub sa_i_mark_absent_mask_c: u64,
    pub sa_i_mark_absent_mask: u64,
    pub sa_i: PackedArray,

    /// Splice junction database (SJDB) tables loaded from `sjdbInfo.txt`.
    pub sjdb_n: usize,
    pub sjdb_overhang: u64,
    pub sjdb_length: u64,
    /// Start of SJDB region in `Genome` (`chr_start[n_chr_real]` if `sjdb_n > 0`, else `+ 1`).
    pub sj_g_start: u64,
    pub sj_d_start: Vec<u64>,
    pub sj_a_start: Vec<u64>,
    pub sjdb_start: Vec<u64>,
    pub sjdb_end: Vec<u64>,
    pub sjdb_motif: Vec<u8>,
    pub sjdb_shift_left: Vec<u8>,
    pub sjdb_shift_right: Vec<u8>,
    pub sjdb_strand: Vec<u8>,
    sjdb_lookup: JunctionLookup,
}

impl StarIndex {
    /// Load a STAR 2.7.11b index directory and update `params` with derived window/SJDB settings.
    pub fn load(genome_dir: &Path, params: &mut StarParams) -> io::Result<Self> {
        let gp = parse_genome_parameters(&genome_dir.join("genomeParameters.txt"))?;
        if gp.version_genome != params.version_genome {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "incompatible genome version {:?}, expected {:?}",
                    gp.version_genome, params.version_genome
                ),
            ));
        }

        let (chr_name, chr_length, chr_start, chr_name_index) = load_chr_info(genome_dir)?;
        let n_chr_real = chr_name.len();

        let sjdb_info_path = genome_dir.join("sjdbInfo.txt");
        let sjdb_info_exists = sjdb_info_path.exists();

        // Inherit sjdbOverhang from genomeParameters.txt if user did not specify it (`Genome_genomeLoad.cpp` L113–125).
        if !params.sjdb_overhang_user_set && gp.sjdb_overhang > 0 {
            params.sjdb_overhang = gp.sjdb_overhang;
        } else if sjdb_info_exists
            && params.sjdb_overhang_user_set
            && params.sjdb_overhang != gp.sjdb_overhang
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "--sjdbOverhang={} != genome generation value {}",
                    params.sjdb_overhang, gp.sjdb_overhang
                ),
            ));
        }
        let sjdb_overhang = params.sjdb_overhang;

        // Open Genome, SA, SAindex and read headers/sizes.
        let mut genome_file = File::open(genome_dir.join("Genome"))?;
        let n_genome = genome_file.metadata()?.len();

        let mut sa_file = File::open(genome_dir.join("SA"))?;
        let n_sa_byte = sa_file.metadata()?.len();

        let mut sai_file = File::open(genome_dir.join("SAindex"))?;
        let g_sa_index_nbases = read_u64_le(&mut sai_file)?;
        let mut sa_index_start = Vec::with_capacity(g_sa_index_nbases as usize + 1);
        for _ in 0..=g_sa_index_nbases {
            sa_index_start.push(read_u64_le(&mut sai_file)?);
        }
        let n_sa_i = sa_index_start[g_sa_index_nbases as usize];

        let g_strand_bit = if gp.g_strand_bit == 0 {
            let b = ((n_genome as f64).log2().floor() as u8) + 1;
            b.max(32)
        } else {
            gp.g_strand_bit
        };
        let g_strand_mask = !(1u64 << g_strand_bit);
        let n_sa = (n_sa_byte * 8) / (g_strand_bit as u64 + 1);

        let sa_i_mark_n_bit = g_strand_bit + 1;
        let sa_i_mark_absent_bit = g_strand_bit + 2;
        let sa_i_mark_n_mask_c = 1u64 << sa_i_mark_n_bit;
        let sa_i_mark_n_mask = !sa_i_mark_n_mask_c;
        let sa_i_mark_absent_mask_c = 1u64 << sa_i_mark_absent_bit;
        let sa_i_mark_absent_mask = !sa_i_mark_absent_mask_c;

        let sjdb_length_est = if sjdb_overhang == 0 {
            0
        } else {
            sjdb_overhang * 2 + 1
        };

        // Pre-reserve headroom for on-the-fly SJDB insertion (startup GTF and/or 2-pass)
        // using STAR's exact tail-aligned `SApass2` layout (`Genome_genomeLoad.cpp` L253–284).
        let insert_passes =
            (params.sjdb_insert_pass1() as u64) + (params.sjdb_insert_pass2() as u64);
        let extra_genome_bytes =
            insert_passes * (params.limit_sjdb_insert_nsj as u64) * sjdb_length_est;
        let extra_sa_entries =
            insert_passes * 2 * (params.limit_sjdb_insert_nsj as u64) * sjdb_length_est;

        // Allocate HostBufs: largest first (SA), then Genome, then SAindex.
        let mut sa = PackedArray::allocate_tail_aligned(
            g_strand_bit as u64 + 1,
            n_sa,
            n_sa + extra_sa_entries,
        )?;
        if sa.length_byte() as u64 != n_sa_byte {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "SA file size {n_sa_byte} != expected PackedArray size {}",
                    sa.length_byte()
                ),
            ));
        }
        read_exact_chunked(&mut sa_file, sa.as_bytes_mut())?;

        let genome_cap = n_genome + extra_genome_bytes;
        let total_genome_bytes = GENOME_GUARD_LEN + genome_cap as usize + GENOME_GUARD_LEN;
        let mut genome_buf = HostBuf::new(total_genome_bytes)?;
        {
            let slice = genome_buf.as_mut_slice();
            slice[..GENOME_GUARD_LEN].fill(GENOME_SPACING_CHAR);
            read_exact_chunked(
                &mut genome_file,
                &mut slice[GENOME_GUARD_LEN..GENOME_GUARD_LEN + n_genome as usize],
            )?;
            // Fill trailing guard right after `n_genome` (extra capacity will be overwritten on insert).
            slice[GENOME_GUARD_LEN + n_genome as usize
                ..GENOME_GUARD_LEN + n_genome as usize + GENOME_GUARD_LEN]
                .fill(GENOME_SPACING_CHAR);
        }

        let mut sa_i = PackedArray::allocate(g_strand_bit as u64 + 3, n_sa_i)?;
        read_exact_chunked(&mut sai_file, sa_i.as_bytes_mut())?;

        // Build chrBin (`Genome.cpp` L209–216).
        let genome_chr_bin_nbases = 1u64 << gp.g_chr_bin_nbits;
        let chr_bin_n = (chr_start[n_chr_real] / genome_chr_bin_nbases + 1) as usize;
        let mut chr_bin = vec![0u32; chr_bin_n];
        let mut ichr = 1usize;
        for (ii, slot) in chr_bin.iter_mut().enumerate() {
            if ichr <= n_chr_real && (ii as u64) * genome_chr_bin_nbases >= chr_start[ichr] {
                ichr += 1;
            }
            *slot = (ichr - 1) as u32;
        }

        // Load SJDB (`Genome_genomeLoad.cpp` L471–520).
        let (
            sjdb_n,
            sjdb_overhang_loaded,
            sj_g_start,
            sj_d_start,
            sj_a_start,
            sjdb_start,
            sjdb_end,
            sjdb_motif,
            sjdb_shift_left,
            sjdb_shift_right,
            sjdb_strand,
        ) = if n_genome == chr_start[n_chr_real] {
            (
                0,
                sjdb_overhang,
                chr_start[n_chr_real] + 1,
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
            )
        } else {
            load_sjdb(&sjdb_info_path, chr_start[n_chr_real])?
        };

        let sjdb_length_final = if sjdb_overhang_loaded == 0 {
            0
        } else {
            sjdb_overhang_loaded * 2 + 1
        };

        params.derive_window_params(n_genome, gp.g_chr_bin_nbits);

        let sjdb_lookup = JunctionLookup::new(&sjdb_start);
        Ok(Self {
            genome_dir: genome_dir.to_path_buf(),
            version_genome: gp.version_genome,
            n_chr_real,
            chr_name,
            chr_length,
            chr_start,
            chr_name_index,
            g_chr_bin_nbits: gp.g_chr_bin_nbits,
            genome_chr_bin_nbases,
            chr_bin,
            n_genome,
            genome_buf,
            g_strand_bit,
            g_strand_mask,
            n_sa,
            g_sa_sparse_d: gp.g_sa_sparse_d,
            sa,
            g_sa_index_nbases,
            sa_index_start,
            sa_i_mark_n_bit,
            sa_i_mark_absent_bit,
            sa_i_mark_n_mask_c,
            sa_i_mark_n_mask,
            sa_i_mark_absent_mask_c,
            sa_i_mark_absent_mask,
            sa_i,
            sjdb_n,
            sjdb_overhang: sjdb_overhang_loaded,
            sjdb_length: sjdb_length_final,
            sj_g_start,
            sj_d_start,
            sj_a_start,
            sjdb_start,
            sjdb_end,
            sjdb_motif,
            sjdb_shift_left,
            sjdb_shift_right,
            sjdb_strand,
            sjdb_lookup,
        })
    }

    /// Update the lookup of junctions after a change to `sjdb_start`.
    pub(crate) fn sjdb_changed(&mut self) {
        self.sjdb_lookup = JunctionLookup::new(&self.sjdb_start);
    }

    /// Forward genome slice `G[0..n_genome]` (without the 200-byte guards).
    #[inline]
    pub fn genome(&self) -> &[u8] {
        &self.genome_buf.as_slice()[GENOME_GUARD_LEN..GENOME_GUARD_LEN + self.n_genome as usize]
    }

    /// Full genome buffer including the 200-byte `5`-guards on both sides (`G1`).
    /// Genome coordinate `g` (which may be negative down to `-200` or past `n_genome` up to `+199`)
    /// sits at index `(GENOME_GUARD_LEN as isize + g) as usize`.
    #[inline]
    pub fn genome_raw(&self) -> &[u8] {
        self.genome_buf.as_slice()
    }

    /// Read `G[g]` allowing guard-range offsets `g in -200 .. n_genome + 200`.
    #[inline]
    pub fn g_at(&self, g: i64) -> u8 {
        self.genome_buf.as_slice()[(GENOME_GUARD_LEN as i64 + g) as usize]
    }

    /// Underlying `HostBuf` for `Genome` (for future GPU zero-copy access).
    #[inline]
    pub fn genome_host_buf(&self) -> &HostBuf {
        &self.genome_buf
    }

    /// Replace the SJDB portion of `Genome` starting at `chr_start[n_chr_real]` with `gsj_fwd`,
    /// reallocating `genome_buf` only if pre-reserved capacity is insufficient, and re-filling
    /// the 200-byte trailing `GENOME_SPACING_CHAR` guard.
    pub fn install_sjdb_genome(&mut self, gsj_fwd: &[u8]) -> io::Result<()> {
        let real_end = self.chr_start[self.n_chr_real] as usize;
        let new_n_genome = real_end + gsj_fwd.len();
        let needed_total = GENOME_GUARD_LEN + new_n_genome + GENOME_GUARD_LEN;
        if self.genome_buf.len() < needed_total {
            let mut new_buf = HostBuf::new(needed_total)?;
            let dst = new_buf.as_mut_slice();
            dst[..GENOME_GUARD_LEN + real_end]
                .copy_from_slice(&self.genome_buf.as_slice()[..GENOME_GUARD_LEN + real_end]);
            self.genome_buf = new_buf;
        }
        let dst = self.genome_buf.as_mut_slice();
        dst[GENOME_GUARD_LEN + real_end..GENOME_GUARD_LEN + new_n_genome].copy_from_slice(gsj_fwd);
        dst[GENOME_GUARD_LEN + new_n_genome..GENOME_GUARD_LEN + new_n_genome + GENOME_GUARD_LEN]
            .fill(GENOME_SPACING_CHAR);
        self.n_genome = new_n_genome as u64;
        self.sj_g_start = self.chr_start[self.n_chr_real];
        Ok(())
    }

    /// The junction with exactly this start and end, if there is one (`binarySearch2.cpp`).
    /// No two junctions have the same start and end.
    pub fn find_sjdb(&self, x: u64, y: u64) -> Option<usize> {
        self.sjdb_lookup.find(&self.sjdb_start, &self.sjdb_end, x, y)
    }
}

/// Finds junctions by their start, which ascends: for every stretch of the genome, the number
/// of junctions that start before it.
#[derive(Default)]
struct JunctionLookup {
    before: Vec<u32>,
}

impl JunctionLookup {
    /// Stretches of 4,096 bases hold a few junctions at most in nearly all of the genome.
    const SHIFT: u32 = 12;

    fn new(starts: &[u64]) -> Self {
        debug_assert!(starts.is_sorted());
        let Some(&last) = starts.last() else {
            return Self::default();
        };
        let mut before = vec![0; (last >> Self::SHIFT) as usize + 2];
        for start in starts {
            before[(start >> Self::SHIFT) as usize + 1] += 1;
        }
        let mut sum = 0;
        for count in &mut before {
            sum += *count;
            *count = sum;
        }
        Self { before }
    }

    fn find(&self, starts: &[u64], ends: &[u64], x: u64, y: u64) -> Option<usize> {
        let stretch = usize::try_from(x >> Self::SHIFT).ok()?;
        let &[from, to] = self.before.get(stretch..)?.first_chunk()?;
        let (from, to) = (from as usize, to as usize);
        let first = from + starts[from..to].partition_point(|&start| start < x);
        (first..to).take_while(|&i| starts[i] == x).find(|&i| ends[i] == y)
    }
}

fn read_u64_le<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

fn read_exact_chunked<R: Read>(r: &mut R, mut dst: &mut [u8]) -> io::Result<()> {
    // Read in <= 64 MiB chunks so OS read() calls don't truncate on >2 GiB files (matches fstreamReadBig).
    const CHUNK: usize = 64 << 20;
    while !dst.is_empty() {
        let n = dst.len().min(CHUNK);
        r.read_exact(&mut dst[..n])?;
        dst = &mut dst[n..];
    }
    Ok(())
}

pub fn parse_genome_parameters(path: &Path) -> io::Result<GenomeParameters> {
    let f = File::open(path)?;
    let reader = BufReader::new(f);

    let mut gp = GenomeParameters {
        version_genome: String::new(),
        g_strand_bit: 0,
        g_sa_index_nbases: 14,
        g_chr_bin_nbits: 18,
        g_sa_sparse_d: 1,
        sjdb_overhang: 0,
        genome_file_sizes: Vec::new(),
    };

    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split_whitespace();
        let Some(first) = parts.next() else {
            continue;
        };
        if first == "###" {
            if parts.next() == Some("GstrandBit")
                && let Some(val) = parts.next()
            {
                gp.g_strand_bit = val.parse().map_err(|e| {
                    io::Error::new(io::ErrorKind::InvalidData, format!("GstrandBit: {e}"))
                })?;
            }
            continue;
        }
        match first {
            "versionGenome" => {
                if let Some(v) = parts.next() {
                    gp.version_genome = v.to_string();
                }
            }
            "genomeSAindexNbases" => {
                if let Some(v) = parts.next() {
                    gp.g_sa_index_nbases = v.parse().map_err(|e| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("genomeSAindexNbases: {e}"),
                        )
                    })?;
                }
            }
            "genomeChrBinNbits" => {
                if let Some(v) = parts.next() {
                    gp.g_chr_bin_nbits = v.parse().map_err(|e| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("genomeChrBinNbits: {e}"),
                        )
                    })?;
                }
            }
            "genomeSAsparseD" => {
                if let Some(v) = parts.next() {
                    gp.g_sa_sparse_d = v.parse().map_err(|e| {
                        io::Error::new(io::ErrorKind::InvalidData, format!("genomeSAsparseD: {e}"))
                    })?;
                }
            }
            "sjdbOverhang" => {
                if let Some(v) = parts.next() {
                    gp.sjdb_overhang = v.parse().map_err(|e| {
                        io::Error::new(io::ErrorKind::InvalidData, format!("sjdbOverhang: {e}"))
                    })?;
                }
            }
            "genomeFileSizes" => {
                gp.genome_file_sizes.clear();
                for v in parts {
                    gp.genome_file_sizes.push(v.parse().map_err(|e| {
                        io::Error::new(io::ErrorKind::InvalidData, format!("genomeFileSizes: {e}"))
                    })?);
                }
            }
            _ => {}
        }
    }

    Ok(gp)
}

#[allow(clippy::type_complexity)]
fn load_chr_info(
    genome_dir: &Path,
) -> io::Result<(Vec<String>, Vec<u64>, Vec<u64>, HashMap<String, usize>)> {
    let mut chr_name = Vec::new();
    for line in BufReader::new(File::open(genome_dir.join("chrName.txt"))?).lines() {
        let l = line?;
        if l.is_empty() {
            break;
        }
        chr_name.push(l);
    }
    let n_chr_real = chr_name.len();

    let mut chr_length = Vec::with_capacity(n_chr_real);
    for line in BufReader::new(File::open(genome_dir.join("chrLength.txt"))?).lines() {
        let l = line?;
        let t = l.trim();
        if t.is_empty() {
            continue;
        }
        chr_length.push(t.parse::<u64>().map_err(|e| {
            io::Error::new(io::ErrorKind::InvalidData, format!("chrLength.txt: {e}"))
        })?);
        if chr_length.len() == n_chr_real {
            break;
        }
    }
    if chr_length.len() != n_chr_real {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "chrLength.txt has {} entries, expected {n_chr_real}",
                chr_length.len()
            ),
        ));
    }

    let mut chr_start = Vec::with_capacity(n_chr_real + 1);
    for line in BufReader::new(File::open(genome_dir.join("chrStart.txt"))?).lines() {
        let l = line?;
        let t = l.trim();
        if t.is_empty() {
            continue;
        }
        chr_start.push(t.parse::<u64>().map_err(|e| {
            io::Error::new(io::ErrorKind::InvalidData, format!("chrStart.txt: {e}"))
        })?);
        if chr_start.len() == n_chr_real + 1 {
            break;
        }
    }
    if chr_start.len() != n_chr_real + 1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "chrStart.txt has {} entries, expected {}",
                chr_start.len(),
                n_chr_real + 1
            ),
        ));
    }

    let mut chr_name_index = HashMap::with_capacity(n_chr_real);
    for (i, name) in chr_name.iter().enumerate() {
        chr_name_index.insert(name.clone(), i);
    }

    Ok((chr_name, chr_length, chr_start, chr_name_index))
}

#[allow(clippy::type_complexity)]
fn load_sjdb(
    path: &Path,
    sj_g_start: u64,
) -> io::Result<(
    usize,
    u64,
    u64,
    Vec<u64>,
    Vec<u64>,
    Vec<u64>,
    Vec<u64>,
    Vec<u8>,
    Vec<u8>,
    Vec<u8>,
    Vec<u8>,
)> {
    let f = File::open(path)?;
    let mut reader = BufReader::new(f);
    let mut header = String::new();
    reader.read_line(&mut header)?;
    let mut hparts = header.split_whitespace();
    let sjdb_n: usize = hparts
        .next()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "sjdbInfo.txt missing sjdbN"))?
        .parse()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("sjdbN: {e}")))?;
    let sjdb_overhang: u64 = hparts
        .next()
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "sjdbInfo.txt missing sjdbOverhang",
            )
        })?
        .parse()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("sjdbOverhang: {e}")))?;

    let mut sj_d_start = Vec::with_capacity(sjdb_n);
    let mut sj_a_start = Vec::with_capacity(sjdb_n);
    let mut sjdb_start = Vec::with_capacity(sjdb_n);
    let mut sjdb_end = Vec::with_capacity(sjdb_n);
    let mut sjdb_motif = Vec::with_capacity(sjdb_n);
    let mut sjdb_shift_left = Vec::with_capacity(sjdb_n);
    let mut sjdb_shift_right = Vec::with_capacity(sjdb_n);
    let mut sjdb_strand = Vec::with_capacity(sjdb_n);

    let mut line = String::new();
    for _ in 0..sjdb_n {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "sjdbInfo.txt truncated",
            ));
        }
        let mut cols = line.split_whitespace();
        let s: u64 = cols.next().unwrap().parse().unwrap();
        let e: u64 = cols.next().unwrap().parse().unwrap();
        let m: u8 = cols.next().unwrap().parse().unwrap();
        let sl: u8 = cols.next().unwrap().parse().unwrap();
        let sr: u8 = cols.next().unwrap().parse().unwrap();
        let st: u8 = cols.next().unwrap().parse().unwrap();
        // STAR writes them in this order, and looking them up relies on it.
        let after_last = sjdb_start.last().zip(sjdb_end.last()).is_none_or(|last| last < (&s, &e));
        if !after_last || s >= sj_g_start {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("sjdbInfo.txt: junction {s}-{e} is out of order, repeated or past the genome"),
            ));
        }

        let mut d = s - sjdb_overhang;
        let mut a = e + 1;
        if m == 0 {
            d += sl as u64;
            a += sl as u64;
        }
        sjdb_start.push(s);
        sjdb_end.push(e);
        sjdb_motif.push(m);
        sjdb_shift_left.push(sl);
        sjdb_shift_right.push(sr);
        sjdb_strand.push(st);
        sj_d_start.push(d);
        sj_a_start.push(a);
    }

    Ok((
        sjdb_n,
        sjdb_overhang,
        sj_g_start,
        sj_d_start,
        sj_a_start,
        sjdb_start,
        sjdb_end,
        sjdb_motif,
        sjdb_shift_left,
        sjdb_shift_right,
        sjdb_strand,
    ))
}

#[cfg(test)]
mod tests {
    use super::JunctionLookup;

    /// `binarySearch2.cpp`.
    fn binary_search_2(starts: &[u64], ends: &[u64], x: u64, y: u64) -> Option<usize> {
        let n = starts.len();
        if n == 0 || x > starts[n - 1] || x < starts[0] {
            return None;
        }
        let (mut i1, mut i2) = (0, n - 1);
        while i2 > i1 + 1 {
            let i3 = (i1 + i2) / 2;
            if starts[i3] > x { i2 = i3 } else { i1 = i3 }
        }
        let at = [i1, i2].into_iter().find(|&i| starts[i] == x)?;
        let down = (0..=at).rev().take_while(|&i| starts[i] == x).find(|&i| ends[i] == y);
        down.or_else(|| (at..n).take_while(|&i| starts[i] == x).find(|&i| ends[i] == y))
    }

    #[test]
    fn junction_tables_out_of_order_are_rejected() {
        let path = std::env::temp_dir().join(format!("bmb-sjdb-info-{}", std::process::id()));
        let load = |rows: &[(u64, u64)]| {
            let rows: String = rows.iter().map(|(s, e)| format!("{s}\t{e}\t1\t0\t0\t1\n")).collect();
            let n = rows.lines().count();
            std::fs::write(&path, format!("{n}\t100\n{rows}")).unwrap();
            super::load_sjdb(&path, 10_000).map(|table| table.0).map_err(|error| error.kind())
        };
        let invalid = Err(std::io::ErrorKind::InvalidData);
        assert_eq!(load(&[(4_096, 5_000), (4_096, 5_001), (8_192, 8_300)]), Ok(3));
        assert_eq!(load(&[(4_096, 5_000), (8_192, 8_300), (4_097, 5_000)]), invalid);
        assert_eq!(load(&[(4_096, 5_000), (4_096, 5_000)]), invalid);
        assert_eq!(load(&[(10_000, 10_100)]), invalid);
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn junction_lookup_matches_star_s_search() {
        let mut random = crate::transcriptome::Mt19937::new(5);
        let mut below = |n: u64| u64::from(random.next_u32()) % n;
        for round in 0..300 {
            let n = [0, 1, 2, 3, 40, 900][round % 6];
            let genome = [50, 5_000, 4_096 * 40][round / 6 % 3];
            let mut junction = |_| {
                let start = below(genome);
                (start, start + below(6))
            };
            let mut junctions: Vec<_> = (0..n).map(&mut junction).collect();
            junctions.sort_unstable();
            junctions.dedup();
            let (starts, ends): (Vec<_>, Vec<_>) = junctions.iter().copied().unzip();
            let lookup = JunctionLookup::new(&starts);
            let absent: Vec<_> =
                (0..500).map(|_| below(genome + 9_000)).map(|x| (x, x + 2)).collect();
            let far = [(u64::MAX, 0), (0, 0)];
            for (x, y) in junctions.iter().copied().chain(absent).chain(far) {
                let found = lookup.find(&starts, &ends, x, y);
                assert_eq!(found, binary_search_2(&starts, &ends, x, y), "{x}-{y}");
            }
        }
    }
}
