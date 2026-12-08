//! STAR 2.7.11b parameters, defaults, and derived configuration.

use std::path::PathBuf;

/// Maximum number of exons (blocks) per stitched transcript (standard STAR, not STARlong).
/// `IncludeDefine.h` L131.
pub const MAX_N_EXONS: usize = 20;

/// Maximum combined read length `Lread` (standard STAR, not STARlong).
/// `IncludeDefine.h` L140.
pub const DEF_READ_SEQ_LENGTH_MAX: usize = 650;

/// Maximum number of multimapping alignments collected before filtering.
/// `IncludeDefine.h` L132.
pub const MAX_N_MULTMAP: usize = 10000;

/// Maximum search length for splice junction repeat flanking bases (`jjL`, `jjR`).
/// `IncludeDefine.h`: `MAX_SJ_REPEAT_SEARCH = 255`.
pub const MAX_SJ_REPEAT_SEARCH: usize = 255;

/// Spacer base inserted between mate 1 and reverse-complemented mate 2 in `Read1[0]`.
/// `IncludeDefine.h`: `MARK_FRAG_SPACER_BASE = 11`.
pub const MARK_FRAG_SPACER_BASE: u8 = 11;

/// Match score per base (`scoreMatch = 1`).
pub const SCORE_MATCH: i32 = 1;

/// Number of canonical/non-canonical splice motif classes (0..7).
pub const SJ_MOTIF_SIZE: usize = 7;

/// Sentinel value for unoccupied `winBin` slot (`uintWinBinMax = 65535`).
pub const WIN_BIN_MAX: u16 = u16::MAX;

/// Genome guard bytes prepended and appended to `Genome` in memory (`Genome_genomeLoad.cpp` L27).
pub const GENOME_GUARD_LEN: usize = 200;

/// Chromosome/junction boundary sentinel byte in `Genome` (`K - 1 = 5`).
pub const GENOME_SPACING_CHAR: u8 = 5;

/// `--outSAMstrandField` mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutSamStrandField {
    /// `None` (type = 0).
    None,
    /// `intronMotif` (type = 1): drops spliced alignments with undefined strand and emits `XS`.
    IntronMotif,
}

/// `--outFilterIntronMotifs` mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutFilterIntronMotifs {
    None,
    RemoveNoncanonical,
    RemoveNoncanonicalUnannotated,
}

/// `--outFilterIntronStrands` mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutFilterIntronStrands {
    None,
    RemoveInconsistentStrands,
}

/// `--outSJfilterReads` mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutSjFilterReads {
    All,
    Unique,
}

/// `--outSAMprimaryFlag` mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutSamPrimaryFlag {
    OneBestScore,
    AllBestScore,
}

/// `--twopassMode` setting (`Parameters.cpp` L816).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TwoPassMode {
    None,
    Basic,
}

/// `--quantTranscriptomeSAMoutput` setting (`Parameters.cpp` L915–927).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QuantTrSamOutput {
    /// `BanSingleEnd_BanIndels_ExtendSoftclip` (STAR default for RSEM).
    BanSingleEndBanIndelsExtendSoftclip,
    /// `BanSingleEnd` (`nf-core/rnaseq` / Salmon: allows indels & soft-clips).
    BanSingleEnd,
    /// `BanSingleEnd_ExtendSoftclip` (allows indels, extends soft-clips).
    BanSingleEndExtendSoftclip,
}

impl QuantTrSamOutput {
    #[inline]
    pub fn allow_indel(self) -> bool {
        matches!(self, Self::BanSingleEnd | Self::BanSingleEndExtendSoftclip)
    }

    #[inline]
    pub fn allow_soft_clip(self) -> bool {
        matches!(self, Self::BanSingleEnd)
    }

    #[inline]
    pub fn allow_single_end(self) -> bool {
        false
    }
}

/// Supported SAM/BAM auxiliary attributes in output order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SamAttr {
    Nh,
    Hi,
    As,
    NmLower, // nM
    Nm,      // NM
    Md,      // MD
    Rg,      // RG
    Xs,      // XS
    Jm,      // jM
    Ji,      // jI
}

/// Complete STAR 2.7.11b alignment parameters with exact `parametersDefault` defaults.
#[derive(Debug, Clone)]
pub struct StarParams {
    // --- General ---
    pub version_genome: String,
    pub run_thread_n: usize,
    pub run_rng_seed: u32,
    pub genome_dir: PathBuf,
    pub out_file_name_prefix: String,
    pub read_files_in: Vec<PathBuf>,

    // --- GTF & SJDB ---
    pub sjdb_gtf_file: Option<PathBuf>,
    pub sjdb_file_chr_start_end: Vec<PathBuf>,
    pub sjdb_gtf_chr_prefix: Option<String>,
    pub sjdb_gtf_feature_exon: String,
    pub sjdb_gtf_tag_exon_parent_transcript: String,
    pub sjdb_gtf_tag_exon_parent_gene: String,
    pub sjdb_gtf_tag_exon_parent_gene_name: Vec<String>,
    pub sjdb_gtf_tag_exon_parent_gene_type: Vec<String>,
    pub sjdb_overhang: u64,
    pub sjdb_overhang_user_set: bool,
    pub sjdb_score: i32,
    pub limit_sjdb_insert_nsj: usize,

    // --- Two-pass & Quantification ---
    pub twopass_mode: TwoPassMode,
    /// Optional cap on Pass-1 reads (`--twopass1readsN`; `None` = all reads / `-1`).
    pub twopass1_reads_n: Option<u64>,
    /// `--quantMode TranscriptomeSAM`.
    pub quant_tr_sam: bool,
    /// `--quantTranscriptomeSAMoutput`.
    pub quant_tr_sam_output: QuantTrSamOutput,
    /// `--quantTranscriptomeBAMcompression`.
    pub quant_tr_bam_compression: u8,
    /// Optional directory to dump `_STARgenome/` GTF + post-insert `sjdbInfo.txt` / `sjdbList.out.tab`.
    pub write_sjdb_dir: Option<PathBuf>,
    /// Optional path to write Pass-1 `<prefix>_STARpass1/SJ.out.tab` for debugging/gating.
    pub write_pass1_sj_path: Option<PathBuf>,

    // --- Read parsing ---
    pub read_name_separator_char: Vec<u8>,
    pub read_quality_score_base: u8,
    pub out_qs_conversion_add: i32,

    // --- Seeding ---
    pub seed_search_start_lmax: usize,
    pub seed_search_start_lmax_over_lread: f64,
    pub seed_search_lmax: usize,
    pub seed_multimap_nmax: usize,
    pub seed_per_read_nmax: usize,
    pub seed_per_window_nmax: usize,
    pub seed_split_min: usize,
    pub seed_map_min: usize,
    pub max_n_split: usize,

    // --- Windowing ---
    pub win_anchor_multimap_nmax: usize,
    pub win_bin_nbits: u32,
    pub win_anchor_dist_nbins: usize,
    pub win_flank_nbins: usize,
    pub align_windows_per_read_nmax: usize,
    pub align_transcripts_per_window_nmax: usize,
    pub align_transcripts_per_read_nmax: usize,

    // --- Derived windowing (populated after genome load) ---
    pub win_bin_chr_nbits: u32,
    pub win_bin_n: usize,

    // --- Alignment & splicing ---
    pub align_intron_min: u64,
    pub align_intron_max: u64,
    pub align_mates_gap_max: u64,
    pub align_sj_overhang_min: usize,
    pub align_sjdb_overhang_min: usize,
    /// Indexed by `(motif + 1) / 2`. `-1` in STAR CLI maps to `i32::MAX`.
    pub align_sj_stitch_mismatch_nmax: [i32; 4],
    pub align_spliced_mate_map_lmin: usize,
    pub align_spliced_mate_map_lmin_over_lmate: f64,
    /// `ext[mate][end]`: false = Local, true = EndToEnd.
    pub align_ends_ext: [[bool; 2]; 2],
    pub align_ends_protrude_n_bases_max: u64,
    pub align_soft_clip_at_reference_ends: bool,
    pub align_insertion_flush_right: bool,

    // --- Scoring ---
    pub score_gap: i32,
    pub score_gap_noncan: i32,
    pub score_gap_gcag: i32,
    pub score_gap_atac: i32,
    pub score_genomic_length_log2_scale: f64,
    pub score_del_open: i32,
    pub score_del_base: i32,
    pub score_ins_open: i32,
    pub score_ins_base: i32,
    pub score_stitch_sj_shift: i32,

    // --- Output filtering ---
    pub out_filter_multimap_score_range: i32,
    pub out_filter_multimap_nmax: usize,
    pub out_filter_mismatch_nmax: usize,
    pub out_filter_mismatch_nover_lmax: f64,
    pub out_filter_mismatch_nover_read_lmax: f64,
    pub out_filter_score_min: i32,
    pub out_filter_score_min_over_lread: f64,
    pub out_filter_match_nmin: usize,
    pub out_filter_match_nmin_over_lread: f64,
    pub out_filter_intron_motifs: OutFilterIntronMotifs,
    pub out_filter_intron_strands: OutFilterIntronStrands,

    // --- SJ.out.tab filtering ---
    pub out_sj_yes: bool,
    pub out_sj_filter_reads: OutSjFilterReads,
    pub out_sj_filter_overhang_min: [u32; 4],
    pub out_sj_filter_count_unique_min: [u32; 4],
    pub out_sj_filter_count_total_min: [u32; 4],
    pub out_sj_filter_dist_to_other_sj_min: [u64; 4],
    pub out_sj_filter_intron_max_vs_read_n: Vec<u64>,

    // --- SAM/BAM output ---
    pub out_sam_strand_field: OutSamStrandField,
    pub out_sam_attr_order: Vec<SamAttr>,
    /// Transcriptome BAM attribute order (`[NH, HI]` + optional `RG`; `Parameters_samAttributes.cpp` L46–47, L203).
    pub out_sam_attr_order_quant: Vec<SamAttr>,
    pub out_sam_attr_ih_start: u32,
    pub out_sam_attr_rg_line: Option<String>,
    pub out_sam_attr_rg_id: Option<String>,
    pub out_sam_primary_flag: OutSamPrimaryFlag,
    pub out_sam_mapq_unique: u8,
    pub out_sam_mult_nmax: usize,
    pub out_sam_tlen: u8,
    pub out_sam_flag_and: u16,
    pub out_sam_flag_or: u16,
    pub out_bam_compression: u8,
    pub command_line_co: Option<String>,
}

impl Default for StarParams {
    fn default() -> Self {
        Self {
            version_genome: "2.7.4a".to_string(),
            run_thread_n: 1,
            run_rng_seed: 777,
            genome_dir: PathBuf::new(),
            out_file_name_prefix: "./".to_string(),
            read_files_in: Vec::new(),

            sjdb_gtf_file: None,
            sjdb_file_chr_start_end: Vec::new(),
            sjdb_gtf_chr_prefix: None,
            sjdb_gtf_feature_exon: "exon".to_string(),
            sjdb_gtf_tag_exon_parent_transcript: "transcript_id".to_string(),
            sjdb_gtf_tag_exon_parent_gene: "gene_id".to_string(),
            sjdb_gtf_tag_exon_parent_gene_name: vec!["gene_name".to_string()],
            sjdb_gtf_tag_exon_parent_gene_type: vec![
                "gene_type".to_string(),
                "gene_biotype".to_string(),
            ],
            sjdb_overhang: 100,
            sjdb_overhang_user_set: false,
            sjdb_score: 2,
            limit_sjdb_insert_nsj: 1_000_000,

            twopass_mode: TwoPassMode::None,
            twopass1_reads_n: None,
            quant_tr_sam: false,
            quant_tr_sam_output: QuantTrSamOutput::BanSingleEndBanIndelsExtendSoftclip,
            quant_tr_bam_compression: 1,
            write_sjdb_dir: None,
            write_pass1_sj_path: None,

            read_name_separator_char: vec![b'/'],
            read_quality_score_base: 33,
            out_qs_conversion_add: 0,

            seed_search_start_lmax: 50,
            seed_search_start_lmax_over_lread: 1.0,
            seed_search_lmax: 0,
            seed_multimap_nmax: 10_000,
            seed_per_read_nmax: 1_000,
            seed_per_window_nmax: 50,
            seed_split_min: 12,
            seed_map_min: 5,
            max_n_split: 10,

            win_anchor_multimap_nmax: 50,
            win_bin_nbits: 16,
            win_anchor_dist_nbins: 9,
            win_flank_nbins: 4,
            align_windows_per_read_nmax: 10_000,
            align_transcripts_per_window_nmax: 100,
            align_transcripts_per_read_nmax: 10_000,

            win_bin_chr_nbits: 2,
            win_bin_n: 0,

            align_intron_min: 21,
            align_intron_max: 0,
            align_mates_gap_max: 0,
            align_sj_overhang_min: 5,
            align_sjdb_overhang_min: 3,
            align_sj_stitch_mismatch_nmax: [0, i32::MAX, 0, 0],
            align_spliced_mate_map_lmin: 0,
            align_spliced_mate_map_lmin_over_lmate: 0.66,
            align_ends_ext: [[false, false], [false, false]],
            align_ends_protrude_n_bases_max: 0,
            align_soft_clip_at_reference_ends: true,
            align_insertion_flush_right: false,

            score_gap: 0,
            score_gap_noncan: -8,
            score_gap_gcag: -4,
            score_gap_atac: -8,
            score_genomic_length_log2_scale: -0.25,
            score_del_open: -2,
            score_del_base: -2,
            score_ins_open: -2,
            score_ins_base: -2,
            score_stitch_sj_shift: 1,

            out_filter_multimap_score_range: 1,
            out_filter_multimap_nmax: 10,
            out_filter_mismatch_nmax: 10,
            out_filter_mismatch_nover_lmax: 0.3,
            out_filter_mismatch_nover_read_lmax: 1.0,
            out_filter_score_min: 0,
            out_filter_score_min_over_lread: 0.66,
            out_filter_match_nmin: 0,
            out_filter_match_nmin_over_lread: 0.66,
            out_filter_intron_motifs: OutFilterIntronMotifs::None,
            out_filter_intron_strands: OutFilterIntronStrands::RemoveInconsistentStrands,

            out_sj_yes: true,
            out_sj_filter_reads: OutSjFilterReads::All,
            out_sj_filter_overhang_min: [30, 12, 12, 12],
            out_sj_filter_count_unique_min: [3, 1, 1, 1],
            out_sj_filter_count_total_min: [3, 1, 1, 1],
            out_sj_filter_dist_to_other_sj_min: [10, 0, 5, 10],
            out_sj_filter_intron_max_vs_read_n: vec![50_000, 100_000, 200_000],

            out_sam_strand_field: OutSamStrandField::None,
            // Default `Standard` = NH HI AS nM
            out_sam_attr_order: vec![SamAttr::Nh, SamAttr::Hi, SamAttr::As, SamAttr::NmLower],
            out_sam_attr_order_quant: vec![SamAttr::Nh, SamAttr::Hi],
            out_sam_attr_ih_start: 1,
            out_sam_attr_rg_line: None,
            out_sam_attr_rg_id: None,
            out_sam_primary_flag: OutSamPrimaryFlag::OneBestScore,
            out_sam_mapq_unique: 255,
            out_sam_mult_nmax: usize::MAX,
            out_sam_tlen: 1,
            out_sam_flag_and: 0xFFFF,
            out_sam_flag_or: 0,
            out_bam_compression: 1,
            command_line_co: None,
        }
    }
}

impl StarParams {
    /// nf-core/scrnaseq Basic two-pass alignment with STAR defaults.
    pub fn scrnaseq_preset() -> Self {
        Self {
            twopass_mode: TwoPassMode::Basic,
            ..Self::default()
        }
    }

    /// Whether startup (Pass-1) on-the-fly SJDB insertion is active (`Parameters.cpp` L1003–1006).
    #[inline]
    pub fn sjdb_insert_pass1(&self) -> bool {
        self.sjdb_gtf_file.is_some() || !self.sjdb_file_chr_start_end.is_empty()
    }

    /// Whether Pass-2 on-the-fly SJDB insertion is active (`Parameters.cpp` L1007–1010).
    #[inline]
    pub fn sjdb_insert_pass2(&self) -> bool {
        self.twopass_mode == TwoPassMode::Basic
    }

    /// Apply STAR's derived parameter rules for SAM attributes (`Parameters_samAttributes.cpp`).
    /// Auto-appends `RG` if `out_sam_attr_rg_id` is set and `XS` if `out_sam_strand_field == IntronMotif`.
    pub fn finalize_sam_attributes(&mut self) {
        if self.out_sam_attr_rg_id.is_some() {
            if !self.out_sam_attr_order.contains(&SamAttr::Rg) {
                self.out_sam_attr_order.push(SamAttr::Rg);
            }
            if !self.out_sam_attr_order_quant.contains(&SamAttr::Rg) {
                self.out_sam_attr_order_quant.push(SamAttr::Rg);
            }
        }
        if self.out_sam_strand_field == OutSamStrandField::IntronMotif
            && !self.out_sam_attr_order.contains(&SamAttr::Xs)
        {
            self.out_sam_attr_order.push(SamAttr::Xs);
        }
    }

    /// Parse a `--outSAMattrRGline` value (space- or tab-separated `KEY:VAL` tokens),
    /// setting `out_sam_attr_rg_line` (tab-joined) and `out_sam_attr_rg_id` (value of `ID:`).
    pub fn set_rg_line(&mut self, tokens: &[String]) {
        if tokens.is_empty() || (tokens.len() == 1 && tokens[0] == "-") {
            self.out_sam_attr_rg_line = None;
            self.out_sam_attr_rg_id = None;
            return;
        }
        let mut id = None;
        for tok in tokens {
            if let Some(val) = tok.strip_prefix("ID:") {
                id = Some(val.to_string());
            }
        }
        self.out_sam_attr_rg_line = Some(tokens.join("\t"));
        self.out_sam_attr_rg_id = id;
    }

    /// Parse `--outSAMattributes` tokens (`Standard`, `All`, `None`, or explicit tag list).
    pub fn parse_sam_attributes(&mut self, tokens: &[String]) -> Result<(), String> {
        let mut order = Vec::new();
        for tok in tokens {
            match tok.as_str() {
                "None" => {
                    order.clear();
                    break;
                }
                "Standard" => {
                    order.extend_from_slice(&[
                        SamAttr::Nh,
                        SamAttr::Hi,
                        SamAttr::As,
                        SamAttr::NmLower,
                    ]);
                }
                "All" => {
                    order.extend_from_slice(&[
                        SamAttr::Nh,
                        SamAttr::Hi,
                        SamAttr::As,
                        SamAttr::NmLower,
                        SamAttr::Nm,
                        SamAttr::Md,
                        SamAttr::Jm,
                        SamAttr::Ji,
                    ]);
                }
                "NH" => order.push(SamAttr::Nh),
                "HI" => order.push(SamAttr::Hi),
                "AS" => order.push(SamAttr::As),
                "nM" => order.push(SamAttr::NmLower),
                "NM" => order.push(SamAttr::Nm),
                "MD" => order.push(SamAttr::Md),
                "RG" => {
                    order.push(SamAttr::Rg);
                    if !self.out_sam_attr_order_quant.contains(&SamAttr::Rg) {
                        self.out_sam_attr_order_quant.push(SamAttr::Rg);
                    }
                }
                "XS" => order.push(SamAttr::Xs),
                "jM" => order.push(SamAttr::Jm),
                "jI" => order.push(SamAttr::Ji),
                other => return Err(format!("unsupported --outSAMattributes tag: {other}")),
            }
        }
        self.out_sam_attr_order = order;
        Ok(())
    }

    /// Derive window-binning parameters after genome load (`Genome_genomeLoad.cpp` L382–410).
    pub fn derive_window_params(&mut self, n_genome: u64, g_chr_bin_nbits: u32) {
        if self.align_intron_max != 0 || self.align_mates_gap_max != 0 {
            let gap_base = self
                .align_intron_max
                .max(4)
                .max(if self.align_mates_gap_max == 0 {
                    1000
                } else {
                    self.align_mates_gap_max
                });
            let mut bits = (((gap_base / 4) as f64).log2() + 0.5).floor() as u32;
            let min_bits = (((n_genome / 40_000 + 1) as f64).log2() + 0.5).floor() as u32;
            bits = bits.max(min_bits);
            self.win_bin_nbits = bits;
        }
        if self.win_bin_nbits > g_chr_bin_nbits {
            self.win_bin_nbits = g_chr_bin_nbits;
        }
        if self.align_intron_max != 0 || self.align_mates_gap_max != 0 {
            let max_gap = self.align_intron_max.max(self.align_mates_gap_max);
            self.win_flank_nbins = (max_gap / (1u64 << self.win_bin_nbits) + 1) as usize;
            self.win_anchor_dist_nbins = 2 * self.win_flank_nbins;
        }
        self.win_bin_chr_nbits = g_chr_bin_nbits - self.win_bin_nbits;
        self.win_bin_n = (n_genome / (1u64 << self.win_bin_nbits) + 1) as usize;
    }

    /// Preset matching the `nf-core/rnaseq 3.27.0` STAR invocation (without GTF/2-pass flags).
    pub fn rnaseq_preset() -> Self {
        let mut p = Self {
            run_rng_seed: 0,
            out_filter_multimap_nmax: 20,
            align_sjdb_overhang_min: 1,
            out_sam_strand_field: OutSamStrandField::IntronMotif,
            out_sam_attr_order: vec![
                SamAttr::Nh,
                SamAttr::Hi,
                SamAttr::As,
                SamAttr::Nm,
                SamAttr::Md,
            ],
            quant_tr_sam_output: QuantTrSamOutput::BanSingleEnd,
            ..Self::default()
        };
        p.finalize_sam_attributes();
        p
    }
}
