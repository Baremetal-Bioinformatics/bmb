//! Exact `CUSTOM_TX2GENE` and `TXIMETA_TXIMPORT` (`tximport 1.30.0`, R 4.3.3) implementation
//! producing all 10 deterministic `salmon.merged.*.tsv` files.
//!
//! Outputs:
//! - `salmon.merged.tx2gene.tsv` (filtered-GTF first-seen order)
//! - `salmon.merged.tx2gene_augmented.tsv` (`quant.sf` order, self-mapped extras appended)
//! - `salmon.merged.transcript_{counts,tpm,lengths}.tsv` (`quant.sf` order)
//! - `salmon.merged.gene_{counts,tpm,lengths}.tsv` (C-locale sorted `gene_id`, extras stripped)
//! - `salmon.merged.gene_counts_{scaled,length_scaled}.tsv`

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use crate::r_fmt::{DoubleDouble, write_r_double};

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// One row of `salmon.merged.tx2gene.tsv` / `salmon.merged.tx2gene_augmented.tsv`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tx2GeneRow {
    pub transcript_id: String,
    pub gene_id: String,
    pub gene_name: String,
}

/// Parse GTF column 9 attributes identically to `CUSTOM_TX2GENE`'s Python `parse_attributes`:
/// strip whitespace, split on `;`, strip each token, split on first `' '`, remove all `"`.
fn parse_gtf_attributes_py(col9: &str) -> Vec<(&str, String)> {
    let mut out = Vec::new();
    for attr in col9.trim().split(';') {
        let attr = attr.trim();
        if attr.is_empty() {
            continue;
        }
        if let Some((key, val)) = attr.split_once(' ') {
            let cleaned = val.replace('"', "");
            out.push((key, cleaned));
        }
    }
    out
}

/// `CUSTOM_TX2GENE`: build `tx2gene` rows in filtered-GTF first-seen order, deduplicating on
/// `(transcript_id, gene_id)` and falling back `gene_name` to `gene_id` when absent.
pub fn build_tx2gene<R: BufRead>(mut filtered_gtf: R) -> io::Result<Vec<Tx2GeneRow>> {
    let mut seen: HashSet<(String, String)> = HashSet::new();
    let mut rows: Vec<Tx2GeneRow> = Vec::new();
    let mut line = String::with_capacity(1024);

    loop {
        line.clear();
        if filtered_gtf.read_line(&mut line)? == 0 {
            break;
        }
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let trimmed = line.trim_end_matches(['\r', '\n']);
        let mut cols = trimmed.split('\t');
        let Some(col9) = cols.nth(8) else { continue };

        let mut tx_id: Option<String> = None;
        let mut gene_id: Option<String> = None;
        let mut gene_name: Option<String> = None;

        for (k, v) in parse_gtf_attributes_py(col9) {
            match k {
                "transcript_id" => tx_id = Some(v),
                "gene_id" => gene_id = Some(v),
                "gene_name" => gene_name = Some(v),
                _ => {}
            }
        }

        let (Some(tx_id), Some(gene_id)) = (tx_id, gene_id) else {
            continue;
        };
        if tx_id.is_empty() || gene_id.is_empty() {
            continue;
        }
        let key = (tx_id.clone(), gene_id.clone());
        if seen.insert(key) {
            let gname = match gene_name {
                Some(n) if !n.is_empty() => n,
                _ => gene_id.clone(),
            };
            rows.push(Tx2GeneRow {
                transcript_id: tx_id,
                gene_id,
                gene_name: gname,
            });
        }
    }
    Ok(rows)
}

/// Write `salmon.merged.tx2gene.tsv` or `salmon.merged.tx2gene_augmented.tsv`.
pub fn write_tx2gene<W: Write>(rows: &[Tx2GeneRow], out: W) -> io::Result<()> {
    let mut w = BufWriter::new(out);
    w.write_all(b"transcript_id\tgene_id\tgene_name\n")?;
    for r in rows {
        w.write_all(r.transcript_id.as_bytes())?;
        w.write_all(b"\t")?;
        w.write_all(r.gene_id.as_bytes())?;
        w.write_all(b"\t")?;
        w.write_all(r.gene_name.as_bytes())?;
        w.write_all(b"\n")?;
    }
    w.flush()
}

/// Parsed Salmon `quant.sf` for a single sample (exact IEEE-754 `f64` values parsed from
/// the text `quant.sf`, matching `tximport` input).
#[derive(Clone, Debug)]
pub struct SampleQuant {
    pub sample_name: String,
    pub tx_ids: Vec<String>,
    pub effective_length: Vec<f64>,
    pub tpm: Vec<f64>,
    pub num_reads: Vec<f64>,
}

impl SampleQuant {
    pub fn read_file(sample_name: impl Into<String>, path: &Path) -> io::Result<Self> {
        Self::from_reader(sample_name, BufReader::new(File::open(path)?))
    }

    pub fn from_reader<R: BufRead>(
        sample_name: impl Into<String>,
        mut reader: R,
    ) -> io::Result<Self> {
        let mut line = String::with_capacity(256);
        if reader.read_line(&mut line)? == 0 {
            return Err(invalid("empty quant.sf"));
        }
        let mut tx_ids = Vec::new();
        let mut effective_length = Vec::new();
        let mut tpm = Vec::new();
        let mut num_reads = Vec::new();

        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            let s = line.trim_end_matches(['\r', '\n']);
            if s.is_empty() {
                continue;
            }
            let mut cols = s.split('\t');
            let name = cols
                .next()
                .ok_or_else(|| invalid("quant.sf missing Name"))?;
            let _len = cols
                .next()
                .ok_or_else(|| invalid("quant.sf missing Length"))?;
            let eff_s = cols
                .next()
                .ok_or_else(|| invalid("quant.sf missing EffectiveLength"))?;
            let tpm_s = cols.next().ok_or_else(|| invalid("quant.sf missing TPM"))?;
            let reads_s = cols
                .next()
                .ok_or_else(|| invalid("quant.sf missing NumReads"))?;

            tx_ids.push(name.to_owned());
            effective_length.push(
                eff_s
                    .parse::<f64>()
                    .map_err(|_| invalid(format!("quant.sf bad EffectiveLength: {eff_s}")))?,
            );
            tpm.push(
                tpm_s
                    .parse::<f64>()
                    .map_err(|_| invalid(format!("quant.sf bad TPM: {tpm_s}")))?,
            );
            num_reads.push(
                reads_s
                    .parse::<f64>()
                    .map_err(|_| invalid(format!("quant.sf bad NumReads: {reads_s}")))?,
            );
        }

        Ok(Self {
            sample_name: sample_name.into(),
            tx_ids,
            effective_length,
            tpm,
            num_reads,
        })
    }
}

/// All 10 merged Salmon tables computed in memory.
#[derive(Clone, Debug)]
pub struct MergedSalmon {
    pub sample_names: Vec<String>,
    pub tx2gene: Vec<Tx2GeneRow>,
    pub tx2gene_augmented: Vec<Tx2GeneRow>,
    /// Transcript-level matrices in `quant.sf` order: `[tx_idx][sample_idx]`.
    pub tx_counts: Vec<Vec<f64>>,
    pub tx_tpm: Vec<Vec<f64>>,
    pub tx_lengths: Vec<Vec<f64>>,
    /// Gene-level row metadata in C-locale sorted `gene_id` order (with `extra` stripped).
    pub genes: Vec<(String, String)>,
    /// Gene-level matrices: `[gene_idx][sample_idx]`.
    pub gene_counts: Vec<Vec<f64>>,
    pub gene_tpm: Vec<Vec<f64>>,
    pub gene_lengths: Vec<Vec<f64>>,
    pub gene_counts_scaled: Vec<Vec<f64>>,
    pub gene_counts_length_scaled: Vec<Vec<f64>>,
}

/// Run `TXIMETA_TXIMPORT` summarization across 1 or more samples.
///
/// `samples` should already be in desired column order (nf-core sorts `quants/*/quant.sf`
/// paths in C-locale ASCII byte order).
pub fn merge_salmon(tx2gene: Vec<Tx2GeneRow>, samples: &[SampleQuant]) -> io::Result<MergedSalmon> {
    if samples.is_empty() {
        return Err(invalid("merge_salmon requires at least 1 sample"));
    }
    let n_samples = samples.len();
    let sample_names: Vec<String> = samples.iter().map(|s| s.sample_name.clone()).collect();
    let ref_tx_ids = &samples[0].tx_ids;
    let n_tx = ref_tx_ids.len();

    // Map each sample's transcript order to sample 0's `quant.sf` order (if identical, identity map).
    let mut tx_counts = vec![vec![0.0f64; n_samples]; n_tx];
    let mut tx_tpm = vec![vec![0.0f64; n_samples]; n_tx];
    let mut tx_lengths = vec![vec![0.0f64; n_samples]; n_tx];

    for (s_idx, sample) in samples.iter().enumerate() {
        if sample.tx_ids == *ref_tx_ids {
            for t in 0..n_tx {
                tx_counts[t][s_idx] = sample.num_reads[t];
                tx_tpm[t][s_idx] = sample.tpm[t];
                tx_lengths[t][s_idx] = sample.effective_length[t];
            }
        } else {
            let mut map: HashMap<&str, usize> = HashMap::with_capacity(sample.tx_ids.len());
            for (i, id) in sample.tx_ids.iter().enumerate() {
                map.entry(id.as_str()).or_insert(i);
            }
            for (t, id) in ref_tx_ids.iter().enumerate() {
                let &src = map.get(id.as_str()).ok_or_else(|| {
                    invalid(format!(
                        "transcript '{id}' missing in sample '{}'",
                        sample.sample_name
                    ))
                })?;
                tx_counts[t][s_idx] = sample.num_reads[src];
                tx_tpm[t][s_idx] = sample.tpm[src];
                tx_lengths[t][s_idx] = sample.effective_length[src];
            }
        }
    }

    // Build lookup from `tx2gene` (first-seen matches R's `match(txId, tx2gene$tx)`).
    let mut tx_lookup: HashMap<&str, usize> = HashMap::with_capacity(tx2gene.len());
    for (i, row) in tx2gene.iter().enumerate() {
        tx_lookup.entry(row.transcript_id.as_str()).or_insert(i);
    }

    // Build `tx2gene_augmented` in `quant.sf` order and track `extra` transcripts.
    let mut tx2gene_augmented = Vec::with_capacity(n_tx);
    let mut extra_set: HashSet<String> = HashSet::new();
    for tx_id in ref_tx_ids {
        if let Some(&idx) = tx_lookup.get(tx_id.as_str()) {
            tx2gene_augmented.push(tx2gene[idx].clone());
        } else {
            extra_set.insert(tx_id.clone());
            tx2gene_augmented.push(Tx2GeneRow {
                transcript_id: tx_id.clone(),
                gene_id: tx_id.clone(),
                gene_name: tx_id.clone(),
            });
        }
    }

    // Collect unique genes (including `extra`!) and first-seen `gene_name` in `quant.sf` order.
    let mut gene_first_name: HashMap<&str, &str> = HashMap::new();
    for row in &tx2gene_augmented {
        gene_first_name
            .entry(row.gene_id.as_str())
            .or_insert(row.gene_name.as_str());
    }

    let mut all_gene_ids: Vec<String> = gene_first_name.keys().map(|&k| k.to_owned()).collect();
    // C-locale ASCII byte order (`Sys.setlocale("LC_COLLATE", "C")`, `rowsum(..., reorder=TRUE)`).
    all_gene_ids.sort_by(|a, b| a.as_bytes().cmp(b.as_bytes()));

    let n_genes_all = all_gene_ids.len();
    let mut gene_to_idx: HashMap<&str, usize> = HashMap::with_capacity(n_genes_all);
    for (i, gid) in all_gene_ids.iter().enumerate() {
        gene_to_idx.insert(gid.as_str(), i);
    }

    // `summarizeToGene`: `rowsum(..., reorder=TRUE)` uses standard `f64` addition in
    // `quant.sf` order, while `tapply(..., mean)`, `rowMeans`, and `colSums` accumulate in
    // R's `LDOUBLE` (`float128` on aarch64), reproduced here with 106-bit `DoubleDouble`.
    let mut abundance = vec![vec![0.0f64; n_samples]; n_genes_all];
    let mut counts = vec![vec![0.0f64; n_samples]; n_genes_all];
    let mut weighted_len = vec![vec![0.0f64; n_samples]; n_genes_all];
    let mut sum_ave_tx_len = vec![DoubleDouble::ZERO; n_genes_all];
    let mut tx_count_per_gene = vec![0usize; n_genes_all];

    for (t, row) in tx2gene_augmented.iter().enumerate() {
        let g = gene_to_idx[row.gene_id.as_str()];
        tx_count_per_gene[g] += 1;
        let mut len_sum_s = DoubleDouble::ZERO;
        for s in 0..n_samples {
            let a = tx_tpm[t][s];
            let c = tx_counts[t][s];
            let l = tx_lengths[t][s];
            abundance[g][s] += a;
            counts[g][s] += c;
            weighted_len[g][s] += a * l;
            len_sum_s.add_f64(l);
        }
        let ave_tx = len_sum_s.div_f64(n_samples as f64).to_f64();
        sum_ave_tx_len[g].add_f64(ave_tx);
    }

    // Effective gene length + `replaceMissingLength`.
    let mut length = vec![vec![0.0f64; n_samples]; n_genes_all];
    for g in 0..n_genes_all {
        let mut any_nan = false;
        let mut valid_count = 0usize;
        let mut log_sum = DoubleDouble::ZERO;
        for s in 0..n_samples {
            let v = weighted_len[g][s] / abundance[g][s];
            length[g][s] = v;
            if v.is_nan() {
                any_nan = true;
            } else {
                valid_count += 1;
                log_sum.add_f64(v.ln());
            }
        }
        if any_nan {
            if valid_count == 0 {
                let ave = sum_ave_tx_len[g]
                    .div_f64(tx_count_per_gene[g] as f64)
                    .to_f64();
                length[g].fill(ave);
            } else {
                let gm = log_sum.div_f64(valid_count as f64).to_f64().exp();
                for slot in &mut length[g] {
                    if slot.is_nan() {
                        *slot = gm;
                    }
                }
            }
        }
    }

    // `makeCountsFromAbundance` BEFORE stripping `extra` fake genes!
    // R `colSums()` accumulates in `LDOUBLE`.
    let mut counts_sum_dd = vec![DoubleDouble::ZERO; n_samples];
    for row in &counts {
        for (sum, &c) in counts_sum_dd.iter_mut().zip(row.iter()) {
            sum.add_f64(c);
        }
    }
    let counts_sum: Vec<f64> = counts_sum_dd.iter().map(|d| d.to_f64()).collect();

    // 1. scaledTPM
    let mut new_sum_s_dd = vec![DoubleDouble::ZERO; n_samples];
    for row in &abundance {
        for (sum, &a) in new_sum_s_dd.iter_mut().zip(row.iter()) {
            sum.add_f64(a);
        }
    }
    let scale_s: Vec<f64> = (0..n_samples)
        .map(|s| counts_sum[s] / new_sum_s_dd[s].to_f64())
        .collect();
    let mut counts_scaled_all = vec![vec![0.0f64; n_samples]; n_genes_all];
    for g in 0..n_genes_all {
        for s in 0..n_samples {
            counts_scaled_all[g][s] = abundance[g][s] * scale_s[s];
        }
    }

    // 2. lengthScaledTPM
    let mut new_counts_ls = vec![vec![0.0f64; n_samples]; n_genes_all];
    let mut new_sum_ls_dd = vec![DoubleDouble::ZERO; n_samples];
    for g in 0..n_genes_all {
        let mut lsum = DoubleDouble::ZERO;
        for &l in &length[g] {
            lsum.add_f64(l);
        }
        let mu_g = lsum.div_f64(n_samples as f64).to_f64();
        for s in 0..n_samples {
            let v = abundance[g][s] * mu_g;
            new_counts_ls[g][s] = v;
            new_sum_ls_dd[s].add_f64(v);
        }
    }
    let scale_ls: Vec<f64> = (0..n_samples)
        .map(|s| counts_sum[s] / new_sum_ls_dd[s].to_f64())
        .collect();
    let mut counts_length_scaled_all = vec![vec![0.0f64; n_samples]; n_genes_all];
    for g in 0..n_genes_all {
        for s in 0..n_samples {
            counts_length_scaled_all[g][s] = new_counts_ls[g][s] * scale_ls[s];
        }
    }

    // Filter out `extra` from gene-level matrices.
    let mut genes = Vec::with_capacity(n_genes_all);
    let mut gene_counts = Vec::with_capacity(n_genes_all);
    let mut gene_tpm = Vec::with_capacity(n_genes_all);
    let mut gene_lengths = Vec::with_capacity(n_genes_all);
    let mut gene_counts_scaled = Vec::with_capacity(n_genes_all);
    let mut gene_counts_length_scaled = Vec::with_capacity(n_genes_all);

    for (g, gid) in all_gene_ids.iter().enumerate() {
        if extra_set.contains(gid) {
            continue;
        }
        let gname = gene_first_name[gid.as_str()].to_owned();
        genes.push((gid.clone(), gname));
        gene_counts.push(std::mem::take(&mut counts[g]));
        gene_tpm.push(std::mem::take(&mut abundance[g]));
        gene_lengths.push(std::mem::take(&mut length[g]));
        gene_counts_scaled.push(std::mem::take(&mut counts_scaled_all[g]));
        gene_counts_length_scaled.push(std::mem::take(&mut counts_length_scaled_all[g]));
    }

    Ok(MergedSalmon {
        sample_names,
        tx2gene,
        tx2gene_augmented,
        tx_counts,
        tx_tpm,
        tx_lengths,
        genes,
        gene_counts,
        gene_tpm,
        gene_lengths,
        gene_counts_scaled,
        gene_counts_length_scaled,
    })
}

fn write_tsv_table<'a, W: Write>(
    col1_header: &str,
    col2_header: &str,
    sample_names: &[String],
    keys: impl Iterator<Item = (&'a str, &'a str)>,
    values: &[Vec<f64>],
    out: W,
) -> io::Result<()> {
    let mut w = BufWriter::new(out);
    w.write_all(col1_header.as_bytes())?;
    w.write_all(b"\t")?;
    w.write_all(col2_header.as_bytes())?;
    for s in sample_names {
        w.write_all(b"\t")?;
        w.write_all(s.as_bytes())?;
    }
    w.write_all(b"\n")?;

    let mut num_buf = String::with_capacity(32);
    for ((k1, k2), vals) in keys.zip(values.iter()) {
        w.write_all(k1.as_bytes())?;
        w.write_all(b"\t")?;
        w.write_all(k2.as_bytes())?;
        for &v in vals {
            w.write_all(b"\t")?;
            num_buf.clear();
            write_r_double(&mut num_buf, v);
            w.write_all(num_buf.as_bytes())?;
        }
        w.write_all(b"\n")?;
    }
    w.flush()
}

impl MergedSalmon {
    /// Write all 10 `salmon.merged.*.tsv` files into `out_dir`.
    pub fn write_all(&self, out_dir: &Path) -> io::Result<()> {
        std::fs::create_dir_all(out_dir)?;

        write_tx2gene(
            &self.tx2gene,
            File::create(out_dir.join("salmon.merged.tx2gene.tsv"))?,
        )?;
        write_tx2gene(
            &self.tx2gene_augmented,
            File::create(out_dir.join("salmon.merged.tx2gene_augmented.tsv"))?,
        )?;

        let tx_keys = || {
            self.tx2gene_augmented
                .iter()
                .map(|r| (r.transcript_id.as_str(), r.gene_id.as_str()))
        };
        write_tsv_table(
            "tx",
            "gene_id",
            &self.sample_names,
            tx_keys(),
            &self.tx_counts,
            File::create(out_dir.join("salmon.merged.transcript_counts.tsv"))?,
        )?;
        write_tsv_table(
            "tx",
            "gene_id",
            &self.sample_names,
            tx_keys(),
            &self.tx_tpm,
            File::create(out_dir.join("salmon.merged.transcript_tpm.tsv"))?,
        )?;
        write_tsv_table(
            "tx",
            "gene_id",
            &self.sample_names,
            tx_keys(),
            &self.tx_lengths,
            File::create(out_dir.join("salmon.merged.transcript_lengths.tsv"))?,
        )?;

        let gene_keys = || self.genes.iter().map(|(g, n)| (g.as_str(), n.as_str()));
        write_tsv_table(
            "gene_id",
            "gene_name",
            &self.sample_names,
            gene_keys(),
            &self.gene_counts,
            File::create(out_dir.join("salmon.merged.gene_counts.tsv"))?,
        )?;
        write_tsv_table(
            "gene_id",
            "gene_name",
            &self.sample_names,
            gene_keys(),
            &self.gene_tpm,
            File::create(out_dir.join("salmon.merged.gene_tpm.tsv"))?,
        )?;
        write_tsv_table(
            "gene_id",
            "gene_name",
            &self.sample_names,
            gene_keys(),
            &self.gene_lengths,
            File::create(out_dir.join("salmon.merged.gene_lengths.tsv"))?,
        )?;
        write_tsv_table(
            "gene_id",
            "gene_name",
            &self.sample_names,
            gene_keys(),
            &self.gene_counts_scaled,
            File::create(out_dir.join("salmon.merged.gene_counts_scaled.tsv"))?,
        )?;
        write_tsv_table(
            "gene_id",
            "gene_name",
            &self.sample_names,
            gene_keys(),
            &self.gene_counts_length_scaled,
            File::create(out_dir.join("salmon.merged.gene_counts_length_scaled.tsv"))?,
        )?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn tx2gene_and_merge_single_and_multi_sample() {
        let gtf = concat!(
            "chr1\tS\texon\t1\t10\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"GeneB\";\n",
            "chr1\tS\texon\t1\t10\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1a\"; gene_name \"GeneA\";\n",
            "chr1\tS\texon\t20\t30\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1b\"; gene_name \"GeneA\";\n",
        );
        let tx2gene = build_tx2gene(Cursor::new(gtf)).unwrap();
        assert_eq!(tx2gene.len(), 3);
        assert_eq!(tx2gene[0].transcript_id, "T2");

        // quant.sf has different order (T1a, T1b, T2)
        let q1 = concat!(
            "Name\tLength\tEffectiveLength\tTPM\tNumReads\n",
            "T1a\t1000\t800.000\t60.000000\t30.000\n",
            "T1b\t500\t400.000\t40.000000\t10.000\n",
            "T2\t600\t500.000\t0.000000\t0.000\n",
        );
        let q2 = concat!(
            "Name\tLength\tEffectiveLength\tTPM\tNumReads\n",
            "T1a\t1000\t900.000\t0.000000\t0.000\n",
            "T1b\t500\t300.000\t0.000000\t0.000\n",
            "T2\t600\t500.000\t100.000000\t50.000\n",
        );
        let s1 = SampleQuant::from_reader("S1", Cursor::new(q1)).unwrap();
        let s2 = SampleQuant::from_reader("S2", Cursor::new(q2)).unwrap();

        let merged = merge_salmon(tx2gene, &[s1, s2]).unwrap();
        // Augmented is in quant.sf order
        assert_eq!(merged.tx2gene_augmented[0].transcript_id, "T1a");
        // Genes are C-locale sorted: G1, G2
        assert_eq!(merged.genes[0], ("G1".to_owned(), "GeneA".to_owned()));
        assert_eq!(merged.genes[1], ("G2".to_owned(), "GeneB".to_owned()));
        // G1 sample 0: weighted len = (60*800 + 40*400) / 100 = 640
        assert!((merged.gene_lengths[0][0] - 640.0).abs() < 1e-12);
        // G1 sample 1 was NaN, replaced by geometric mean of valid samples = 640
        assert!((merged.gene_lengths[0][1] - 640.0).abs() < 1e-12);
        // G2 sample 0 was NaN, sample 1 was 500 -> replaced by 500
        assert!((merged.gene_lengths[1][0] - 500.0).abs() < 1e-12);
        assert!((merged.gene_counts[0][0] - 40.0).abs() < 1e-12);
        assert!((merged.gene_counts[1][1] - 50.0).abs() < 1e-12);
    }
}
