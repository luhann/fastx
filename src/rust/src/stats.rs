use std::{cmp::Reverse, path::Path};

use needletail::parser::Format;

use crate::{nx::calc_nx, reader::open_fastx};

#[derive(Default, Debug)]
struct BaseStats {
    gc: u64,
    at: u64,
    ambiguous: u64,
}

#[derive(Debug, Clone, Default)]
pub struct FileStats {
    // Identity & totals
    pub file: String,
    pub format: Option<String>,
    pub num_seqs: u64,
    pub total_bp: u64,

    // Length & MAG contiguity
    pub min_len: Option<u64>,
    pub mean_len: Option<f64>,
    pub max_len: Option<u64>,
    pub n50: Option<u64>,
    pub l50: Option<u64>, // 1-based count of contigs needed to reach >= 50% total_bp
    pub n90: Option<u64>,
    pub l90: Option<u64>,
    pub aun: Option<f64>, // sum(len^2) / total_bp

    // Base composition
    pub gc_cnt: u64,
    pub gc_pct: Option<f64>,
    pub n_cnt: u64,
    pub n_pct: Option<f64>,

    // Read quality (Some(...) for FASTQ with total_bp > 0; None for FASTA)
    pub mean_q: Option<f64>,  // -10 * log10(mean_error_prob)
    pub q20_pct: Option<f64>, // % bases with Q >= 20
    pub q30_pct: Option<f64>, // % bases with Q >= 30
}

fn count_bases(seq: &[u8]) -> BaseStats {
    let mut stats = BaseStats::default();

    for &b in seq {
        match b.to_ascii_uppercase() {
            b'G' | b'C' => stats.gc += 1,
            b'A' | b'T' | b'U' => stats.at += 1,
            b'N' => stats.ambiguous += 1,
            _ => {}
        }
    }

    stats
}

fn build_err_lut(phred_offset: u8) -> [f64; 256] {
    let err_lut: [f64; 256] = std::array::from_fn(|b| {
        let q = (b as i32 - phred_offset as i32).max(0);
        10f64.powf(-(f64::from(q)) / 10.0)
    });

    err_lut
}

/// 4-way byte histogram for file-wide FASTQ quality counts.
/// Splitting into 4 lanes avoids CPU store-to-load stalls on runs like "IIIIIIII".
struct QualHistogram {
    lanes: [[u64; 256]; 4],
}

impl Default for QualHistogram {
    fn default() -> Self {
        Self {
            lanes: [[0u64; 256]; 4],
        }
    }
}

impl QualHistogram {
    #[inline]
    fn add(&mut self, qual: &[u8]) {
        let mut chunks = qual.chunks_exact(4);
        for c in &mut chunks {
            self.lanes[0][c[0] as usize] += 1;
            self.lanes[1][c[1] as usize] += 1;
            self.lanes[2][c[2] as usize] += 1;
            self.lanes[3][c[3] as usize] += 1;
        }
        for &b in chunks.remainder() {
            self.lanes[0][b as usize] += 1;
        }
    }

    fn summarize(
        &self,
        path: &Path,
        phred_offset: u8,
        num_bases: u64,
    ) -> Result<(f64, f64, f64), String> {
        let mut counts = [0u64; 256];
        for b in 0..256 {
            counts[b] = self.lanes[0][b] + self.lanes[1][b] + self.lanes[2][b] + self.lanes[3][b];
        }

        let offset = usize::from(phred_offset);
        if let Some(bad) = (0..offset).find(|&b| counts[b] > 0) {
            return Err(format!(
                "{}: quality byte {} is below phred_offset {}",
                path.display(),
                bad,
                phred_offset
            ));
        }

        let q20: u64 = counts.get(offset + 20..).map_or(0, |s| s.iter().sum());
        let q30: u64 = counts.get(offset + 30..).map_or(0, |s| s.iter().sum());
        let err_lut = build_err_lut(phred_offset);
        let err_sum: f64 = (offset..256).map(|b| counts[b] as f64 * err_lut[b]).sum();

        let bases_f = num_bases as f64;
        Ok((
            -10.0 * (err_sum / bases_f).log10(),
            100.0 * q20 as f64 / bases_f,
            100.0 * q30 as f64 / bases_f,
        ))
    }
}

/// Per-record quality scoring for `contig_stats` (validates upfront so loops vectorize/unroll).
fn score_record_qual(
    qual: &[u8],
    phred_offset: u8,
    err_lut: &[f64; 256],
    path: &Path,
) -> Result<(f64, f64, f64), String> {
    if let Some(&bad) = qual.iter().find(|&&b| b < phred_offset) {
        return Err(format!(
            "{}: quality byte {} is below phred_offset {}",
            path.display(),
            bad,
            phred_offset
        ));
    }

    let (mut q20, mut q30) = (0u64, 0u64);
    for chunk in qual.chunks(255) {
        let (mut c20, mut c30) = (0u8, 0u8);
        for &b in chunk {
            let q = b - phred_offset; // safe: already checked every b >= phred_offset
            c20 += u8::from(q >= 20);
            c30 += u8::from(q >= 30);
        }
        q20 += u64::from(c20);
        q30 += u64::from(c30);
    }

    let mut chunks = qual.chunks_exact(4);
    let (mut e0, mut e1, mut e2, mut e3) = (0.0, 0.0, 0.0, 0.0);
    for c in &mut chunks {
        e0 += err_lut[c[0] as usize];
        e1 += err_lut[c[1] as usize];
        e2 += err_lut[c[2] as usize];
        e3 += err_lut[c[3] as usize];
    }
    for &b in chunks.remainder() {
        e0 += err_lut[b as usize];
    }

    let len_f = qual.len() as f64;
    let err_sum = (e0 + e1) + (e2 + e3);
    Ok((
        -10.0 * (err_sum / len_f).log10(),
        100.0 * q20 as f64 / len_f,
        100.0 * q30 as f64 / len_f,
    ))
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct ContigStats {
    pub id: String,
    pub length: u64,
    pub gc_cnt: u64,
    pub gc_pct: f64,
    pub n_cnt: u64,
    pub n_pct: f64,
    pub mean_q: Option<f64>,
    pub q20_pct: Option<f64>,
    pub q30_pct: Option<f64>,
}

pub fn contig_stats(
    path: &Path,
    min_len: usize,
    phred_offset: u8,
) -> Result<Vec<ContigStats>, String> {
    let fastx_file = match open_fastx(path) {
        Ok(Some(r)) => r,
        Ok(None) => return Ok(Vec::new()),
        Err(e) => return Err(format!("{}: {}", path.display(), e)),
    };

    let mut contigs: Vec<ContigStats> = Vec::new();
    let err_lut = build_err_lut(phred_offset);

    fastx_file.for_each_record(path, |seqrec| {
        let seq = seqrec.seq();

        if seq.len() < min_len || seq.is_empty() {
            return Ok(());
        }

        let len_f = seq.len() as f64;

        let raw_id = seqrec.id();
        let token = raw_id
            .split(|b| b.is_ascii_whitespace())
            .next()
            .unwrap_or(raw_id);
        let id = String::from_utf8_lossy(token).into_owned();

        let base_stats = count_bases(&seq);

        let n_pct = 100.0 * base_stats.ambiguous as f64 / len_f;
        let gc_pct = 100.0 * base_stats.gc as f64 / len_f;

        let (mean_q, q20_pct, q30_pct) = if let Some(qual) = seqrec.qual() {
            let (mq, q20, q30) = score_record_qual(qual, phred_offset, &err_lut, path)?;
            (Some(mq), Some(q20), Some(q30))
        } else {
            (None, None, None)
        };

        contigs.push(ContigStats {
            id,
            length: seq.len() as u64,
            mean_q,
            q20_pct,
            q30_pct,
            gc_cnt: base_stats.gc,
            gc_pct,
            n_cnt: base_stats.ambiguous,
            n_pct,
        });
        Ok(())
    })?;

    Ok(contigs)
}

pub fn analyse_file(path: &Path, min_len: usize, phred_offset: u8) -> Result<FileStats, String> {
    let fastx_file = match open_fastx(path) {
        Ok(Some(r)) => r,
        Ok(None) => {
            return Ok(FileStats {
                file: path.display().to_string(),
                ..Default::default()
            });
        }
        Err(e) => return Err(format!("{}: {}", path.display(), e)),
    };

    let mut num_bases: u64 = 0;
    let mut lengths: Vec<u64> = vec![];
    let mut n_cnt: u64 = 0;
    let mut gc_cnt: u64 = 0;
    let mut qual_hist = QualHistogram::default();

    let raw_fmt = fastx_file.for_each_record(path, |seqrec| {
        let seq = seqrec.seq();
        if seq.len() < min_len || seq.is_empty() {
            return Ok(());
        }

        if let Some(qual) = seqrec.qual() {
            qual_hist.add(qual);
        }
        let base_stats = count_bases(&seq);

        n_cnt += base_stats.ambiguous;
        gc_cnt += base_stats.gc;
        num_bases += seq.len() as u64;
        lengths.push(seq.len() as u64);
        Ok(())
    })?;

    let format = Some(match raw_fmt {
        Format::Fasta => "FASTA".to_string(),
        Format::Fastq => "FASTQ".to_string(),
    });

    if lengths.is_empty() {
        return Ok(FileStats {
            file: path.display().to_string(),
            format,
            ..Default::default() // n_seqs = 0, total_bp = 0, all Option fields = None
        });
    }

    let n_pct = Some(100.0 * n_cnt as f64 / num_bases as f64);
    let gc_pct = Some(100.0 * gc_cnt as f64 / num_bases as f64);
    // sort once here, so that everything that needs sort works
    // we use descending here so that all the downstream calc_nx calls don't need to reverse the sort again
    // note that makes max first, and min last
    lengths.sort_unstable_by_key(|&x| Reverse(x));

    let aun = (num_bases > 0).then(|| {
        lengths.iter().map(|&x| u128::from(x).pow(2)).sum::<u128>() as f64 / num_bases as f64
    });

    let (n50, l50) = calc_nx(&lengths, num_bases, 0.5).unzip();
    let (n90, l90) = calc_nx(&lengths, num_bases, 0.9).unzip();

    let (mean_q, q20_pct, q30_pct) = if raw_fmt == Format::Fastq {
        let (mq, q20, q30) = qual_hist.summarize(path, phred_offset, num_bases)?;
        (Some(mq), Some(q20), Some(q30))
    } else {
        (None, None, None)
    };

    let result = FileStats {
        file: path.to_string_lossy().into_owned(),
        format,
        num_seqs: lengths.len() as u64,
        total_bp: num_bases,

        max_len: lengths.first().copied(),
        min_len: lengths.last().copied(),
        mean_len: Some(num_bases as f64 / lengths.len() as f64),
        n50,
        l50,
        n90,
        l90,
        aun,

        gc_cnt,
        gc_pct,
        n_cnt,
        n_pct,

        q20_pct,
        q30_pct,
        mean_q,
    };

    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../inst/extdata")
            .join(name)
    }

    #[test]
    fn test_sample_fasta() {
        let stats = analyse_file(&fixture("sample.fasta"), 0, 33).expect("FASTA analysis failed");

        assert_eq!(stats.format.as_deref(), Some("FASTA"));
        assert_eq!(stats.num_seqs, 4);
        assert_eq!(stats.total_bp, 100);
        assert_eq!(stats.min_len, Some(5));
        assert_eq!(stats.mean_len, Some(25.0));
        assert_eq!(stats.max_len, Some(50));
        assert_eq!(stats.n50, Some(50));
        assert_eq!(stats.l50, Some(1));
        assert_eq!(stats.n90, Some(15));
        assert_eq!(stats.l90, Some(3));
        assert_eq!(stats.aun, Some(36.5));
        assert_eq!(stats.gc_cnt, 42);
        assert_eq!(stats.gc_pct, Some(42.0));
        assert_eq!(stats.n_cnt, 3);
        assert_eq!(stats.n_pct, Some(3.0));
        assert_eq!(stats.mean_q, None);
        assert_eq!(stats.q20_pct, None);
        assert_eq!(stats.q30_pct, None);
    }

    #[test]
    fn test_sample_fastq() {
        let stats = analyse_file(&fixture("sample.fastq"), 0, 33).expect("FASTQ analysis failed");

        assert_eq!(stats.format.as_deref(), Some("FASTQ"));
        assert_eq!(stats.num_seqs, 4);
        assert_eq!(stats.total_bp, 40);
        assert_eq!(stats.min_len, Some(5));
        assert_eq!(stats.mean_len, Some(10.0));
        assert_eq!(stats.max_len, Some(15));
        assert_eq!(stats.n50, Some(10));
        assert_eq!(stats.l50, Some(2));
        assert_eq!(stats.n90, Some(5));
        assert_eq!(stats.l90, Some(4));
        assert_eq!(stats.aun, Some(11.25));
        assert_eq!(stats.gc_cnt, 20);
        assert_eq!(stats.gc_pct, Some(50.0));
        assert_eq!(stats.n_cnt, 2);
        assert_eq!(stats.n_pct, Some(5.0));
        assert_eq!(stats.q20_pct, Some(75.0));
        assert_eq!(stats.q30_pct, Some(50.0));

        let mean_q = stats.mean_q.expect("expected Some(mean_q) for FASTQ");
        assert!(
            (mean_q - 15.5634593).abs() < 1e-6,
            "unexpected mean_q: {mean_q}"
        );
    }

    #[test]
    fn test_sample_fastq_gz_multimember() {
        let plain = analyse_file(&fixture("sample.fastq"), 0, 33).unwrap();
        let gz = analyse_file(&fixture("sample.fastq.gz"), 0, 33).unwrap();

        assert_eq!(gz.format, plain.format);
        assert_eq!(gz.num_seqs, plain.num_seqs);
        assert_eq!(gz.total_bp, plain.total_bp);
        assert_eq!(gz.n50, plain.n50);
        assert_eq!(gz.l50, plain.l50);
        assert_eq!(gz.aun, plain.aun);
        assert_eq!(gz.gc_pct, plain.gc_pct);
        assert_eq!(gz.n_pct, plain.n_pct);
        assert_eq!(gz.q20_pct, plain.q20_pct);
        assert_eq!(gz.q30_pct, plain.q30_pct);
        assert_eq!(gz.mean_q, plain.mean_q);
    }

    #[test]
    fn test_sample_fastq_bz2_xz_multistream() {
        // Both fixtures are two concatenated streams (reads 1-2, then reads 3-4).
        let plain = analyse_file(&fixture("sample.fastq"), 0, 33).unwrap();
        for name in ["sample.fastq.bz2", "sample.fastq.xz"] {
            let packed = analyse_file(&fixture(name), 0, 33).unwrap();
            assert_eq!(packed.format, plain.format, "{name}");
            assert_eq!(packed.num_seqs, plain.num_seqs, "{name}");
            assert_eq!(packed.total_bp, plain.total_bp, "{name}");
            assert_eq!(packed.n50, plain.n50, "{name}");
            assert_eq!(packed.aun, plain.aun, "{name}");
            assert_eq!(packed.gc_pct, plain.gc_pct, "{name}");
            assert_eq!(packed.n_pct, plain.n_pct, "{name}");
            assert_eq!(packed.q30_pct, plain.q30_pct, "{name}");
            assert_eq!(packed.mean_q, plain.mean_q, "{name}");

            let rows = contig_stats(&fixture(name), 0, 33).unwrap();
            let ids: Vec<&str> = rows.iter().map(|r| r.id.as_str()).collect();
            assert_eq!(ids, ["read_1", "read_2", "read_3", "read_4"], "{name}");
        }
    }

    #[test]
    fn test_min_len_and_bad_phred_offset() {
        // Filtering out contig_3 (5 bp) leaves 3 contigs totaling 95 bp
        let filtered = analyse_file(&fixture("sample.fasta"), 10, 33).unwrap();
        assert_eq!(filtered.num_seqs, 3);
        assert_eq!(filtered.total_bp, 95);
        assert_eq!(filtered.min_len, Some(15));

        // Filtering out ALL contigs returns 0 totals + None metrics while keeping format
        let empty = analyse_file(&fixture("sample.fasta"), 1000, 33).unwrap();
        assert_eq!(empty.format.as_deref(), Some("FASTA"));
        assert_eq!(empty.num_seqs, 0);
        assert_eq!(empty.total_bp, 0);
        assert_eq!(empty.n50, None);
        assert_eq!(empty.mean_len, None);
        assert_eq!(empty.gc_pct, None);

        // Passing Phred+64 offset on a Phred+33 file returns a clean Err
        let bad_offset = analyse_file(&fixture("sample.fastq"), 0, 64);
        assert!(bad_offset.is_err());
    }

    #[test]
    fn test_contig_stats_fasta() {
        let rows =
            contig_stats(&fixture("sample.fasta"), 0, 33).expect("FASTA contig_stats failed");
        assert_eq!(rows.len(), 4);

        // contig_1: 30 bp, 12 GC (40%), 1 N (3.333...%)
        assert_eq!(rows[0].id, "contig_1");
        assert_eq!(rows[0].length, 30);
        assert_eq!(rows[0].gc_cnt, 12);
        assert_eq!(rows[0].gc_pct, 40.0);
        assert_eq!(rows[0].n_cnt, 1);
        assert!((rows[0].n_pct - 100.0 / 30.0).abs() < 1e-6);
        assert_eq!(rows[0].mean_q, None);
        assert_eq!(rows[0].q20_pct, None);
        assert_eq!(rows[0].q30_pct, None);

        // contig_2: strips " soft-masked region" description, counts lowercase gc & n
        assert_eq!(rows[1].id, "contig_2");
        assert_eq!(rows[1].length, 50);
        assert_eq!(rows[1].gc_cnt, 22);
        assert_eq!(rows[1].gc_pct, 44.0);
        assert_eq!(rows[1].n_cnt, 2);
        assert_eq!(rows[1].n_pct, 4.0);

        assert_eq!(rows[2].id, "contig_3");
        assert_eq!(rows[2].length, 5);
        assert_eq!(rows[2].gc_pct, 40.0);
        assert_eq!(rows[2].n_cnt, 0);

        assert_eq!(rows[3].id, "contig_4");
        assert_eq!(rows[3].length, 15);
        assert_eq!(rows[3].gc_pct, 40.0);
    }

    #[test]
    fn test_contig_stats_fastq_gz() {
        let rows =
            contig_stats(&fixture("sample.fastq.gz"), 0, 33).expect("FASTQ contig_stats failed");
        assert_eq!(rows.len(), 4);

        // read_1: 10 bp, all 'I' (Q40)
        assert_eq!(rows[0].id, "read_1");
        assert_eq!(rows[0].length, 10);
        assert_eq!(rows[0].gc_pct, 60.0);
        assert!((rows[0].mean_q.unwrap() - 40.0).abs() < 1e-6);
        assert_eq!(rows[0].q20_pct, Some(100.0));
        assert_eq!(rows[0].q30_pct, Some(100.0));

        // read_2: 15 bp, ten '?' (Q30, p=0.001) + five '5' (Q20, p=0.01) -> mean p = 0.004 -> Q = 23.979400
        assert_eq!(rows[1].id, "read_2");
        assert_eq!(rows[1].length, 15);
        assert_eq!(rows[1].n_cnt, 1);
        assert!((rows[1].mean_q.unwrap() - 23.9794001).abs() < 1e-5);
        assert_eq!(rows[1].q20_pct, Some(100.0));
        assert!((rows[1].q30_pct.unwrap() - 100.0 * 10.0 / 15.0).abs() < 1e-6);

        // read_3: 5 bp, all '5' (Q20), lowercase 'n'
        assert_eq!(rows[2].id, "read_3");
        assert_eq!(rows[2].n_cnt, 1);
        assert!((rows[2].mean_q.unwrap() - 20.0).abs() < 1e-6);
        assert_eq!(rows[2].q20_pct, Some(100.0));
        assert_eq!(rows[2].q30_pct, Some(0.0));

        // read_4: 10 bp, all '+' (Q10)
        assert_eq!(rows[3].id, "read_4");
        assert!((rows[3].mean_q.unwrap() - 10.0).abs() < 1e-6);
        assert_eq!(rows[3].q20_pct, Some(0.0));
        assert_eq!(rows[3].q30_pct, Some(0.0));
    }

    #[test]
    fn test_contig_stats_min_len_and_errors() {
        let filtered = contig_stats(&fixture("sample.fasta"), 10, 33).unwrap();
        let ids: Vec<&str> = filtered.iter().map(|r| r.id.as_str()).collect();
        assert_eq!(ids, vec!["contig_1", "contig_2", "contig_4"]);

        let empty = contig_stats(&fixture("sample.fasta"), 1000, 33).unwrap();
        assert!(empty.is_empty());

        let bad_offset = contig_stats(&fixture("sample.fastq"), 0, 64);
        assert!(bad_offset.is_err());
    }
}
