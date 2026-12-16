use std::{cmp::Reverse, path::Path};

use crate::reader::open_fastx;

#[derive(Debug, Default, Clone, PartialEq)]
pub struct NxPoint {
    pub x: f64,
    pub nx: u64,
    pub lx: u64,
}

pub fn calc_nx(sorted_desc: &[u64], total_bp: u64, pct: f64) -> Option<(u64, u64)> {
    let target = total_bp as f64 * pct;
    sorted_desc
        .iter()
        .enumerate()
        .scan(0_u64, |cum, (i, &len)| {
            *cum += len;
            Some((*cum, len, (i + 1) as u64))
        })
        .find(|&(cum, _, _)| cum as f64 >= target)
        .map(|(_, nx, lx)| (nx, lx))
}

pub fn nx_curve(path: &Path, steps: &[f64], min_len: usize) -> Result<Vec<NxPoint>, String> {
    let mut fastx_file = match open_fastx(path) {
        Ok(Some(r)) => r,
        Ok(None) => return Ok(Vec::new()),
        Err(e) => return Err(format!("{}: {}", path.display(), e)),
    };

    let mut num_bases: u64 = 0;
    let mut lengths: Vec<u64> = vec![];

    while let Some(record) = fastx_file.next() {
        let seqrec = record.map_err(|e| format!("{}: {}", path.display(), e))?;

        let seq = seqrec.seq();
        if seq.len() < min_len || seq.is_empty() {
            continue;
        }

        num_bases += seq.len() as u64;
        lengths.push(seq.len() as u64)
    }

    if lengths.is_empty() {
        return Ok(Vec::new());
    }

    lengths.sort_unstable_by_key(|&x| Reverse(x));

    let curve: Vec<NxPoint> = steps
        .iter()
        .filter_map(|&x| {
            calc_nx(&lengths, num_bases, x / 100.0).map(|(nx, lx)| NxPoint { x, nx, lx })
        })
        .collect();

    Ok(curve)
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
    fn test_nx_curve_fasta_staircase() {
        // sample.fasta sorted descending: [50, 30, 15, 5], total_bp = 100
        // cumulative % thresholds: 50%, 80%, 95%, 100%
        let steps = [0.0, 25.0, 50.0, 50.5, 80.0, 81.0, 95.0, 99.5, 100.0];
        let curve = nx_curve(&fixture("sample.fasta"), &steps, 0).expect("nx_curve failed");

        assert_eq!(
            curve,
            vec![
                NxPoint {
                    x: 0.0,
                    nx: 50,
                    lx: 1
                },
                NxPoint {
                    x: 25.0,
                    nx: 50,
                    lx: 1
                },
                NxPoint {
                    x: 50.0,
                    nx: 50,
                    lx: 1
                },
                NxPoint {
                    x: 50.5,
                    nx: 30,
                    lx: 2
                },
                NxPoint {
                    x: 80.0,
                    nx: 30,
                    lx: 2
                },
                NxPoint {
                    x: 81.0,
                    nx: 15,
                    lx: 3
                },
                NxPoint {
                    x: 95.0,
                    nx: 15,
                    lx: 3
                },
                NxPoint {
                    x: 99.5,
                    nx: 5,
                    lx: 4
                },
                NxPoint {
                    x: 100.0,
                    nx: 5,
                    lx: 4
                },
            ]
        );
    }

    #[test]
    fn test_nx_curve_fastq_gz() {
        // sample.fastq.gz sorted descending: [15, 10, 10, 5], total_bp = 40
        let steps = [10.0, 50.0, 90.0, 100.0];
        let curve = nx_curve(&fixture("sample.fastq.gz"), &steps, 0).unwrap();

        assert_eq!(
            curve,
            vec![
                NxPoint {
                    x: 10.0,
                    nx: 15,
                    lx: 1
                },
                NxPoint {
                    x: 50.0,
                    nx: 10,
                    lx: 2
                },
                NxPoint {
                    x: 90.0,
                    nx: 5,
                    lx: 4
                },
                NxPoint {
                    x: 100.0,
                    nx: 5,
                    lx: 4
                },
            ]
        );
    }

    #[test]
    fn test_nx_curve_min_len_and_empty() {
        // Filtering out contig_3 (5 bp) leaves [50, 30, 15], total_bp = 95
        let filtered = nx_curve(&fixture("sample.fasta"), &[50.0, 100.0], 10).unwrap();
        assert_eq!(
            filtered,
            vec![
                NxPoint {
                    x: 50.0,
                    nx: 50,
                    lx: 1
                },
                NxPoint {
                    x: 100.0,
                    nx: 15,
                    lx: 3
                },
            ]
        );

        // Filtering out all contigs returns an empty Vec (0 curve rows)
        let empty = nx_curve(&fixture("sample.fasta"), &[50.0, 90.0], 1000).unwrap();
        assert!(empty.is_empty());
    }
}
