pub mod nx;
mod reader;
pub mod stats;
use std::path::Path;

use crate::{
    nx::nx_curve,
    stats::{analyse_file, contig_stats, FileStats},
};
use extendr_api::prelude::*;
use rayon::prelude::*;

fn parse_usize(val: i32, name: &str) -> extendr_api::Result<usize> {
    usize::try_from(val).map_err(|_| extendr_api::Error::Other(format!("{name} must be >= 0")))
}

fn into_dataframe(mut cols: List, n_rows: usize) -> extendr_api::Result<Robj> {
    cols.set_class(["data.frame"])?;
    cols.set_attrib("row.names", vec![i32::MIN, -(n_rows as i32)])?;
    Ok(cols.into())
}

// Helper function that is used across all the fastx_* functions for building the parallel safe
// paths and pools.
fn par_map_paths<T: Send>(
    paths: &Strings,
    threads: i32,
    op: impl Fn(&Path) -> std::result::Result<T, String> + Send + Sync,
) -> extendr_api::Result<Vec<std::result::Result<T, String>>> {
    let threads = parse_usize(threads, "threads")?;
    let owned_paths: Vec<Option<String>> = paths
        .iter()
        .map(|p| (!p.is_na()).then(|| p.as_ref().to_owned()))
        .collect();

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| extendr_api::Error::Other(e.to_string()))?;

    let results: Vec<std::result::Result<T, String>> = pool.install(|| {
        owned_paths
            .par_iter()
            .map(|p| match p {
                None => Err("NA path".to_string()),
                Some(p) => op(Path::new(p)),
            })
            .collect()
    });

    Ok(results)
}
#[extendr]
fn fastx_contig_stats_rs(
    paths: Strings,
    min_seq_len: i32,
    phred_offset: i32,
    threads: i32,
) -> extendr_api::Result<Robj> {
    let min_seq_len = parse_usize(min_seq_len, "min_seq_len")?;
    let phred = u8::try_from(phred_offset)
        .map_err(|_| extendr_api::Error::Other("phred_offset must be in 0..=255".into()))?;

    let results = par_map_paths(&paths, threads, |p| contig_stats(p, min_seq_len, phred))?;

    let n_rows: usize = results
        .iter()
        .map(|r| match r {
            Ok(v) => v.len(),
            Err(_) => 1,
        })
        .sum();

    let mut file: Vec<Option<String>> = Vec::with_capacity(n_rows);
    let mut id: Vec<Option<String>> = Vec::with_capacity(n_rows);
    let mut length: Vec<Option<f64>> = Vec::with_capacity(n_rows);
    let mut gc_cnt: Vec<Option<f64>> = Vec::with_capacity(n_rows);
    let mut gc_pct: Vec<Option<f64>> = Vec::with_capacity(n_rows);
    let mut n_cnt: Vec<Option<f64>> = Vec::with_capacity(n_rows);
    let mut n_pct: Vec<Option<f64>> = Vec::with_capacity(n_rows);
    let mut mean_q: Vec<Option<f64>> = Vec::with_capacity(n_rows);
    let mut q20_pct: Vec<Option<f64>> = Vec::with_capacity(n_rows);
    let mut q30_pct: Vec<Option<f64>> = Vec::with_capacity(n_rows);
    let mut error: Vec<Option<String>> = Vec::with_capacity(n_rows);

    for (p, res) in paths.iter().zip(results) {
        let fname = (!p.is_na()).then(|| p.as_ref().to_owned());
        match res {
            Ok(contigs) => {
                for c in contigs {
                    file.push(fname.clone());
                    id.push(Some(c.id));
                    length.push(Some(c.length as f64));
                    gc_cnt.push(Some(c.gc_cnt as f64));
                    gc_pct.push(Some(c.gc_pct));
                    n_cnt.push(Some(c.n_cnt as f64));
                    n_pct.push(Some(c.n_pct));
                    mean_q.push(c.mean_q);
                    q20_pct.push(c.q20_pct);
                    q30_pct.push(c.q30_pct);
                    error.push(None);
                }
            }
            Err(e) => {
                file.push(fname);
                id.push(None);
                length.push(None);
                gc_cnt.push(None);
                gc_pct.push(None);
                n_cnt.push(None);
                n_pct.push(None);
                mean_q.push(None);
                q20_pct.push(None);
                q30_pct.push(None);
                error.push(Some(e));
            }
        }
    }

    let n = file.len();
    let df = list!(
        file = file,
        id = id,
        length = length,
        gc_cnt = gc_cnt,
        gc_pct = gc_pct,
        n_cnt = n_cnt,
        n_pct = n_pct,
        mean_q = mean_q,
        q20_pct = q20_pct,
        q30_pct = q30_pct,
        error = error
    );

    into_dataframe(df, n)
}

#[extendr]
fn fastx_nx_curve_rs(
    paths: Strings,
    min_seq_len: i32,
    steps_vec: Doubles,
    threads: i32,
) -> extendr_api::Result<Robj> {
    let min_seq_len = parse_usize(min_seq_len, "min_seq_len")?;
    let steps_vec: Vec<f64> = steps_vec
        .iter()
        .map(|s| {
            if s.is_na() || !(0.0..=100.0).contains(&s.0) {
                Err(extendr_api::Error::Other(
                    "steps must contain non-NA values in 0..=100".into(),
                ))
            } else {
                Ok(s.0)
            }
        })
        .collect::<extendr_api::Result<Vec<f64>>>()?;

    let results = par_map_paths(&paths, threads, |p| nx_curve(p, &steps_vec, min_seq_len))?;

    let cap = paths.len() * steps_vec.len();
    let mut file_col: Vec<Option<String>> = Vec::with_capacity(cap);
    let mut x_col: Vec<Option<f64>> = Vec::with_capacity(cap);
    let mut nx_col: Vec<Option<f64>> = Vec::with_capacity(cap);
    let mut lx_col: Vec<Option<f64>> = Vec::with_capacity(cap);
    let mut error_col: Vec<Option<String>> = Vec::with_capacity(cap);

    for (p, res) in paths.iter().zip(results) {
        let fname = (!p.is_na()).then(|| p.as_ref().to_owned());
        match res {
            Ok(points) => {
                for pt in points {
                    file_col.push(fname.clone()); // .clone() because we reuse fname for every point
                    x_col.push(Some(pt.x));
                    nx_col.push(Some(pt.nx as f64));
                    lx_col.push(Some(pt.lx as f64));
                    error_col.push(None);
                }
            }
            Err(e) => {
                file_col.push(fname); // no .clone() needed here—we only push once!
                x_col.push(None);
                nx_col.push(None);
                lx_col.push(None);
                error_col.push(Some(e));
            }
        }
    }

    let n = file_col.len();
    let df = list!(
        file = file_col,
        x = x_col,
        nx = nx_col,
        lx = lx_col,
        error = error_col
    );

    into_dataframe(df, n)
}

#[extendr]
fn fastx_stats_rs(
    paths: Strings,
    min_seq_len: i32,
    phred_offset: i32,
    threads: i32,
) -> extendr_api::Result<Robj> {
    let min_seq_len = parse_usize(min_seq_len, "min_seq_len")?;
    let phred = u8::try_from(phred_offset)
        .map_err(|_| extendr_api::Error::Other("phred_offset must be in 0..=255".into()))?;

    let results = par_map_paths(&paths, threads, |p| analyse_file(p, min_seq_len, phred))?;
    let ok: Vec<Option<&FileStats>> = results.iter().map(|r| r.as_ref().ok()).collect();

    // Column builders, one per FileStats field type
    let u64_col = |f: fn(&FileStats) -> u64| -> Vec<Option<f64>> {
        ok.iter().copied().map(|s| s.map(|s| f(s) as f64)).collect()
    };
    let opt_u64_col = |f: fn(&FileStats) -> Option<u64>| -> Vec<Option<f64>> {
        ok.iter()
            .copied()
            .map(|s| s.and_then(f).map(|x| x as f64))
            .collect()
    };
    let opt_f64_col = |f: fn(&FileStats) -> Option<f64>| -> Vec<Option<f64>> {
        ok.iter().copied().map(|s| s.and_then(f)).collect()
    };

    let format: Vec<Option<String>> = ok
        .iter()
        .copied()
        .map(|s| s.and_then(|s| s.format.clone()))
        .collect();
    let error: Vec<Option<String>> = results.iter().map(|r| r.as_ref().err().cloned()).collect();

    let n = results.len();
    let df = list!(
        file = paths,
        format = format,
        num_seqs = u64_col(|s| s.num_seqs),
        total_bp = u64_col(|s| s.total_bp),
        min_len = opt_u64_col(|s| s.min_len),
        mean_len = opt_f64_col(|s| s.mean_len),
        max_len = opt_u64_col(|s| s.max_len),
        n50 = opt_u64_col(|s| s.n50),
        l50 = opt_u64_col(|s| s.l50),
        n90 = opt_u64_col(|s| s.n90),
        l90 = opt_u64_col(|s| s.l90),
        aun = opt_f64_col(|s| s.aun),
        gc_cnt = u64_col(|s| s.gc_cnt),
        gc_pct = opt_f64_col(|s| s.gc_pct),
        n_cnt = u64_col(|s| s.n_cnt),
        n_pct = opt_f64_col(|s| s.n_pct),
        mean_q = opt_f64_col(|s| s.mean_q),
        q20_pct = opt_f64_col(|s| s.q20_pct),
        q30_pct = opt_f64_col(|s| s.q30_pct),
        error = error
    );

    into_dataframe(df, n)
}

// Macro to generate exports.
// This ensures exported functions are registered with R.
// See corresponding C code in `entrypoint.c`.
extendr_module! {
    mod fastx;
    fn fastx_stats_rs;
    fn fastx_nx_curve_rs;
    fn fastx_contig_stats_rs;
}
