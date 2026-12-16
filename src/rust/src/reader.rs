//! Opens a FASTA/FASTQ file and decompresses it if needed.

use std::{
    fs::File,
    io::{self, BufReader, Cursor, Read, Seek},
    path::Path,
};

use bzip2::bufread::MultiBzDecoder;
use flate2::bufread::MultiGzDecoder;
use lzma_rust2::XzReader;
use needletail::{
    errors::ParseError,
    parser::{FastaReader, FastqReader, FastxReader, Format, SequenceRecord},
};

const GZ_MAGIC: &[u8] = &[0x1F, 0x8B];
const BZIP2_MAGIC: &[u8] = b"BZh";
const XZ_MAGIC: &[u8] = &[0xFD, b'7', b'z', b'X', b'Z', 0x00];
const ZSTD_MAGIC: &[u8] = &[0x28, 0xB5, 0x2F, 0xFD];

/// Read buffer for the compressed side of gzip, bzip2, and xz decoders.
const DECODER_INPUT_BUFFER: usize = 64 * 1024;
/// Uncompressed record buffer for needletail's FASTA/FASTQ parsers.
const PARSER_BUFFER: usize = 256 * 1024;

type BoxRead = Box<dyn Read + Send>;

pub enum Reader {
    Fasta(FastaReader<BoxRead>),
    Fastq(FastqReader<BoxRead>),
}

impl Reader {
    /// Streams all records with static dispatch to `FastaReader` or `FastqReader`,
    /// allowing `next()` and format-specific branches to inline cleanly.
    pub fn for_each_record(
        self,
        path: &Path,
        mut f: impl FnMut(SequenceRecord<'_>) -> Result<(), String>,
    ) -> Result<Format, String> {
        match self {
            Self::Fasta(mut r) => {
                while let Some(rec) = r.next() {
                    let seqrec = rec.map_err(|e| format!("{}: {}", path.display(), e))?;
                    f(seqrec)?;
                }
                Ok(Format::Fasta)
            }
            Self::Fastq(mut r) => {
                while let Some(rec) = r.next() {
                    let seqrec = rec.map_err(|e| format!("{}: {}", path.display(), e))?;
                    f(seqrec)?;
                }
                Ok(Format::Fastq)
            }
        }
    }
}

pub fn open_fastx(path: &Path) -> Result<Option<Reader>, String> {
    let mut file = File::open(path).map_err(io_message)?;
    let mut magic = [0u8; 6];
    let n = read_up_to(&mut file, &mut magic).map_err(io_message)?;
    if n < 2 {
        return Ok(None);
    }
    let head = &magic[..n];

    if head.starts_with(ZSTD_MAGIC) {
        return Err(
            "zstd-compressed files are not supported; decompress the file first.".to_string(),
        );
    }

    if head.starts_with(GZ_MAGIC) {
        let input = BufReader::with_capacity(DECODER_INPUT_BUFFER, rewind_or_chain(file, head));
        from_stream(Box::new(MultiGzDecoder::new(input)))
    } else if head.starts_with(BZIP2_MAGIC) {
        let input = BufReader::with_capacity(DECODER_INPUT_BUFFER, rewind_or_chain(file, head));
        from_stream(Box::new(MultiBzDecoder::new(input)))
    } else if head.starts_with(XZ_MAGIC) {
        let input = BufReader::with_capacity(DECODER_INPUT_BUFFER, rewind_or_chain(file, head));
        from_stream(Box::new(XzReader::new(input, true)))
    } else {
        let first_byte = head[0];
        from_first_byte(rewind_or_chain(file, head), first_byte)
    }
}

fn rewind_or_chain(mut file: File, head: &[u8]) -> BoxRead {
    if file.rewind().is_ok() {
        Box::new(file)
    } else {
        Box::new(Cursor::new(head.to_vec()).chain(file))
    }
}

fn from_stream(mut stream: BoxRead) -> Result<Option<Reader>, String> {
    let mut first = [0u8; 2];
    let n = read_up_to(&mut stream, &mut first).map_err(io_message)?;
    if n < 2 {
        return Ok(None);
    }
    let first_byte = first[0];
    from_first_byte(Box::new(Cursor::new(first).chain(stream)), first_byte)
}

fn from_first_byte(stream: BoxRead, first_byte: u8) -> Result<Option<Reader>, String> {
    match first_byte {
        b'>' => Ok(Some(Reader::Fasta(FastaReader::with_capacity(
            stream,
            PARSER_BUFFER,
        )))),
        b'@' => Ok(Some(Reader::Fastq(FastqReader::with_capacity(
            stream,
            PARSER_BUFFER,
        )))),
        other => Err(ParseError::new_unknown_format(other).to_string()),
    }
}

fn read_up_to<R: Read>(reader: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut filled = 0;
    while filled < buf.len() {
        match reader.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(k) => filled += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(filled)
}

/// Formats an I/O error the way needletail does ("I/O error: ...").
fn io_message(e: io::Error) -> String {
    ParseError::from(e).to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::analyse_file;
    use std::path::PathBuf;

    // Output of `gzip -n -c </dev/null`, `xz -c </dev/null`, and `bzip2 -c </dev/null`.
    const EMPTY_GZ: &[u8] = &[
        0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0x03, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00,
    ];
    const EMPTY_XZ: &[u8] = &[
        0xfd, 0x37, 0x7a, 0x58, 0x5a, 0x00, 0x00, 0x04, 0xe6, 0xd6, 0xb4, 0x46, 0x00, 0x00, 0x00,
        0x00, 0x1c, 0xdf, 0x44, 0x21, 0x1f, 0xb6, 0xf3, 0x7d, 0x01, 0x00, 0x00, 0x00, 0x00, 0x04,
        0x59, 0x5a,
    ];
    const EMPTY_BZ2: &[u8] = &[
        0x42, 0x5a, 0x68, 0x39, 0x17, 0x72, 0x45, 0x38, 0x50, 0x90, 0x00, 0x00, 0x00, 0x00,
    ];

    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../inst/extdata")
            .join(name)
    }

    /// Writes `bytes` to a temp file; `name` must be unique across tests.
    fn temp_file(name: &str, bytes: &[u8]) -> PathBuf {
        let path = std::env::temp_dir().join(format!("fastx-{}-{name}", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        path
    }

    #[test]
    fn empty_compressed_streams_are_empty_files() {
        for (name, bytes) in [
            ("empty.gz", EMPTY_GZ),
            ("empty.xz", EMPTY_XZ),
            ("empty.bz2", EMPTY_BZ2),
        ] {
            let path = temp_file(name, bytes);
            assert!(matches!(open_fastx(&path), Ok(None)), "{name}");
            std::fs::remove_file(path).unwrap();
        }
    }

    #[test]
    fn zstd_is_refused_with_a_clear_message() {
        let path = temp_file(
            "refused.zst",
            &[0x28, 0xB5, 0x2F, 0xFD, 0x00, 0x00, 0x00, 0x00],
        );
        let err = open_fastx(&path)
            .err()
            .expect("zstd input should be an error");
        assert!(err.contains("zstd"), "{err}");
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn truncated_and_corrupt_archives_are_errors() {
        for name in ["sample.fastq.gz", "sample.fastq.bz2", "sample.fastq.xz"] {
            let bytes = std::fs::read(fixture(name)).unwrap();

            // Cut inside the first of the two streams.
            let truncated = temp_file(&format!("cut-{name}"), &bytes[..bytes.len() / 3]);
            let result = analyse_file(&truncated, 0, 33);
            assert!(result.is_err(), "truncated {name} gave {result:?}");
            std::fs::remove_file(truncated).unwrap();

            // Flip one byte of the first stream's compressed data.
            let mut damaged = bytes.clone();
            damaged[bytes.len() / 4] ^= 0xFF;
            let corrupt = temp_file(&format!("bad-{name}"), &damaged);
            let result = analyse_file(&corrupt, 0, 33);
            assert!(result.is_err(), "corrupt {name} gave {result:?}");
            std::fs::remove_file(corrupt).unwrap();
        }
    }
}
