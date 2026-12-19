//! Where the time of one pass over a BAM file goes.
//!
//! ```sh
//! cargo run --release -p damageprofiler-core --example phases -- <BAM> <PHASE> [UNPACKERS]
//! ```
//!
//! Each phase does everything the one before it does, and one step more:
//!
//! * `inflate`: unpack the BGZF blocks
//! * `raw`: split the bytes into BAM records; with a number of threads that
//!   unpack as third argument
//! * `record`: decode each into the record model
//! * `resolve-native`, `resolve-htsjdk`: find the reference bases from the MD tag
//! * `native`, `dp11`: walk the alignment and count, as `profile` and `legacy` do
//!
//! It prints the phase, the unpacking threads, the number of records (bytes
//! for `inflate`) and the seconds. The figures in
//! `docs/decisions/0002-threads.md` and `docs/decisions/0007-speed.md` were
//! taken with it.
//!
//! `sizes` instead prints what the first megabyte of records says about the
//! file: packed bytes and bases per record, and the share of the work that
//! unpacking is estimated to be, which divides the threads of a run.
use std::fs::File;
use std::num::NonZero;
use std::time::Instant;

use damageprofiler_core::record::Record;
use damageprofiler_core::resolve::ReferenceResolver;
use damageprofiler_core::source::{AlignmentFile, RecordSizes, RecordSource};
use damageprofiler_core::statistics::FirstSeen;
use damageprofiler_core::tally::Tally;
use damageprofiler_core::view::{AlignmentView, Dp11View, NativeView};
use noodles::bam;
use noodles_bgzf as bgzf;

fn main() {
    let path = std::env::args().nth(1).unwrap();
    let phase = std::env::args().nth(2).unwrap();
    let workers: usize = std::env::args().nth(3).map_or(0, |n| n.parse().unwrap());
    if phase == "sizes" {
        let sizes = RecordSizes::at_the_start_of(&path).expect("a BAM file of some blocks");
        println!(
            "{path}\t{:.1} packed bytes\t{:.1} bases\t{:.3} unpacking",
            sizes.packed,
            sizes.bases,
            sizes.share_of_unpacking()
        );
        return;
    }
    let start = Instant::now();
    let mut n = 0u64;
    match phase.as_str() {
        "inflate" => {
            use std::io::Read;
            let mut reader = bgzf::io::Reader::new(File::open(&path).unwrap());
            let mut buffer = vec![0u8; 1 << 16];
            loop {
                let got = reader.read(&mut buffer).unwrap();
                if got == 0 {
                    break;
                }
                n += got as u64;
            }
        }
        "raw" => {
            let mut record = bam::Record::default();
            if workers == 0 {
                let mut reader = bam::io::Reader::new(File::open(&path).unwrap());
                reader.read_header().unwrap();
                while reader.read_record(&mut record).unwrap() > 0 {
                    n += 1;
                }
            } else {
                let inner = bgzf::io::MultithreadedReader::with_worker_count(
                    NonZero::new(workers).unwrap(),
                    File::open(&path).unwrap(),
                );
                let mut reader = bam::io::Reader::from(inner);
                reader.read_header().unwrap();
                while reader.read_record(&mut record).unwrap() > 0 {
                    n += 1;
                }
            }
        }
        "record" | "resolve-native" | "resolve-htsjdk" | "native" | "dp11" => {
            let mut file = AlignmentFile::open(&path).unwrap();
            let header = file.header().clone();
            let mut resolver = ReferenceResolver::new(&header, None);
            let mut record = Record::default();
            let mut native = Tally::native(25);
            let mut dp11 = Tally::dp11();
            let mut first = FirstSeen::new();
            while file.read_record(&mut record).unwrap() {
                n += 1;
                if record.flags.is_unmapped() {
                    continue;
                }
                match phase.as_str() {
                    "record" => {}
                    "resolve-native" => {
                        let _ = std::hint::black_box(resolver.native(&record));
                    }
                    "resolve-htsjdk" => {
                        let _ = std::hint::black_box(resolver.htsjdk(&record));
                    }
                    "native" => {
                        if let Ok((aligned, _)) = resolver.native(&record) {
                            NativeView.walk(&record, &aligned, &mut native).unwrap();
                        }
                    }
                    _ => {
                        if let Ok((aligned, _)) = resolver.htsjdk(&record) {
                            let mut sinks = (&mut dp11, &mut first);
                            Dp11View.walk(&record, &aligned, &mut sinks).unwrap();
                        }
                    }
                }
            }
            std::hint::black_box((&native, &dp11));
        }
        other => panic!("{other}"),
    }
    println!(
        "{phase}\t{workers}\t{n}\t{:.3}",
        start.elapsed().as_secs_f64()
    );
}
