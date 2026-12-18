//! Decodes every record with noodles and feeds it to the shared sink.

use std::fs::File;
use std::io::{self, BufWriter, Read};
use std::num::NonZero;
use std::sync::{Mutex, mpsc};
use std::thread;

use io_library_spike::{Args, Digest, Sink, Touch};
use noodles::cram::io::reader::Container;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::{Tag, Value};
use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
use noodles::{bam, bgzf, cram, fasta, sam};

fn kind_char(kind: Kind) -> u8 {
    match kind {
        Kind::Match => b'M',
        Kind::Insertion => b'I',
        Kind::Deletion => b'D',
        Kind::Skip => b'N',
        Kind::SoftClip => b'S',
        Kind::HardClip => b'H',
        Kind::Pad => b'P',
        Kind::SequenceMatch => b'=',
        Kind::SequenceMismatch => b'X',
    }
}

fn bam_records<R: Read, S: Sink>(mut reader: bam::io::Reader<R>, sink: &mut S) -> io::Result<()> {
    reader.read_header()?;
    let mut record = bam::Record::default();
    while reader.read_record(&mut record)? != 0 {
        let tid = match record.reference_sequence_id() {
            Some(id) => id? as i32,
            None => -1,
        };
        let pos = match record.alignment_start() {
            Some(p) => usize::from(p?) as i64,
            None => 0,
        };
        let mapq = record.mapping_quality().map_or(255, u8::from);
        let name: &[u8] = record.name().map_or(b"*", |n| n.as_ref());
        sink.head(record.flags().bits(), tid, pos, mapq, name);
        let mate_tid = match record.mate_reference_sequence_id() {
            Some(id) => id? as i32,
            None => -1,
        };
        let mate_pos = match record.mate_alignment_start() {
            Some(p) => usize::from(p?) as i64,
            None => 0,
        };
        sink.mate(mate_tid, mate_pos, i64::from(record.template_length()));
        for op in record.cigar().iter() {
            let op = op?;
            sink.cigar(kind_char(op.kind()), op.len() as u32);
        }
        for base in record.sequence().iter() {
            sink.base(base);
        }
        let quals = record.quality_scores();
        if quals.as_bytes().first() != Some(&0xff) {
            for q in quals.iter() {
                sink.qual(q);
            }
        }
        if let Some(value) = record.data().get(&Tag::MISMATCHED_POSITIONS)
            && let Value::String(md) = value?
        {
            sink.md(md.as_ref());
        }
    }
    Ok(())
}

fn repository(args: &Args) -> io::Result<fasta::Repository> {
    Ok(match &args.reference {
        Some(path) => {
            let reader = fasta::io::indexed_reader::Builder::default().build_from_path(path)?;
            fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(reader))
        }
        None => fasta::Repository::default(),
    })
}

fn cram_reader(args: &Args) -> io::Result<cram::io::Reader<File>> {
    cram::io::reader::Builder::default()
        .set_reference_sequence_repository(repository(args)?)
        .build_from_path(&args.path)
}

/// Prints the records as SAM text without the header, like `samtools view`.
fn view(args: &Args) -> io::Result<()> {
    let mut writer = sam::io::Writer::new(BufWriter::new(io::stdout().lock()));
    if args.is_cram() {
        let mut reader = cram_reader(args)?;
        let header = reader.read_header()?;
        for result in reader.records(&header) {
            writer.write_alignment_record(&header, &result?)?;
        }
    } else {
        let mut reader = bam::io::Reader::new(File::open(&args.path)?);
        let header = reader.read_header()?;
        let mut record = bam::Record::default();
        while reader.read_record(&mut record)? != 0 {
            writer.write_alignment_record(&header, &record)?;
        }
    }
    Ok(())
}

fn feed_buf<S: Sink>(record: &sam::alignment::RecordBuf, sink: &mut S) {
    let tid = record.reference_sequence_id().map_or(-1, |id| id as i32);
    let pos = record
        .alignment_start()
        .map_or(0, |p| usize::from(p) as i64);
    let mapq = record.mapping_quality().map_or(255, u8::from);
    let name: &[u8] = record.name().map_or(b"*", |n| n.as_ref());
    sink.head(record.flags().bits(), tid, pos, mapq, name);
    let mate_tid = record
        .mate_reference_sequence_id()
        .map_or(-1, |id| id as i32);
    let mate_pos = record
        .mate_alignment_start()
        .map_or(0, |p| usize::from(p) as i64);
    sink.mate(mate_tid, mate_pos, i64::from(record.template_length()));
    for op in record.cigar().as_ref() {
        sink.cigar(kind_char(op.kind()), op.len() as u32);
    }
    for &base in record.sequence().as_ref() {
        sink.base(base);
    }
    for &q in record.quality_scores().as_ref() {
        sink.qual(q);
    }
    if let Some(BufValue::String(md)) = record.data().get(&Tag::MISMATCHED_POSITIONS) {
        sink.md(md.as_ref());
    }
}

fn cram_records<S: Sink>(args: &Args, sink: &mut S) -> io::Result<()> {
    let mut reader = cram_reader(args)?;
    let header = reader.read_header()?;
    for result in reader.records(&header) {
        feed_buf(&result?, sink);
    }
    Ok(())
}

/// Decodes one container the way the built-in record iterator does, on the calling thread.
fn decode_container<S: Sink>(
    container: &Container,
    repository: &fasta::Repository,
    header: &sam::Header,
    sink: &mut S,
) -> io::Result<()> {
    let compression_header = container.compression_header()?;
    for slice in container.slices() {
        let slice = slice?;
        let (core, external) = slice.decode_blocks()?;
        let records = slice.records(repository, header, &compression_header, &core, &external)?;
        for record in &records {
            let buf = sam::alignment::RecordBuf::try_from_alignment_record(header, &record)?;
            feed_buf(&buf, sink);
        }
    }
    Ok(())
}

/// Prototype of parallel CRAM decoding on top of the public noodles API: one thread
/// reads whole containers, `workers` threads decode them into their own sink, and the
/// sinks are merged by addition at the end. Record order is not kept, which the
/// profiler does not need.
fn cram_records_parallel(args: &Args, workers: usize) -> io::Result<Touch> {
    let repository = repository(args)?;
    let mut reader = cram::io::reader::Builder::default()
        .set_reference_sequence_repository(repository.clone())
        .build_from_path(&args.path)?;
    let header = reader.read_header()?;
    let (sender, receiver) = mpsc::sync_channel::<Container>(workers * 2);
    let receiver = Mutex::new(receiver);

    thread::scope(|scope| {
        let handles: Vec<_> = (0..workers)
            .map(|_| {
                scope.spawn(|| -> io::Result<Touch> {
                    let mut sink = Touch::default();
                    loop {
                        let next = receiver.lock().expect("receiver lock").recv();
                        let Ok(container) = next else { break };
                        decode_container(&container, &repository, &header, &mut sink)?;
                    }
                    Ok(sink)
                })
            })
            .collect();

        let read: io::Result<()> = (|| {
            loop {
                let mut container = Container::default();
                if reader.read_container(&mut container)? == 0 {
                    return Ok(());
                }
                if sender.send(container).is_err() {
                    return Ok(()); // a worker failed; its error is reported below
                }
            }
        })();
        drop(sender);

        let mut total = Touch::default();
        for handle in handles {
            total.merge(&handle.join().expect("worker panicked")?);
        }
        read.map(|()| total)
    })
}

fn run<S: Sink>(args: &Args, sink: &mut S) -> io::Result<()> {
    if args.is_cram() {
        return cram_records(args, sink);
    }
    let file = File::open(&args.path)?;
    match NonZero::new(args.workers) {
        None => bam_records(bam::io::Reader::new(file), sink),
        Some(workers) => {
            let inner = bgzf::io::MultithreadedReader::with_worker_count(workers, file);
            bam_records(bam::io::Reader::from(inner), sink)
        }
    }
}

fn main() -> io::Result<()> {
    let args = Args::parse();
    if args.view {
        return view(&args);
    }
    if args.digest {
        let mut sink = Digest::new(args.skip_md);
        run(&args, &mut sink)?;
        println!("{}", sink.report());
    } else if args.is_cram() && args.workers > 0 {
        // Not part of noodles: the prototype described in `cram_records_parallel`.
        println!("{}", cram_records_parallel(&args, args.workers)?.report());
    } else {
        let mut sink = Touch::default();
        run(&args, &mut sink)?;
        println!("{}", sink.report());
    }
    Ok(())
}
