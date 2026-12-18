//! Decodes every record with rust-htslib and feeds it to the shared sink.

use io_library_spike::{Args, Digest, Sink, Touch};
use rust_htslib::bam::{self, Read, record::Aux};

fn run<S: Sink>(args: &Args, sink: &mut S) -> Result<(), Box<dyn std::error::Error>> {
    let mut reader = bam::Reader::from_path(&args.path)?;
    if let Some(reference) = &args.reference {
        reader.set_reference(reference)?;
    }
    if args.workers > 0 {
        reader.set_threads(args.workers)?;
    }
    let mut record = bam::Record::new();
    while let Some(result) = reader.read(&mut record) {
        result?;
        sink.head(
            record.flags(),
            record.tid(),
            record.pos() + 1,
            record.mapq(),
            record.qname(),
        );
        sink.mate(record.mtid(), record.mpos() + 1, record.insert_size());
        for &op in record.raw_cigar() {
            sink.cigar(b"MIDNSHP=XB"[(op & 0xf) as usize], op >> 4);
        }
        let seq = record.seq();
        for i in 0..seq.len() {
            sink.base(seq[i]);
        }
        let quals = record.qual();
        if quals.first() != Some(&0xff) {
            for &q in quals {
                sink.qual(q);
            }
        }
        if let Ok(Aux::String(md)) = record.aux(b"MD") {
            sink.md(md.as_bytes());
        }
    }
    Ok(())
}

/// Prints the header and the records as SAM text.
fn view(args: &Args) -> Result<(), Box<dyn std::error::Error>> {
    let mut reader = bam::Reader::from_path(&args.path)?;
    if let Some(reference) = &args.reference {
        reader.set_reference(reference)?;
    }
    let header = bam::Header::from_template(reader.header());
    let mut writer = bam::Writer::from_stdout(&header, bam::Format::Sam)?;
    let mut record = bam::Record::new();
    while let Some(result) = reader.read(&mut record) {
        result?;
        writer.write(&record)?;
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = Args::parse();
    if args.view {
        return view(&args);
    }
    if args.digest {
        let mut sink = Digest::new(args.skip_md);
        run(&args, &mut sink)?;
        println!("{}", sink.report());
    } else {
        let mut sink = Touch::default();
        run(&args, &mut sink)?;
        println!("{}", sink.report());
    }
    Ok(())
}
