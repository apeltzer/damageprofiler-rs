//! The `@PG` line that a program adds to the header of a file it writes.
//!
//! The header stays the text it was, so nothing that a parser does not know
//! or would order otherwise is lost.

/// What the header is told of the program that writes the file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Program {
    /// Its name, which is also its `ID` if no line has it yet.
    pub name: String,
    /// Its version.
    pub version: String,
    /// The command line.
    pub command_line: String,
}

/// The value of a field of a header line.
fn field<'a>(line: &'a [u8], name: &[u8; 2]) -> Option<&'a [u8]> {
    line.split(|&byte| byte == b'\t')
        .skip(1)
        .find_map(|field| field.strip_prefix(name)?.strip_prefix(b":"))
}

/// A text that fits into a field: without line ends and tabs.
fn on_one_line(text: &str) -> String {
    text.chars()
        .map(|c| if c.is_control() { ' ' } else { c })
        .collect()
}

/// The header without the promise that the reads are sorted by position, for
/// a program that moves them: `SO:coordinate` becomes `SO:unsorted`, and the
/// order below it, `SS`, goes away.
#[must_use]
pub fn no_longer_sorted(header: &[u8]) -> Vec<u8> {
    let end = header
        .iter()
        .position(|&byte| byte == b'\n')
        .unwrap_or(header.len());
    let (first, rest) = header.split_at(end);
    if !first.starts_with(b"@HD\t") {
        return header.to_vec();
    }
    let (first, line_end) = match first.strip_suffix(b"\r") {
        Some(first) => (first, &b"\r"[..]),
        None => (first, &b""[..]),
    };
    if field(first, b"SO") != Some(b"coordinate") {
        return header.to_vec();
    }
    let fields: Vec<&[u8]> = first
        .split(|&byte| byte == b'\t')
        .filter(|field| !field.starts_with(b"SS:"))
        .map(|field| match field {
            b"SO:coordinate" => b"SO:unsorted",
            field => field,
        })
        .collect();
    [&fields.join(&b'\t'), line_end, rest].concat()
}

/// The header with a `@PG` line for `program` at its end, as `samtools` adds
/// its own.
///
/// `PP` names the program before. A file that was merged can have several
/// chains of programs; each gets a line of its own then. An `ID` that is
/// there already gets a number: `name.1`, `name.2` and so on.
#[must_use]
pub fn add_program(header: &[u8], program: &Program) -> Vec<u8> {
    let lines = || {
        header
            .split(|&byte| byte == b'\n')
            .map(|line| line.strip_suffix(b"\r").unwrap_or(line))
            .filter(|line| line.starts_with(b"@PG\t"))
    };
    let mut ids: Vec<Vec<u8>> = lines()
        .filter_map(|line| field(line, b"ID"))
        .map(<[u8]>::to_vec)
        .collect();
    let followed: Vec<&[u8]> = lines().filter_map(|line| field(line, b"PP")).collect();
    let mut last: Vec<Option<Vec<u8>>> = ids
        .iter()
        .filter(|id| !followed.contains(&id.as_slice()))
        .cloned()
        .map(Some)
        .collect();
    if last.is_empty() {
        last.push(None);
    }

    let mut text = header.to_vec();
    if !text.is_empty() && !text.ends_with(b"\n") {
        text.push(b'\n');
    }
    let name = on_one_line(&program.name);
    let mut number = 0;
    for before in last {
        let mut id = name.clone().into_bytes();
        while ids.contains(&id) {
            number += 1;
            id = format!("{name}.{number}").into_bytes();
        }
        text.extend_from_slice(b"@PG\tID:");
        text.extend_from_slice(&id);
        text.extend_from_slice(format!("\tPN:{name}").as_bytes());
        if let Some(before) = before {
            text.extend_from_slice(b"\tPP:");
            text.extend_from_slice(&before);
        }
        let version = on_one_line(&program.version);
        let command_line = on_one_line(&program.command_line);
        text.extend_from_slice(format!("\tVN:{version}\tCL:{command_line}\n").as_bytes());
        ids.push(id);
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_header_no_longer_says_that_the_reads_are_sorted() {
        for (before, after) in [
            (
                "@HD\tVN:1.6\tSO:coordinate\tSS:coordinate:queryname\n@SQ\tSN:SO:coordinate\tLN:1\n",
                "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:SO:coordinate\tLN:1\n",
            ),
            (
                "@HD\tVN:1.6\tSO:coordinate\tGO:none\r\n@CO\tx\r\n",
                "@HD\tVN:1.6\tSO:unsorted\tGO:none\r\n@CO\tx\r\n",
            ),
            ("@HD\tVN:1.6\tSO:coordinate", "@HD\tVN:1.6\tSO:unsorted"),
            ("@HD\tVN:1.6\tSO:queryname\n", "@HD\tVN:1.6\tSO:queryname\n"),
            ("@CO\tSO:coordinate\n", "@CO\tSO:coordinate\n"),
            ("", ""),
        ] {
            assert_eq!(no_longer_sorted(before.as_bytes()), after.as_bytes());
        }
    }

    fn added(header: &str) -> String {
        let program = Program {
            name: "dp".to_owned(),
            version: "1.0".to_owned(),
            command_line: "dp score\t-i\na.bam".to_owned(),
        };
        let text = String::from_utf8(add_program(header.as_bytes(), &program)).unwrap();
        text.strip_prefix(header)
            .expect("the header first")
            .to_owned()
    }

    #[test]
    fn the_line_follows_the_last_program() {
        let end = "\tVN:1.0\tCL:dp score -i a.bam\n";
        assert_eq!(added(""), format!("@PG\tID:dp\tPN:dp{end}"));
        assert_eq!(added("@CO\tx"), format!("\n@PG\tID:dp\tPN:dp{end}"));
        assert_eq!(
            added("@PG\tID:bwa\n@PG\tID:sort\tPP:bwa\n@CO\t@PG\tID:no\n"),
            format!("@PG\tID:dp\tPN:dp\tPP:sort{end}")
        );
        assert_eq!(
            added("@PG\tID:dp\r\n@PG\tID:dp.1\tPP:dp\r\n"),
            format!("@PG\tID:dp.2\tPN:dp\tPP:dp.1{end}")
        );
    }

    #[test]
    fn each_chain_gets_a_line() {
        let end = "\tVN:1.0\tCL:dp score -i a.bam\n";
        assert_eq!(
            added("@PG\tID:a\n@PG\tID:b\n@PG\tID:c\tPP:a\n"),
            format!("@PG\tID:dp\tPN:dp\tPP:b{end}@PG\tID:dp.1\tPN:dp\tPP:c{end}")
        );
    }
}
