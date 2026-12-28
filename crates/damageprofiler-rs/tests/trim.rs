//! `trim` against trimBam of bamUtil 1.0.15, and what else it does.
//!
//! What trimBam writes comes from the cases in `tests/golden/bamutil`,
//! recorded from the pinned container.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use assert_cmd::Command;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .canonicalize()
        .expect("repository root")
}

fn fixture(name: &str) -> String {
    let path = repository().join("tests/fixtures").join(name);
    path.to_string_lossy().into_owned()
}

fn scratch(name: &str) -> String {
    let directory = Path::new(env!("CARGO_TARGET_TMPDIR")).join("trim");
    fs::create_dir_all(&directory).expect("a directory");
    directory.join(name).to_string_lossy().into_owned()
}

/// Runs a command and gives its exit code, standard output and standard error.
fn run(arguments: &[&str]) -> (i32, String, String) {
    let output = Command::cargo_bin("damageprofiler-rs")
        .expect("binary built")
        .args(arguments)
        .output()
        .expect("the command runs");
    (
        output.status.code().expect("an exit code"),
        String::from_utf8_lossy(&output.stdout).into_owned(),
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

fn reads_of(text: &str) -> Vec<String> {
    text.lines()
        .filter(|line| !line.starts_with('@'))
        .map(str::to_owned)
        .collect()
}

/// The SAM text that a successful run writes, and what it says.
fn text_and_messages(input: &str, more: &[&str]) -> (String, String) {
    let start = ["trim", "-i", input, "-o", "-", "--output-format", "sam"];
    let (code, stdout, stderr) = run(&[&start, more].concat());
    assert_eq!(code, 0, "{stderr}");
    (stdout, stderr)
}

fn trimmed(input: &str, more: &[&str]) -> (Vec<String>, String) {
    let (text, said) = text_and_messages(input, more);
    (reads_of(&text), said)
}

fn before(input: &str) -> Vec<String> {
    reads_of(&fs::read_to_string(input).expect("the fixture"))
}

fn columns(line: &str) -> Vec<&str> {
    line.split('\t').collect()
}

/// The line with its tags in the order of their names.
fn sorted(line: &str) -> Vec<&str> {
    let mut columns = columns(line);
    columns[11..].sort_unstable();
    columns
}

/// The reads that trimBam wrote in a golden case.
fn trim_bam(case: &str) -> Vec<String> {
    let path = format!("tests/golden/bamutil/{case}/expected/trimmed.sam");
    let text = fs::read_to_string(repository().join(path)).expect(case);
    let reads = reads_of(&text);
    assert!(!reads.is_empty(), "{case}");
    reads
}

const COMPAT: [&str; 2] = ["--compat", "bamutil-1.0.15"];

fn lengths<'a>(five: &'a str, three: &'a str) -> [&'a str; 4] {
    ["--length-5p", five, "--length-3p", three]
}

#[test]
fn compat_writes_the_reads_that_trimbam_writes() {
    for (case, input, five, three, clip) in [
        ("mask", "trim.sam", "2", "2", false),
        ("mask-apart", "trim.sam", "4", "1", false),
        ("mask-long", "trim.sam", "30", "30", false),
        ("mask-equal", "trim_equal.sam", "2", "2", false),
        ("mask-simulated", "simulated.sam", "2", "2", false),
        ("clip", "trim.sam", "2", "2", true),
        ("clip-apart", "trim.sam", "4", "1", true),
        ("clip-far", "trim.sam", "7", "3", true),
        ("clip-one-end", "trim.sam", "0", "3", true),
        ("clip-simulated", "simulated.sam", "5", "2", true),
    ] {
        let mut more = [&COMPAT[..], &lengths(five, three)].concat();
        more.extend(clip.then_some("--soft-clip"));
        let (text, _) = text_and_messages(&fixture(input), &more);
        assert!(!text.contains("SO:unsorted") || input != "trim.sam");
        let (ours, theirs) = (reads_of(&text), trim_bam(case));
        assert_eq!(ours.len(), theirs.len(), "{case}");
        for (ours, theirs) in ours.iter().zip(&theirs) {
            assert_eq!(sorted(ours), sorted(theirs), "{case}");
        }
    }
    // trimBam ends with an error at = and X (D-58).
    let more = [&COMPAT[..], &lengths("2", "2"), &["--soft-clip"]].concat();
    let (ours, _) = trimmed(&fixture("trim_equal.sam"), &more);
    let cigars: Vec<&str> = ours.iter().map(|line| columns(line)[5]).collect();
    assert_eq!(cigars, ["2S1=1X30=1X2=2S"; 2]);
}

/// Without `--compat`, the bases of single reads without hard clips are
/// masked as trimBam masks them, and only reads of pairs, hard-clipped and
/// unmapped ones differ.
#[test]
fn masking_differs_for_pairs_hard_clips_and_unmapped_reads_only() {
    let more = lengths("4", "1");
    let (ours, _) = trimmed(&fixture("trim.sam"), &more);
    let mut differ = Vec::new();
    for (ours, theirs) in ours.iter().zip(trim_bam("mask-apart")) {
        let (ours, theirs) = (columns(ours), columns(&theirs));
        assert_eq!(ours[..9], theirs[..9]);
        if ours[9..11] != theirs[9..11] {
            differ.push(ours[0].to_owned());
        }
    }
    differ.sort_unstable();
    differ.dedup();
    let expected = [
        "hard_both_forward",
        "hard_both_reverse",
        "hard_left_forward",
        "hard_left_reverse",
        "pair_200_forward",
        "pair_200_reverse",
        "pair_40_forward",
        "pair_40_reverse",
        "pair_42_forward",
        "pair_42_reverse",
        "pair_improper",
        "pair_through",
        "secondary",
        "unmapped",
        "unmapped_reverse",
    ];
    assert_eq!(differ, expected);
}

/// What `mask` has to leave of the bases, as runs of masked and other bases:
/// `4N36B`.
fn shape(line: &str) -> String {
    let bases = columns(line)[9].as_bytes();
    let runs = bases.chunk_by(|one, other| (*one == b'N') == (*other == b'N'));
    runs.map(|run| {
        let kind = if run[0] == b'N' { 'N' } else { 'B' };
        format!("{}{kind}", run.len())
    })
    .collect()
}

#[test]
fn reads_of_pairs_are_trimmed_as_ends_of_their_fragment() {
    let (masked, _) = trimmed(&fixture("trim.sam"), &lengths("4", "3"));
    let (clipped, _) = trimmed(
        &fixture("trim.sam"),
        &[&lengths("4", "3")[..], &["--soft-clip"]].concat(),
    );
    let mut seen: BTreeMap<(String, bool), (String, String, String)> = BTreeMap::new();
    for (masked, clipped) in masked.iter().zip(&clipped) {
        let (columns, clipped) = (columns(masked), columns(clipped));
        let flag: u16 = columns[1].parse().expect("a flag");
        seen.insert(
            (columns[0].to_owned(), flag & 16 != 0),
            (
                shape(masked),
                clipped[5].to_owned(),
                clipped[3].parse::<u64>().map_or(String::new(), |new| {
                    (new - columns[3].parse::<u64>().expect("a position")).to_string()
                }),
            ),
        );
    }
    for (name, reverse, shape, cigar, moved) in [
        // The other end of the fragment is out of reach, two bases away, and
        // at the end of the read.
        ("pair_200_forward", false, "4N36B", "4S36M", "4"),
        ("pair_200_forward", true, "37B3N", "37M3S", "0"),
        ("pair_200_reverse", false, "3N37B", "3S37M", "3"),
        ("pair_200_reverse", true, "36B4N", "36M4S", "0"),
        ("pair_42_forward", false, "4N35B1N", "4S35M1S", "4"),
        ("pair_42_forward", true, "2N35B3N", "2S35M3S", "2"),
        ("pair_40_forward", false, "4N33B3N", "4S33M3S", "4"),
        ("pair_40_reverse", false, "3N33B4N", "3S33M4S", "3"),
        // The fragment ends before the clipped bases.
        ("pair_through", false, "4N33B6N", "4S33M6S", "4"),
        ("pair_through", true, "7N33B3N", "7S33M3S", "4"),
        // How long the fragment is, is not known.
        ("pair_improper", false, "4N36B", "4S36M", "4"),
        // Neither the first nor the last read: a molecule.
        ("pair_unknown", false, "4N33B3N", "4S33M3S", "4"),
        // Hard-clipped bases count.
        ("hard_left_forward", false, "31B3N", "6H31M3S", "0"),
        ("hard_left_reverse", true, "30B4N", "6H30M4S", "0"),
        ("hard_both_forward", false, "3N29B1N", "1H3S29M1S2H", "1"),
        ("clip_long_forward", false, "4N33B3N", "12S25M3S", "0"),
    ] {
        let expected = (shape.to_owned(), cigar.to_owned(), moved.to_owned());
        assert_eq!(seen[&(name.to_owned(), reverse)], expected, "{name}");
    }
}

/// The columns of a read: bases and reference bases one under the
/// other, from the CIGAR string.
fn aligned(line: &str, reference: &str) -> Vec<(char, u8, u8)> {
    let columns = columns(line);
    let mut place = columns[3].parse::<usize>().expect("a position") - 1;
    let mut bases = columns[9].bytes();
    let mut pairs = Vec::new();
    let mut digits = String::new();
    for letter in columns[5].chars() {
        if letter.is_ascii_digit() {
            digits.push(letter);
            continue;
        }
        for _ in 0..std::mem::take(&mut digits).parse().expect("a length") {
            let under = reference.as_bytes()[place];
            match letter {
                'M' | '=' | 'X' => pairs.push((letter, bases.next().expect("a base"), under)),
                'D' => pairs.push((letter, b'-', under)),
                'I' | 'S' => pairs.push((letter, bases.next().expect("a base"), b'-')),
                _ => {}
            }
            place += usize::from("M=XDN".contains(letter));
        }
    }
    assert_eq!(bases.next(), None);
    pairs
}

fn library_fa() -> String {
    let text = fs::read_to_string(fixture("library.fa")).expect("the reference");
    text.lines().skip(1).collect::<String>().to_uppercase()
}

/// The `MD` and `NM` tags are those of the read as it is written, whether
/// the reference is given or taken from the old tag.
#[test]
fn the_tags_fit_the_trimmed_read() {
    let reference = library_fa();
    let fasta = fixture("library.fa");
    for more in [&[][..], &["--soft-clip"]] {
        let more = [&lengths("7", "3")[..], more].concat();
        let (ours, said) = trimmed(&fixture("trim.sam"), &more);
        assert!(!said.contains("tag"), "{said}");
        let (with_fasta, _) = trimmed(&fixture("trim.sam"), &[&more[..], &["-r", &fasta]].concat());
        assert_eq!(ours, with_fasta);
        let mut checked = 0;
        for line in &ours {
            let columns = columns(line);
            let tag = |name: &str| columns.iter().find_map(|field| field.strip_prefix(name));
            let (md, distance) = (tag("MD:Z:"), tag("NM:i:"));
            if columns[5] == "*" || columns[0] == "no_tags" {
                assert_eq!((md, distance), (None, None), "{line}");
                continue;
            }
            if columns[9] == "*" {
                continue;
            }
            let pairs = aligned(line, &reference);
            let differ = pairs.iter().filter(|(kind, read, under)| match kind {
                'S' => false,
                _ => read != under,
            });
            assert_eq!(distance, Some(&*differ.count().to_string()), "{line}");
            // The reference bases of the tag, without the numbers.
            let letters: String = md.expect("a tag").replace(|c: char| !c.is_alphabetic(), "");
            let expected: String = pairs
                .iter()
                .filter(|(kind, read, under)| match kind {
                    'S' | 'I' => false,
                    _ => read != under,
                })
                .map(|(.., under)| char::from(*under))
                .collect();
            assert_eq!(letters, expected, "{line}");
            checked += 1;
        }
        assert!(checked > 40);
    }
}

/// Tags that cannot be worked out again go away, and everything else stays.
#[test]
fn a_tag_that_would_be_wrong_goes_away() {
    let reads = "\
only_distance\t0\tchrL\t101\t9\t6M\t*\t0\t0\tACGTAC\tIIIIII\tXX:i:1\tNM:i:2
wrong\t0\tchrL\t101\t9\t6M\t*\t0\t0\tACGTAC\tIIIIII\tMD:Z:2\tNM:i:2
masked\t0\tchrL\t101\t9\t6M\t*\t0\t0\tNCGTAN\t!IIII!\tMD:Z:2
none\t0\tchrL\t101\t9\t6M\t*\t0\t0\tACGTAC\tIIIIII\tXX:i:1
";
    let input = scratch("tags.sam");
    fs::write(&input, format!("@SQ\tSN:chrL\tLN:4000\n{reads}")).expect("written");
    let (ours, said) = trimmed(&input, &lengths("1", "1"));
    assert!(
        said.contains("3 of 4 records trimmed, 6 bases masked"),
        "{said}"
    );
    assert!(said.contains("2 lost their MD or NM tag"), "{said}");
    let tags = |line: &String| columns(line)[11..].join(" ");
    let expected = ["XX:i:1", "", "MD:Z:2", "XX:i:1"];
    assert_eq!(ours.iter().map(tags).collect::<Vec<_>>(), expected);

    let fasta = fixture("library.fa");
    let (ours, said) = trimmed(&input, &[&lengths("1", "1")[..], &["-r", &fasta]].concat());
    assert!(!said.contains("lost"), "{said}");
    let reference = &library_fa()[100..106];
    let same = |(ours, theirs): &(u8, u8)| ours != theirs;
    let distance = "NCGTAN".bytes().zip(reference.bytes()).filter(same).count();
    assert_eq!(tags(&ours[0]), format!("XX:i:1 NM:i:{distance}"));
    assert!(tags(&ours[1]).contains("MD:Z:0"), "{}", ours[1]);
}

/// Every base that `--only-damage` masks and no other, worked out here from
/// the reference alone.
#[test]
fn only_bases_that_damage_can_have_changed_are_masked() {
    let reference = library_fa();
    let fasta = fixture("library.fa");
    let input = fixture("trim.sam");
    for (library, treatment, deep) in [
        ("ds", "none", (9, 6)),
        ("ds", "half", (9, 6)),
        ("ds", "full", (9, 6)),
        ("ss", "none", (9, 6)),
        ("ss", "half", (9, 6)),
        ("ss", "full", (9, 6)),
        ("ds", "none", (0, 20)),
        ("ss", "none", (9, 0)),
    ] {
        let (five, three) = (deep.0.to_string(), deep.1.to_string());
        let kind = ["--library", library, "--treatment", treatment];
        let more = [&["--only-damage", "-r", &fasta], &kind[..]];
        let more = [&more.concat()[..], &lengths(&five, &three)].concat();
        let (ours, said) = trimmed(&input, &more);
        assert!(said.contains("only bases that damage can have changed"));
        let mut masked = 0;
        for (ours, before) in ours.iter().zip(before(&input)) {
            let (ours, before) = (columns(ours), columns(&before));
            let flag: u16 = ours[1].parse().expect("a flag");
            assert_eq!(ours[..9], before[..9]);
            if flag & 4 != 0 || ours[9] == "*" {
                assert_eq!(ours[9], before[9]);
                continue;
            }
            let expected = damaged(&before, &reference, library, treatment, deep);
            for (place, base) in before[9].bytes().enumerate() {
                let new = if expected.contains(&place) {
                    b'N'
                } else {
                    base
                };
                let name = (ours[0], library, treatment, place);
                assert_eq!(ours[9].as_bytes()[place], new, "{name:?}");
                if ours[10] != "*" {
                    let quality = ours[10].as_bytes()[place];
                    let old = before[10].as_bytes()[place];
                    let new = if expected.contains(&place) { b'!' } else { old };
                    assert_eq!(quality, new, "{name:?}");
                }
            }
            masked += expected.len();
        }
        assert!(masked > 20, "{library} {treatment}: {masked}");
        assert!(said.contains(&format!("{masked} bases masked")), "{said}");
    }
}

/// The stored places of the bases that damage can have changed.
fn damaged(
    columns: &[&str],
    reference: &str,
    library: &str,
    treatment: &str,
    (five, three): (i64, i64),
) -> Vec<usize> {
    let flag: u16 = columns[1].parse().expect("a flag");
    let template: i64 = columns[8].parse().expect("a number");
    let reverse = flag & 16 != 0;
    // Each base of the molecule, hard-clipped ones included: its place in the
    // read, and where on the reference it is.
    let mut molecule: Vec<(Option<usize>, Option<usize>)> = Vec::new();
    let (mut stored, mut place) = (0, columns[3].parse::<usize>().expect("a position") - 1);
    let start = place;
    let mut skipped = Vec::new();
    let mut digits = String::new();
    for letter in columns[5].chars() {
        if letter.is_ascii_digit() {
            digits.push(letter);
            continue;
        }
        for _ in 0..std::mem::take(&mut digits).parse().expect("a length") {
            match letter {
                'H' => molecule.push((None, None)),
                'S' | 'I' => molecule.push((Some(stored), None)),
                'M' | '=' | 'X' => molecule.push((Some(stored), Some(place))),
                'N' => skipped.push(place),
                _ => {}
            }
            stored += usize::from("SIM=X".contains(letter));
            place += usize::from("M=XDN".contains(letter));
        }
    }
    if reverse {
        molecule.reverse();
    }
    let last_read = flag & 0xc1 == 0x81;
    let pair = last_read || flag & 0xc1 == 0x41;
    // How far the far end of the fragment is from the end of the read.
    let ahead = if !pair {
        Some(0)
    } else if flag & 2 != 0 && (template < 0) == reverse {
        let clipped = molecule
            .iter()
            .rev()
            .take_while(|(_, under)| under.is_none());
        Some(template.abs() - (place - start) as i64 - clipped.count() as i64)
    } else {
        None
    };
    let base = |place: usize| reference.as_bytes()[place];
    let count = molecule.len() as i64;
    let mut found = Vec::new();
    for (from_start, (stored, under)) in molecule.iter().enumerate() {
        let (Some(stored), Some(under)) = (*stored, *under) else {
            continue;
        };
        let near = from_start as i64;
        let far = ahead.map(|ahead| count - 1 - near + ahead);
        let (from_five, from_three) = if last_read {
            (far, Some(near))
        } else {
            (Some(near), far)
        };
        // On the strand of the fragment.
        let backwards = reverse != last_read;
        let is = |letter| base(under) == letter;
        let (is_c, is_g) = if backwards {
            (is(b'G'), is(b'C'))
        } else {
            (is(b'C'), is(b'G'))
        };
        // The base next to a skipped region is next to another one in the
        // molecule, so its context is not known and it may be damaged.
        let (next, partner) = if is(b'C') {
            (under + 1, b'G')
        } else {
            (under - 1, b'C')
        };
        let cpg = base(next) == partner || skipped.contains(&next);
        let keeps = |distance: i64| match treatment {
            "none" => true,
            "half" => distance == 0 || cpg,
            _ => cpg,
        };
        let at_five = from_five.is_some_and(|far| far < five && is_c && keeps(far));
        let three_base = if library == "ds" { is_g } else { is_c };
        let at_three = from_three.is_some_and(|far| far < three && three_base && keeps(far));
        if at_five || at_three {
            found.push(stored);
        }
    }
    found
}

/// Where the context of a base is not known, the base may be damaged.
#[test]
fn a_base_of_unknown_context_is_masked() {
    // The C at the first place may be followed by anything but is followed by
    // an A; the one at the last place is the end of what the tag knows.
    let read = "r\t0\tchrL\t101\t9\t6M\t*\t0\t0\tCACACC\tIIIIII\tMD:Z:6\n";
    let input = scratch("context.sam");
    fs::write(&input, format!("@SQ\tSN:chrL\tLN:4000\n{read}")).expect("written");
    let more = ["--only-damage", "--library", "ss", "--treatment", "full"];
    let (ours, _) = trimmed(&input, &[&more[..], &lengths("3", "3")].concat());
    assert_eq!(columns(&ours[0])[9], "CACACN");
}

/// `--profile` trims as deep as the damage of the file is above the limit.
#[test]
fn the_lengths_come_from_the_damage() {
    let folder = scratch("profile");
    let input = fixture("library.sam");
    let fasta = fixture("library.fa");
    let arguments = ["-i", &input, "-r", &fasta, "-o", &folder];
    let window = ["--window", "30", "--library", "ss", "--treatment", "half"];
    let (code, _, stderr) = run(&[&["profile"], &arguments[..], &window].concat());
    assert_eq!(code, 0, "{stderr}");
    let file = format!("{folder}/damageprofiler-rs.json");

    // The substitutions in every context, from the table.
    let table = fs::read_to_string(format!("{folder}/frequencies.tsv")).expect("the table");
    let mut lines = table.lines().map(columns);
    let names = lines.next().expect("a header");
    let rows: Vec<Vec<&str>> = lines.collect();
    let column = |name: &str| names.iter().position(|other| *other == name).expect(name);
    let depth = |end: &str, substitution: &str, limit: f64| {
        rows.iter()
            .filter(|row| row[column("end")] == end)
            .position(|row| row[column(substitution)].parse::<f64>().expect("a number") <= limit)
            .expect("it falls so far")
    };
    let mut seen = Vec::new();
    for limit in ["0.05", "0.1", "0.2"] {
        let number: f64 = limit.parse().expect("a number");
        let start = ["--profile", &file, "--max-frequency", limit];
        for (more, three) in [(&[][..], "C>T"), (&["--library", "ds"], "G>A")] {
            let (_, said) = trimmed(&input, &[&start[..], more].concat());
            let (five, three) = (depth("5p", "C>T", number), depth("3p", three, number));
            let expected = format!("{five} bases at the 5' end and {three} at the 3' end\n");
            assert!(said.contains(&expected), "{limit}: {expected}{said}");
            seen.push((five, three));
        }
    }
    seen.dedup();
    assert!(seen.len() > 3, "{seen:?}");

    // With --only-damage, the damage is that of the bases that keep it, as
    // the file has it.
    let summary = fs::read_to_string(&file).expect("the file");
    let summary: serde_json::Value = serde_json::from_str(&summary).expect("JSON");
    let damage = &summary["strata"][0]["deamination"];
    let depth = |end: &str| {
        let frequencies = damage[end]["frequencies"].as_array().expect("a list");
        frequencies
            .iter()
            .position(|value| value.as_f64().is_some_and(|value| value <= 0.2))
    };
    let start = ["--profile", &file, "--max-frequency", "0.2"];
    let more = [&start[..], &["--only-damage", "-r", &fasta]].concat();
    let (code, _, said) = run(&[&["trim", "-i", &input, "-o", "-"], &more[..]].concat());
    match (depth("5p"), depth("3p")) {
        (Some(five), Some(three)) => {
            assert_eq!(code, 0, "{said}");
            assert!(said.contains(&format!("{five} bases at the 5' end and {three} at")));
        }
        _ => {
            assert_eq!(code, 2);
            assert!(
                said.contains("does not fall to 0.2 within the 30 positions"),
                "{said}"
            );
        }
    }

    // A length that is given wins, and one end alone can be given.
    let (_, said) = trimmed(&input, &[&start[..], &["--length-3p", "17"]].concat());
    assert!(said.contains("and 17 at the 3' end"), "{said}");
    let never = ["--profile", &file, "--max-frequency", "0"];
    let start = ["trim", "-i", &input, "-o", "-"];
    let (code, _, said) = run(&[&start, &never[..]].concat());
    assert_eq!(code, 2);
    for text in [
        "the 5' end does not fall to 0 within",
        "--max-frequency",
        "--length-5p",
    ] {
        assert!(said.contains(text), "{said}");
    }
}

#[test]
fn a_treatment_has_lengths_of_its_own() {
    let input = fixture("simulated.sam");
    for (more, five, three) in [
        (&["--treatment", "none"][..], 10, 10),
        (&["--treatment", "half", "--library", "ss"], 2, 2),
        (&["--treatment", "half", "--length-3p", "5"], 2, 5),
        (
            &[
                "--treatment",
                "full",
                "--length-5p",
                "1",
                "--length-3p",
                "0",
            ],
            1,
            0,
        ),
        (&["--length-5p", "3"], 3, 0),
        (&["--length-3p", "3", "--library", "ds"], 0, 3),
    ] {
        let (_, said) = trimmed(&input, more);
        let expected = format!("{five} bases at the 5' end and {three} at the 3' end\n");
        assert!(said.contains(&expected), "{more:?}: {said}");
    }
}

/// Clipping moves reads, so the header no longer says that they are sorted.
#[test]
fn the_order_is_only_promised_where_it_holds() {
    let two = lengths("2", "2");
    for (more, order, note) in [
        (&["--soft-clip"][..], "SO:unsorted", true),
        (&[], "SO:coordinate", false),
        (
            &["--soft-clip", COMPAT[0], COMPAT[1]],
            "SO:coordinate",
            true,
        ),
    ] {
        let more = [&two[..], more].concat();
        let (text, said) = text_and_messages(&fixture("trim.sam"), &more);
        assert!(
            text.starts_with(&format!("@HD\tVN:1.6\t{order}\n")),
            "{more:?}"
        );
        assert_eq!(said.contains("sort the output"), note, "{said}");
        assert!(text.contains("@PG\tID:damageprofiler-rs"));
    }
}

/// A read that is clipped away is unmapped and still there; one that is
/// secondary or supplementary still says so.
#[test]
fn a_read_that_is_clipped_away_is_unmapped() {
    let more = [&lengths("2", "2")[..], &["--soft-clip"]].concat();
    let input = fixture("trim.sam");
    let (ours, said) = trimmed(&input, &more);
    assert!(said.contains("3 have no aligned base left"), "{said}");
    let mut gone = Vec::new();
    for (ours, before) in ours.iter().zip(before(&input)) {
        let (ours, before) = (columns(ours), columns(&before));
        assert_eq!((ours[0], &ours[9..11]), (before[0], &before[9..11]));
        if ours[5] == "*" && before[5] != "*" {
            assert_eq!((ours[3], ours[4]), (before[3], "0"));
            assert_eq!(ours[11..], ["RG:Z:one"]);
            gone.push((ours[0], ours[1]));
        }
    }
    let expected = [
        ("tiny_forward", "4"),
        ("supplementary", "2052"),
        ("tiny_reverse", "20"),
    ];
    assert_eq!(gone, expected);
}

/// One read of a proper pair that is clipped away is not of one any more.
#[test]
fn a_pair_that_loses_a_read_is_not_proper() {
    let read = "r\t99\tchrL\t101\t9\t2M\t=\t301\t202\tAC\tII\tXX:i:1\n";
    let input = scratch("proper.sam");
    fs::write(&input, format!("@SQ\tSN:chrL\tLN:4000\n{read}")).expect("written");
    for compat in [&[][..], &COMPAT] {
        let more = [&lengths("2", "2")[..], &["--soft-clip"], compat].concat();
        let (ours, _) = trimmed(&input, &more);
        assert_eq!(
            ours,
            ["r\t101\tchrL\t101\t0\t*\t=\t301\t202\tAC\tII\tXX:i:1"]
        );
    }
}

/// With `--only-damage`, reads whose reference bases are not known stay as
/// they are; without, how far to trim is known all the same.
#[test]
fn a_read_without_a_usable_reference_is_trimmed_only_if_that_does_not_matter() {
    let reads = "\
wrong\t0\tchrL\t101\t9\t6M\t*\t0\t0\tCCGTAC\tIIIIII\tMD:Z:2\tNM:i:2
beyond\t0\tchrL\t3999\t9\t6M\t*\t0\t0\tCCGTAC\tIIIIII\tMD:Z:2
other\t0\tchrL\t101\t9\t6M\t*\t0\t0\tCCGTAC\tIIIIII\tMD:Z:6
";
    let input = scratch("unusable.sam");
    fs::write(&input, format!("@SQ\tSN:chrL\tLN:4000\n{reads}")).expect("written");
    let two = lengths("2", "2");
    let (ours, said) = trimmed(&input, &[&two[..], &["--only-damage"]].concat());
    assert_eq!(ours[0], reads_of(reads)[0]);
    assert!(
        said.contains("2 left as they were: an MD tag that does not fit"),
        "{said}"
    );
    assert!(!said.contains("warning"), "{said}");
    let fasta = fixture("library.fa");
    let more = [&two[..], &["-r", &fasta]].concat();
    let (ours, said) = trimmed(&input, &[&more[..], &["--only-damage"]].concat());
    assert_eq!(ours[1], reads_of(reads)[1]);
    assert!(said.contains("1 left as they were: past the end"), "{said}");
    let warning = "warning: 1 with an MD tag that gives other bases than the reference";
    assert!(said.contains(warning), "{said}");
    let (ours, said) = trimmed(&input, &more);
    assert!(ours.iter().all(|line| shape(line) == "2N2B2N"), "{ours:?}");
    assert_eq!(columns(&ours[1]).len(), 11, "{}", ours[1]);
    assert!(said.contains("1 lost their MD or NM tag"), "{said}");
    assert!(said.contains(warning), "{said}");
}

/// Trimming twice is trimming once.
#[test]
fn what_is_trimmed_stays_as_it_is() {
    let fasta = fixture("library.fa");
    for more in [&[][..], &["--soft-clip"], &["--only-damage", "-r", &fasta]] {
        let more = [&lengths("4", "3")[..], more].concat();
        let (text, said) = text_and_messages(&fixture("trim.sam"), &more);
        assert!(!said.contains(" 0 of"), "{said}");
        let once = scratch("once.sam");
        fs::write(&once, &text).expect("written");
        let (twice, said) = trimmed(&once, &more);
        assert_eq!(twice, reads_of(&text), "{more:?}");
        assert!(
            said.starts_with("0 of 57 records trimmed, 0 bases"),
            "{said}"
        );
    }
}

#[test]
fn every_format_and_number_of_threads_gives_the_same_reads() {
    let input = fixture("simulated.sam");
    let reference = fixture("simulated.fa");
    for more in [&["--soft-clip"][..], &["--only-damage"]] {
        let more = [&lengths("5", "3")[..], more, &["-r", &reference]].concat();
        let (expected, _) = trimmed(&input, &more);
        for (threads, name) in [
            ("1", "a.bam"),
            ("4", "b.bam"),
            ("3", "c.sam"),
            ("2", "d.cram"),
        ] {
            let output = scratch(name);
            let start = ["trim", "-i", &input, "-o", &output, "-@", threads];
            let (code, _, stderr) = run(&[&start, &more[..]].concat());
            assert_eq!(code, 0, "{stderr}");
            // Nothing to trim passes the reads on as they are.
            let nothing = [&lengths("0", "0")[..], &["-r", &reference]].concat();
            let (reads, said) = trimmed(&output, &nothing);
            assert!(said.starts_with("0 of 2000 records"), "{said}");
            assert_eq!(reads.len(), expected.len());
            for (ours, expected) in reads.iter().zip(&expected) {
                assert_eq!(sorted(ours), sorted(expected), "{name}");
            }
        }
    }
}

#[test]
fn what_makes_no_sense_is_refused() {
    let input = scratch("refused.sam");
    fs::copy(fixture("trim.sam"), &input).expect("a copy");
    let output = scratch("refused.bam");
    let table = scratch("refused.sam.json");
    fs::copy(fixture("rescale.csv"), &table).expect("a copy");
    let _ = fs::remove_file(&output);
    let two = lengths("2", "2");
    for (more, code, message) in [
        (&["-o", &output][..], 1, "how many bases to trim?"),
        (&["-o", &output, "--library", "ss"], 1, "how many bases"),
        (&["-o", &output, "--treatment", "full"], 1, "methylated"),
        (
            &["-o", &output, "--treatment", "full", "--length-5p", "2"],
            1,
            "methylated",
        ),
        (
            &[
                "-o",
                &output,
                "--treatment",
                "half",
                "--max-frequency",
                "0.1",
            ],
            1,
            "--profile",
        ),
        (
            &["-o", &output, "--profile", "x", "--max-frequency", "1.5"],
            1,
            "from 0 to 1",
        ),
        (&["-o", &output, "--profile", "nowhere"], 2, "nowhere"),
        (
            &["-o", &output, "--profile", &table],
            2,
            "not a summary file",
        ),
        (
            &["-o", &table, "--profile", &table, "--output-format", "sam"],
            1,
            "same file",
        ),
        (
            &[
                "-o",
                &output,
                "--treatment",
                "half",
                "--soft-clip",
                "--only-damage",
            ],
            1,
            "cannot be used with",
        ),
        (
            &[
                "-o",
                &output,
                "--treatment",
                "half",
                "--only-damage",
                COMPAT[0],
                COMPAT[1],
            ],
            1,
            "cannot be used with",
        ),
        (&["-o", &input, "--treatment", "half"], 2, "is the input"),
        (
            &["-o", "x.txt", "--treatment", "half"],
            1,
            "--output-format",
        ),
        (
            &[
                "-o",
                &output,
                "--output-format",
                "cram",
                "--treatment",
                "half",
            ],
            1,
            "writing CRAM needs --reference",
        ),
    ] {
        let (exit, _, stderr) = run(&[&["trim", "-i", &input], more].concat());
        assert_eq!(exit, code, "{more:?}: {stderr}");
        assert!(stderr.contains(message), "{more:?}: {stderr}");
        assert!(!Path::new(&output).exists(), "{more:?}");
    }
    let streams = ["trim", "-i", "-", "--profile", "-", "-o", &output];
    let (exit, _, stderr) = run(&streams);
    assert_eq!(exit, 1);
    assert!(stderr.contains("both standard input"), "{stderr}");
    assert_eq!(before(&input), before(&fixture("trim.sam")));

    // Without a tag and a reference, which bases are damaged is not known;
    // how long the read is, is.
    let only = [
        &["trim", "-i", &input, "-o", &output, "--only-damage"],
        &two[..],
    ]
    .concat();
    let (exit, _, stderr) = run(&only);
    assert_eq!(exit, 2);
    assert!(
        stderr.contains("read no_tags: it has no MD tag"),
        "{stderr}"
    );
    let broken = scratch("broken.sam");
    let read = "r\t0\tchrL\t101\t9\t7M\t*\t0\t0\tACGTAC\tIIIIII\n";
    for (read, message) in [
        (
            read.to_owned(),
            "CIGAR describes 7 read bases, the sequence has 6",
        ),
        (
            read.replace("7M", "6M").replace("IIIIII", "IIIII"),
            "5 base qualities for 6 bases",
        ),
    ] {
        fs::write(&broken, format!("@SQ\tSN:chrL\tLN:4000\n{read}")).expect("written");
        let (exit, _, stderr) = run(&[&["trim", "-i", &broken, "-o", &output], &two[..]].concat());
        assert_eq!(exit, 2, "{stderr}");
        assert!(stderr.contains(message), "{stderr}");
    }
}
