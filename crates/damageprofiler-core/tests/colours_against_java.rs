//! The colours of the plot options of `legacy` against what the Java tool
//! draws for them.
//!
//! `tests/golden/java11/colours/expected/colours.tsv` was written by
//! `tests/fixtures/java/Colours.java` inside the container DamageProfiler 1.1
//! runs in, with the tool's jar on the class path: JavaFX's `Color.web` for
//! each line of `tests/fixtures/java/colours.txt`, turned into a
//! `java.awt.Color` as the tool's `LinePlot` does. A line has the value, a
//! tab, and red, green, blue and alpha, or `error` and the exception.
//!
//! This tool takes only the hexadecimal codes that DamageProfiler documents
//! and colour names; for those it must draw what the Java tool draws.

mod common;

use damageprofiler_core::plot::Colour;

/// The recorded lines, without the five defaults at the top.
fn recorded() -> Vec<(String, Option<[u8; 4]>)> {
    let path = common::repository().join("tests/golden/java11/colours/expected/colours.tsv");
    let text = std::fs::read_to_string(&path).expect("the recorded colours");
    text.lines()
        .filter(|line| !line.starts_with("default "))
        .map(|line| {
            let (value, drawn) = line.split_once('\t').expect("value and colour");
            let channels = (!drawn.starts_with("error")).then(|| {
                let numbers: Vec<u8> = drawn
                    .split(' ')
                    .map(|number| number.parse().expect("a channel"))
                    .collect();
                [numbers[0], numbers[1], numbers[2], numbers[3]]
            });
            (value.to_owned(), channels)
        })
        .collect()
}

#[test]
fn every_value_taken_gives_the_colour_the_java_tool_draws() {
    let recorded = recorded();
    assert!(recorded.len() > 200, "{} values", recorded.len());
    let mut taken = 0;
    let mut wrong = Vec::new();
    let mut not_taken = Vec::new();
    for (value, drawn) in &recorded {
        match (Colour::web(value), drawn) {
            (Ok(colour), Some([red, green, blue, 255])) => {
                taken += 1;
                if [colour.red, colour.green, colour.blue] != [*red, *green, *blue] {
                    wrong.push(format!("{value:?}: {colour:?}, Java {drawn:?}"));
                }
            }
            (Ok(colour), _) => wrong.push(format!("{value:?}: {colour:?}, Java {drawn:?}")),
            (Err(_), Some(_)) => not_taken.push(value.as_str()),
            (Err(_), None) => {}
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    // The 147 names in several cases and the hexadecimal codes.
    assert!(taken > 160, "{taken} taken");

    // What JavaFX also takes and this tool refuses: the forms DamageProfiler
    // does not document. A form that is not in this list is refused by
    // mistake.
    let undocumented = |value: &str| {
        let lower = value.to_ascii_lowercase();
        let function = ["rgb(", "rgba(", "hsl(", "hsla(", "0x"]
            .iter()
            .any(|prefix| lower.starts_with(prefix));
        // Digits with an alpha channel, and three digits without `#`, which
        // are more likely meant as a number than as `#rgb`.
        let digits = match lower.strip_prefix('#') {
            Some(digits) => matches!(digits.len(), 4 | 8),
            None => matches!(lower.len(), 3 | 4 | 8),
        };
        function || digits || lower == "transparent"
    };
    let unexplained: Vec<&str> = not_taken
        .iter()
        .copied()
        .filter(|value| !undocumented(value))
        .collect();
    assert!(unexplained.is_empty(), "refused: {unexplained:?}");
}

#[test]
fn the_defaults_are_those_of_the_java_tool() {
    let path = common::repository().join("tests/golden/java11/colours/expected/colours.tsv");
    let text = std::fs::read_to_string(&path).expect("the recorded colours");
    let defaults: Vec<&str> = text
        .lines()
        .filter_map(|line| line.strip_prefix("default "))
        .collect();
    assert_eq!(
        defaults,
        [
            "C>T\t255 0 0 255",
            "G>A\t0 0 255 255",
            "insertions\t255 0 255 255",
            "deletions\t0 128 0 255",
            "other\t128 128 128 255",
        ]
    );
    // The names the Java tool's defaults are written with give the same.
    for (name, expected) in [
        ("red", [255, 0, 0]),
        ("blue", [0, 0, 255]),
        ("FF00FF", [255, 0, 255]),
        ("green", [0, 128, 0]),
        ("grey", [128, 128, 128]),
    ] {
        let colour = Colour::web(name).expect("a colour");
        assert_eq!([colour.red, colour.green, colour.blue], expected, "{name}");
    }
}
