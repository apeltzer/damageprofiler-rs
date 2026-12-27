//! The damage model against what mapDamage 2.2.3 computes.
//!
//! `tests/golden/r/briggs-*/expected/briggs.tsv` was written by
//! `tests/fixtures/r/briggs.R`, which calls the functions of mapDamage in its
//! container on the `misincorporation.txt` of a recorded run of mapDamage,
//! with every number at full precision.
//!
//! The smoother of gam at other numbers of positions can be compared with
//!
//! ```text
//! GAM_SMOOTHERS=/path/to/smoothers.tsv \
//!     cargo test -p damageprofiler-core --test briggs_against_mapdamage -- --ignored
//! ```

mod common;

use std::fs;

use damageprofiler_core::briggs::{
    Composition, Data, Model, NickModel, Nicks, Pairs, Parameters, Smoother, overhangs,
    substitution_matrix,
};

const CASES: [&str; 4] = ["library", "qualities-q20", "simulated", "two-refs"];

/// mapDamage's default of `--seq-length`.
const POSITIONS: usize = 12;

/// The lines of a recording that begin with `kind`, without it.
fn recorded(case: &str, kind: &str) -> Vec<Vec<String>> {
    let path =
        common::repository().join(format!("tests/golden/r/briggs-{case}/expected/briggs.tsv"));
    let text = fs::read_to_string(path).expect("the recording is there");
    let lines: Vec<Vec<String>> = text
        .lines()
        .map(|line| line.split('\t').map(str::to_owned).collect::<Vec<_>>())
        .filter(|fields| fields[0] == kind)
        .map(|fields| fields[1..].to_vec())
        .collect();
    assert!(!lines.is_empty(), "{case} has lines of {kind}");
    lines
}

fn numbers(fields: &[String]) -> Vec<f64> {
    fields
        .iter()
        .map(|field| match field.as_str() {
            "-Inf" => f64::NEG_INFINITY,
            field => field.parse().expect("a number"),
        })
        .collect()
}

#[track_caller]
fn assert_close(ours: &[f64], theirs: &[f64], tolerance: f64, what: &str) {
    assert_eq!(ours.len(), theirs.len(), "{what}");
    for (i, (ours, theirs)) in ours.iter().zip(theirs).enumerate() {
        assert!(
            ours == theirs || (ours - theirs).abs() <= tolerance,
            "{what}, number {i}: ours {ours}, mapDamage's {theirs}"
        );
    }
}

/// The counts at one end in the recorded `misincorporation.txt`, summed over
/// sequences and strands. The bases that were read as they are include those
/// deleted from the read, as in mapDamage.
fn counts(case: &str, end: &str) -> Vec<Pairs> {
    let path = common::repository().join(format!(
        "tests/golden/mapdamage/{case}/expected/misincorporation.txt"
    ));
    let text = fs::read_to_string(path).expect("the table is there");
    let mut lines = text.lines().filter(|line| !line.starts_with('#'));
    let header: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    let column = |name: &str| {
        header
            .iter()
            .position(|field| *field == name)
            .expect("a column")
    };
    let bases = ["A", "C", "G", "T"];
    let mut rows = vec![[[0; 4]; 4]; POSITIONS];
    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        let position: usize = fields[column("Pos")].parse().expect("a position");
        if fields[column("End")] != end || position > POSITIONS {
            continue;
        }
        let number = |name: &str| fields[column(name)].parse::<u64>().expect("a count");
        for (i, reference) in bases.iter().enumerate() {
            let mut same = number(reference);
            for (j, read) in bases.iter().enumerate() {
                if i != j {
                    let changed = number(&format!("{reference}>{read}"));
                    rows[position - 1][i][j] += changed;
                    same -= changed;
                }
            }
            rows[position - 1][i][i] += same;
        }
    }
    rows
}

fn data(case: &str, ends: &str) -> Data {
    let (five_prime, three_prime) = (counts(case, "5p"), counts(case, "3p"));
    match ends {
        "both" => Data::both(&five_prime, &three_prime),
        "forward" => Data::five_prime(&five_prime),
        "reverse" => Data::three_prime(&three_prime),
        _ => panic!("{ends}"),
    }
    .expect("data")
}

fn nick_model(name: &str) -> NickModel {
    match name {
        "smoothed" => NickModel::Smoothed,
        "raw" => NickModel::Raw,
        "fixed" => NickModel::Fixed,
        "single" => NickModel::SingleStranded,
        _ => panic!("{name}"),
    }
}

fn composition(case: &str, model: &str) -> Composition {
    match model {
        "hky85" => {
            let shares = numbers(&recorded(case, "acgt")[0]);
            Composition::new(shares.try_into().expect("four shares")).expect("a composition")
        }
        "jukes-cantor" => Composition::EQUAL,
        _ => panic!("{model}"),
    }
}

#[test]
fn the_data_are_those_mapdamage_reads() {
    for case in CASES {
        for ends in ["both", "forward", "reverse"] {
            let ours: Vec<Vec<f64>> = data(case, ends)
                .rows()
                .iter()
                .map(|pairs| {
                    let totals = pairs.iter().map(|row| row.iter().sum());
                    let changed = (0..4)
                        .flat_map(|i| (0..4).filter(move |j| *j != i).map(move |j| pairs[i][j]));
                    totals
                        .chain(changed)
                        .map(|count: u64| count as f64)
                        .collect()
                })
                .collect();
            // Without the position, their first number.
            let theirs: Vec<Vec<f64>> = recorded(case, "data")
                .iter()
                .filter(|line| line[0] == ends)
                .map(|line| numbers(&line[2..]))
                .collect();
            assert_eq!(ours, theirs, "{case}, {ends}");
        }
    }
}

/// mapDamage's matrix of substitutions, which is the transpose of ours: its
/// row for a reference base has the probabilities of that base for each base
/// of the sample, and not the other way round (D-38).
fn transposed(matrix: [[f64; 4]; 4]) -> [[f64; 4]; 4] {
    std::array::from_fn(|i| std::array::from_fn(|j| matrix[j][i]))
}

#[test]
fn the_substitutions_are_mapdamages_transposed() {
    let lines = recorded("simulated", "pmat");
    assert_eq!(lines.len(), 16);
    for line in lines {
        let theirs = numbers(&line[1..]);
        let ours = transposed(substitution_matrix(
            theirs[0],
            theirs[1],
            &composition("simulated", &line[0]),
        ));
        assert_close(
            ours.as_flattened(),
            &theirs[2..],
            1e-14,
            &line[..3].join(" "),
        );
    }
}

#[test]
fn the_overhangs_are_mapdamages() {
    let lines = recorded("simulated", "lambda");
    assert_eq!(lines.len(), 21);
    for line in lines {
        let what = line[..3].join(" ");
        let theirs = numbers(&line[1..]);
        let (lambda, dispersion) = (theirs[0], theirs[1]);
        if lambda == 0.0 {
            // Overhangs without end; R has no such distribution.
            assert!(theirs[2..].iter().all(|share| share.is_nan()), "{what}");
            continue;
        }
        let from_the_end = overhangs(lambda, dispersion, POSITIONS);
        let mut ours = Vec::new();
        if line[0] != "reverse" {
            ours.extend(from_the_end.iter());
        }
        if line[0] != "forward" {
            ours.extend(from_the_end.iter().rev());
        }
        assert_close(&ours, &theirs[2..], 1e-14, &what);
    }
}

#[test]
fn the_smoother_is_that_of_gam() {
    let ours = Smoother::new(POSITIONS).expect("a smoother");
    let theirs: Vec<Vec<f64>> = recorded("simulated", "smoother")
        .iter()
        .filter(|line| line[0] == "row")
        .map(|line| numbers(&line[1..]))
        .collect();
    assert_eq!(theirs.len(), POSITIONS);
    for (row, (ours, theirs)) in ours.matrix().iter().zip(&theirs).enumerate() {
        assert_close(ours, theirs, 1e-9, &format!("row {row}"));
    }
}

#[test]
#[ignore = "needs GAM_SMOOTHERS, lines of n and a row of the smoother of gam for n positions"]
fn the_smoother_is_that_of_gam_at_other_lengths() {
    let path = std::env::var("GAM_SMOOTHERS").expect("GAM_SMOOTHERS names a file");
    let text = fs::read_to_string(path).expect("the file is there");
    let lines: Vec<Vec<f64>> = text
        .lines()
        .map(|line| {
            let fields = line.trim_end().split('\t');
            fields
                .map(|field| field.parse().expect("a number"))
                .collect()
        })
        .collect();
    let mut compared = 0;
    let mut largest: f64 = 0.0;
    for positions in Smoother::MIN..=Smoother::MAX {
        let ours = Smoother::new(positions).expect("a smoother");
        let theirs: Vec<_> = lines
            .iter()
            .filter(|line| line[0] == positions as f64)
            .collect();
        assert_eq!(theirs.len(), positions);
        let mut difference: f64 = 0.0;
        for (ours, theirs) in ours.matrix().iter().zip(theirs) {
            for (ours, theirs) in ours.iter().zip(&theirs[1..]) {
                difference = difference.max((ours - theirs).abs());
            }
        }
        eprintln!("{positions}: {difference:e}");
        largest = largest.max(difference);
        compared += 1;
    }
    assert!(largest < 1e-7, "{largest:e}");
    eprintln!("{compared} smoothers compared");
}

#[test]
fn the_nick_frequencies_are_mapdamages() {
    for case in CASES {
        for line in recorded(case, "nu") {
            let nicks = Nicks::new(&data(case, &line[0]), nick_model(&line[1])).expect("nicks");
            let what = format!("{case}, {} {}", line[0], line[1]);
            assert_close(nicks.shares(), &numbers(&line[2..]), 1e-9, &what);
        }
    }
}

#[test]
fn the_likelihoods_are_mapdamages() {
    let mut compared = 0;
    for case in CASES {
        for line in recorded(case, "loglik") {
            let model = Model::new(
                data(case, "both"),
                composition(case, &line[0]),
                nick_model(&line[1]),
            )
            .expect("a model");
            let fields = numbers(&line[2..]);
            let [
                theta,
                rho,
                delta_d,
                delta_s,
                lambda,
                lambda_right,
                dispersion,
                theirs,
            ] = fields[..]
            else {
                panic!("not seven parameters and a number: {line:?}");
            };
            let parameters = Parameters {
                theta,
                rho,
                delta_d,
                delta_s,
                lambda,
                lambda_right,
                dispersion,
            };
            let matrix = substitution_matrix(theta, rho, &composition(case, &line[0]));
            let ours = model.log_likelihood_with(&transposed(matrix), &parameters);
            if line[0] == "jukes-cantor" {
                // With equal shares the matrix is its own transpose.
                assert_close(&[model.log_likelihood(&parameters)], &[theirs], 1e-7, "");
            }
            let what = format!("{case}, {}", line.join(" "));
            assert_close(&[ours], &[theirs], 1e-7, &what);
            compared += 1;
        }
    }
    assert_eq!(compared, 192);
}

/// The numbers are the same to the last bit on every platform that runs the
/// tests: these were written on an Apple M3 Max.
#[test]
fn the_likelihood_is_the_same_on_every_platform() {
    let model = Model::new(
        data("simulated", "both"),
        composition("simulated", "hky85"),
        NickModel::Smoothed,
    )
    .expect("a model");
    let bits = [(1.0, 0.5), (2.5, 0.7)].map(|(dispersion, rho)| {
        let parameters = Parameters {
            theta: 0.0053,
            rho,
            delta_d: 0.03,
            delta_s: 0.4,
            lambda: 0.3,
            lambda_right: 0.25,
            dispersion,
        };
        model.log_likelihood(&parameters).to_bits()
    });
    assert_eq!(
        bits,
        [0xc08a_ac8c_a94e_0006, 0xc081_d3cb_7b76_8810],
        "{bits:#x?}"
    );
}
