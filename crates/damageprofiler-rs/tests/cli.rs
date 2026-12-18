//! Command-line contract of the scaffold: exit codes and loud failure.

use assert_cmd::Command;
use predicates::prelude::*;

fn bin() -> Command {
    Command::cargo_bin("damageprofiler-rs").expect("binary is built by cargo")
}

#[test]
fn version_exits_zero() {
    bin()
        .arg("--version")
        .assert()
        .success()
        .stdout(predicate::str::starts_with("damageprofiler-rs "));
}

#[test]
fn help_lists_every_planned_command() {
    let assert = bin().arg("--help").assert().success();
    let out = String::from_utf8_lossy(&assert.get_output().stdout).into_owned();
    for command in [
        "profile", "legacy", "report", "fit", "score", "rescale", "trim",
    ] {
        assert!(out.contains(command), "help does not mention `{command}`");
    }
}

#[test]
fn usage_error_exits_one_not_two() {
    // Exit code 2 is reserved for input errors, so clap's default must not leak through.
    bin().arg("--no-such-flag").assert().code(1);
    bin().assert().code(1);
}

#[test]
fn unimplemented_command_fails_loudly() {
    // Each names the original tool that does the job today.
    for (command, original) in [
        ("report", "DamageProfiler 1.1"),
        ("fit", "mapDamage 2.2.3"),
        ("score", "PMDtools 0.60"),
        ("rescale", "mapDamage 2.2.3"),
        ("trim", "bamUtil"),
    ] {
        bin()
            .arg(command)
            .assert()
            .code(3)
            .stderr(predicate::str::contains("not implemented yet"))
            .stderr(predicate::str::contains(original));
    }
}
