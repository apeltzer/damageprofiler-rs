//! How the summary file of `profile` is laid out.
//!
//! An object has one key on a line, indented by two spaces for each level.
//! An array of plain values (numbers, strings, `true`, `false`, `null`) is
//! written on one line, so that a curve over the positions of a window takes
//! one line and not one for every position. So is an object in an array whose
//! values are plain values or such arrays: one entry of a list, such as a row
//! of the substitution counts. Everything else is spread over lines like an
//! object.
//!
//! Numbers and strings are written by `serde_json`, so the content is the
//! same as with its own layouts; only the white space differs.

use serde_json::Value;

const fn is_plain(value: &Value) -> bool {
    !matches!(value, Value::Array(_) | Value::Object(_))
}

fn is_plain_array(value: &Value) -> bool {
    matches!(value, Value::Array(items) if items.iter().all(is_plain))
}

/// Whether `value` is written on one line, in an array or elsewhere.
fn on_one_line(value: &Value, in_array: bool) -> bool {
    match value {
        Value::Array(items) => items.iter().all(is_plain),
        Value::Object(map) => {
            map.is_empty()
                || (in_array
                    && map
                        .values()
                        .all(|item| is_plain(item) || is_plain_array(item)))
        }
        _ => true,
    }
}

fn indent(out: &mut String, spaces: usize) {
    out.extend(std::iter::repeat_n(' ', spaces));
}

/// `value` on one line, with a space after each comma and colon.
fn one_line(out: &mut String, value: &Value) {
    match value {
        Value::Array(items) => {
            out.push('[');
            for (index, item) in items.iter().enumerate() {
                if index > 0 {
                    out.push_str(", ");
                }
                one_line(out, item);
            }
            out.push(']');
        }
        Value::Object(map) => {
            out.push('{');
            for (index, (key, item)) in map.iter().enumerate() {
                if index > 0 {
                    out.push_str(", ");
                }
                plain(out, &Value::String(key.clone()));
                out.push_str(": ");
                one_line(out, item);
            }
            out.push('}');
        }
        _ => plain(out, value),
    }
}

fn plain(out: &mut String, value: &Value) {
    out.push_str(&serde_json::to_string(value).expect("a plain value can be written"));
}

fn spread(out: &mut String, value: &Value, level: usize, in_array: bool) {
    if on_one_line(value, in_array) {
        one_line(out, value);
        return;
    }
    let (open, close) = if value.is_array() {
        ('[', ']')
    } else {
        ('{', '}')
    };
    out.push(open);
    let mut first = true;
    let mut next = |out: &mut String| {
        out.push_str(if first { "\n" } else { ",\n" });
        first = false;
        indent(out, level + 2);
    };
    match value {
        Value::Array(items) => {
            for item in items {
                next(out);
                spread(out, item, level + 2, true);
            }
        }
        Value::Object(map) => {
            for (key, item) in map {
                next(out);
                plain(out, &Value::String(key.clone()));
                out.push_str(": ");
                spread(out, item, level + 2, false);
            }
        }
        _ => unreachable!("plain values are on one line"),
    }
    out.push('\n');
    indent(out, level);
    out.push(close);
}

/// Appends `value` to `out`. Its first line starts where `out` ends; the
/// lines after it are indented as for a value `level` spaces deep. `in_array`
/// says whether `value` is an element of an array.
pub(crate) fn write(out: &mut String, value: &Value, level: usize, in_array: bool) {
    spread(out, value, level, in_array);
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    fn text(value: &Value) -> String {
        let mut out = String::new();
        write(&mut out, value, 0, false);
        out
    }

    #[test]
    fn objects_have_a_key_on_a_line_and_plain_arrays_one_line() {
        let value = json!({
            "name": "all",
            "empty": [],
            "nothing": {},
            "curve": [0.5, null, 1.0],
            "inner": {"a": 1, "b": [1, 2]},
        });
        assert_eq!(
            text(&value),
            "{\n  \"name\": \"all\",\n  \"empty\": [],\n  \"nothing\": {},\n  \
             \"curve\": [0.5, null, 1.0],\n  \"inner\": {\n    \"a\": 1,\n    \"b\": [1, 2]\n  }\n}"
        );
    }

    #[test]
    fn flat_entries_of_a_list_are_one_line_each() {
        let value = json!({
            "rows": [{"end": "5p", "counts": [1, 0]}, {"end": "3p", "counts": []}],
            "pairs": [[30, 2], [31, 1]],
            "deep": [{"inner": {"a": 1}}],
        });
        assert_eq!(
            text(&value),
            "{\n  \"rows\": [\n    {\"end\": \"5p\", \"counts\": [1, 0]},\n    \
             {\"end\": \"3p\", \"counts\": []}\n  ],\n  \"pairs\": [\n    [30, 2],\n    \
             [31, 1]\n  ],\n  \"deep\": [\n    {\n      \"inner\": {\n        \"a\": 1\n      \
             }\n    }\n  ]\n}"
        );
    }

    #[test]
    fn the_content_is_that_of_serde_json() {
        let value = json!({
            "text": "a \"quoted\"\tname; %",
            "numbers": [0.1, 1e-7, 49.0, 12345678901234567u64, -3],
            "rows": [{"key with \"quotes\"": [true, false, null]}],
            "deep": {"deeper": {"deepest": [[1], [2, 3]]}},
        });
        let written = text(&value);
        let read: Value = serde_json::from_str(&written).unwrap();
        assert_eq!(read, value);
        // The same tokens as serde_json's own layout, only other white space.
        let tokens = |text: &str| {
            let mut out = String::new();
            let mut in_string = false;
            let mut escaped = false;
            for c in text.chars() {
                if in_string {
                    out.push(c);
                    if escaped {
                        escaped = false;
                    } else if c == '\\' {
                        escaped = true;
                    } else if c == '"' {
                        in_string = false;
                    }
                } else if c == '"' {
                    in_string = true;
                    out.push(c);
                } else if !c.is_whitespace() {
                    out.push(c);
                }
            }
            out
        };
        assert_eq!(
            tokens(&written),
            tokens(&serde_json::to_string_pretty(&value).unwrap())
        );
    }

    #[test]
    fn a_value_deeper_down_is_indented_from_its_level() {
        let mut out = String::from("    ");
        write(&mut out, &json!({"a": [{"b": {"c": 1}}]}), 4, true);
        assert_eq!(
            out,
            "    {\n      \"a\": [\n        {\n          \"b\": {\n            \"c\": 1\n          \
             }\n        }\n      ]\n    }"
        );
    }
}
