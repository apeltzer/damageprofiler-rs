//! Drawings as pages of a PDF file, written by own code.
//!
//! The file is PDF 1.4 with one page per drawing, each the size of the
//! drawing at one point per pixel. Text is set in Helvetica and
//! Helvetica-Bold, two of the standard fonts every PDF reader has, so no font
//! is embedded; that is also what the PDF files of DamageProfiler 1.1 do. The
//! content streams are not compressed, and the file holds no date, so that
//! it is the same on every platform. Characters outside Latin-1 are written
//! as `?`, as the standard fonts do not have them.

use std::fmt::Write as _;

use super::Colour;
use super::drawing::{Anchor, Drawing, Item, Text, n};

// Advance widths of the printable ASCII characters, from space to tilde, in
// thousandths of the font size, from the Adobe Core 14 font metrics
// (Helvetica.afm and Helvetica-Bold.afm, with the glyphs of WinAnsiEncoding
// at 39 and 96):
// Copyright (c) 1985, 1987, 1989, 1990, 1997 Adobe Systems Incorporated.
// All Rights Reserved. Helvetica is a trademark of Linotype-Hell AG and/or
// its subsidiaries.
const HELVETICA: [u16; 95] = [
    278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556,
    556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667,
    611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667,
    667, 611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500,
    222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584,
];

const HELVETICA_BOLD: [u16; 95] = [
    278, 333, 474, 556, 556, 889, 722, 238, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556,
    556, 556, 556, 556, 556, 556, 556, 333, 333, 584, 584, 584, 611, 975, 722, 722, 722, 722, 667,
    611, 778, 722, 278, 556, 722, 611, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667,
    667, 611, 333, 278, 333, 584, 556, 333, 556, 611, 556, 611, 556, 333, 611, 611, 278, 278, 556,
    278, 889, 611, 611, 611, 611, 389, 556, 333, 611, 556, 778, 556, 556, 500, 389, 280, 389, 584,
];

/// Width of a character not in the tables, such as a letter with an accent.
const OTHER_WIDTH: u16 = 556;

/// The width of a text in Helvetica, in the units of the font size. SVG
/// text in a sans-serif font of the system is about as wide.
pub(crate) fn text_width(text: &str, size: f64, bold: bool) -> f64 {
    let table = if bold { &HELVETICA_BOLD } else { &HELVETICA };
    let thousandths: u32 = text
        .chars()
        .map(|c| match u32::from(c) {
            code @ 32..=126 => u32::from(table[(code - 32) as usize]),
            _ => u32::from(OTHER_WIDTH),
        })
        .sum();
    f64::from(thousandths) * size / 1000.0
}

/// A text as a PDF string in WinAnsiEncoding: printable ASCII as it is,
/// the rest of Latin-1 as octal escapes, anything else as `?`.
fn pdf_string(text: &str) -> String {
    let mut out = String::from("(");
    for c in text.chars() {
        match c {
            '(' | ')' | '\\' => {
                out.push('\\');
                out.push(c);
            }
            ' '..='~' => out.push(c),
            '\u{a0}'..='\u{ff}' => {
                let _ = write!(out, "\\{:03o}", u32::from(c));
            }
            c if c.is_control() => out.push(' '),
            _ => out.push('?'),
        }
    }
    out.push(')');
    out
}

/// A text for the document information: a plain string if it is printable
/// ASCII, otherwise UTF-16 with a byte order mark, as hexadecimal digits.
fn info_string(text: &str) -> String {
    if text.chars().all(|c| (' '..='~').contains(&c)) {
        return pdf_string(text);
    }
    let mut out = String::from("<FEFF");
    for unit in text.encode_utf16() {
        let _ = write!(out, "{unit:04X}");
    }
    out.push('>');
    out
}

/// A channel from 0 to 255 as a number from 0 to 1, with four decimals.
fn channel(value: u8) -> String {
    let tenths_of_thousandths = (u32::from(value) * 10_000 + 127) / 255;
    let text = format!(
        "{}.{:04}",
        tenths_of_thousandths / 10_000,
        tenths_of_thousandths % 10_000
    );
    let text = text.trim_end_matches('0').trim_end_matches('.');
    text.to_owned()
}

fn rgb(colour: Colour) -> String {
    format!(
        "{} {} {}",
        channel(colour.red),
        channel(colour.green),
        channel(colour.blue)
    )
}

/// The content stream of one page: the items, with the vertical axis turned
/// from downwards to upwards.
fn content(drawing: &Drawing) -> String {
    let mut out = String::new();
    for item in &drawing.items {
        item_content(&mut out, item, drawing.height);
    }
    out
}

fn item_content(out: &mut String, item: &Item, height: f64) {
    let up = |y: f64| height - y;
    match item {
        Item::Rect {
            x,
            y,
            width,
            height: tall,
            fill,
        } => {
            let _ = writeln!(
                out,
                "{} rg {} {} {} {} re f",
                rgb(*fill),
                n(*x),
                n(up(y + tall)),
                n(*width),
                n(*tall)
            );
        }
        Item::Line {
            x1,
            y1,
            x2,
            y2,
            stroke,
            width,
            round,
        } => {
            let _ = writeln!(
                out,
                "q {} w {} J {} RG {} {} m {} {} l S Q",
                n(*width),
                u8::from(*round),
                rgb(*stroke),
                n(*x1),
                n(up(*y1)),
                n(*x2),
                n(up(*y2))
            );
        }
        Item::Text(text) => text_content(out, text, height),
        Item::Clip {
            x,
            y,
            width,
            height: tall,
            items,
            ..
        } => {
            let _ = writeln!(
                out,
                "q {} {} {} {} re W n",
                n(*x),
                n(up(y + tall)),
                n(*width),
                n(*tall)
            );
            for item in items {
                item_content(out, item, height);
            }
            out.push_str("Q\n");
        }
        Item::Curve {
            runs,
            stroke,
            width,
            ..
        } => {
            let _ = writeln!(
                out,
                "q 1 J 1 j {} w {} RG {} rg",
                n(*width),
                rgb(*stroke),
                rgb(*stroke)
            );
            for run in runs.iter().filter(|run| run.len() > 1) {
                for (index, (x, y)) in run.iter().enumerate() {
                    let _ = write!(
                        out,
                        "{} {} {} ",
                        n(*x),
                        n(up(*y)),
                        if index == 0 { "m" } else { "l" }
                    );
                }
                out.push_str("S\n");
            }
            for run in runs.iter().filter(|run| run.len() == 1) {
                let (x, y) = run[0];
                circle(out, x, up(y), width + 1.0);
            }
            out.push_str("Q\n");
        }
        Item::Column {
            left,
            right,
            base,
            top,
            radius,
            fill,
            ..
        } => {
            // The quarter circles of the SVG path are quadratic curves; a
            // cubic curve with its control points two thirds of the way to
            // the corner is the same curve.
            let (b, t, r) = (up(*base), up(*top), *radius);
            let k = r * 2.0 / 3.0;
            let _ = writeln!(
                out,
                "{} rg {x0} {b} m {x0} {t0} l {x0} {c0} {cx0} {t} {xr0} {t} c {xr1} {t} l {cx1} {t} {x1} {c0} {x1} {t0} c {x1} {b} l h f",
                rgb(*fill),
                x0 = n(*left),
                x1 = n(*right),
                b = n(b),
                t = n(t),
                t0 = n(t - r),
                c0 = n(t - r + k),
                cx0 = n(left + r - k),
                cx1 = n(right - r + k),
                xr0 = n(left + r),
                xr1 = n(right - r),
            );
        }
    }
}

/// A filled circle as four cubic curves.
fn circle(out: &mut String, x: f64, y: f64, r: f64) {
    // The control points of a quarter circle lie this far along the tangent.
    let k = r * 0.552_284_75;
    let _ = writeln!(
        out,
        "{} {} m {} {} {} {} {} {} c {} {} {} {} {} {} c {} {} {} {} {} {} c {} {} {} {} {} {} c f",
        n(x + r),
        n(y),
        n(x + r),
        n(y + k),
        n(x + k),
        n(y + r),
        n(x),
        n(y + r),
        n(x - k),
        n(y + r),
        n(x - r),
        n(y + k),
        n(x - r),
        n(y),
        n(x - r),
        n(y - k),
        n(x - k),
        n(y - r),
        n(x),
        n(y - r),
        n(x + k),
        n(y - r),
        n(x + r),
        n(y - k),
        n(x + r),
        n(y),
    );
}

fn text_content(out: &mut String, text: &Text, height: f64) {
    let width = text_width(&text.content, text.size, text.bold);
    let shift = match text.anchor {
        Anchor::Start => 0.0,
        Anchor::Middle => width / 2.0,
        Anchor::End => width,
    };
    let y = height - text.y;
    // Turned a quarter to the left, the text runs upwards from its start.
    let matrix = if text.upright {
        format!("0 1 -1 0 {} {}", n(text.x), n(y - shift))
    } else {
        format!("1 0 0 1 {} {}", n(text.x - shift), n(y))
    };
    let _ = writeln!(
        out,
        "BT /{} {} Tf {} rg {matrix} Tm {} Tj ET",
        if text.bold { "F2" } else { "F1" },
        n(text.size),
        rgb(text.fill),
        pdf_string(&text.content),
    );
}

/// A PDF file with one page for each drawing, titled with `title`.
pub fn pdf(title: &str, drawings: &[&Drawing]) -> Vec<u8> {
    // Objects 1 to 5, then a page and its content for each drawing.
    let mut objects: Vec<String> = Vec::new();
    let page_ids: Vec<usize> = (0..drawings.len()).map(|index| 6 + 2 * index).collect();
    objects.push("<< /Type /Catalog /Pages 2 0 R >>".to_owned());
    objects.push(format!(
        "<< /Type /Pages /Kids [{}] /Count {} >>",
        page_ids
            .iter()
            .map(|id| format!("{id} 0 R"))
            .collect::<Vec<_>>()
            .join(" "),
        drawings.len()
    ));
    objects.push(format!(
        "<< /Title {} /Producer (damageprofiler-rs) >>",
        info_string(title)
    ));
    objects.push(
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>"
            .to_owned(),
    );
    objects.push(
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>"
            .to_owned(),
    );
    for (drawing, id) in drawings.iter().zip(&page_ids) {
        objects.push(format!(
            "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {} {}] \
             /Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents {} 0 R >>",
            n(drawing.width),
            n(drawing.height),
            id + 1
        ));
        // The end of line before `endstream` is not part of the stream.
        let stream = content(drawing);
        objects.push(format!(
            "<< /Length {} >>\nstream\n{stream}\nendstream",
            stream.len()
        ));
    }

    let mut out: Vec<u8> = b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n".to_vec();
    let mut offsets = Vec::with_capacity(objects.len());
    for (index, object) in objects.iter().enumerate() {
        offsets.push(out.len());
        out.extend_from_slice(format!("{} 0 obj\n{object}\nendobj\n", index + 1).as_bytes());
    }
    let xref = out.len();
    let mut table = format!("xref\n0 {}\n0000000000 65535 f \n", objects.len() + 1);
    for offset in offsets {
        let _ = writeln!(table, "{offset:010} 00000 n ");
    }
    let _ = write!(
        table,
        "trailer\n<< /Size {} /Root 1 0 R /Info 3 0 R >>\nstartxref\n{xref}\n%%EOF\n",
        objects.len() + 1
    );
    out.extend_from_slice(table.as_bytes());
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digits_are_all_as_wide() {
        assert_eq!(text_width("0123456789", 10.0, false), 55.6);
        assert_eq!(text_width("0.5", 10.0, true), 13.9);
    }

    #[test]
    fn strings_are_escaped_and_latin_1() {
        assert_eq!(pdf_string("a(b)\\c"), "(a\\(b\\)\\\\c)");
        assert_eq!(pdf_string("Gr\u{fc}n \u{2013} x"), "(Gr\\374n ? x)");
        assert_eq!(info_string("plain"), "(plain)");
        assert_eq!(info_string("\u{fc}"), "<FEFF00FC>");
    }

    #[test]
    fn channels_have_four_decimals_at_most() {
        assert_eq!(channel(0), "0");
        assert_eq!(channel(255), "1");
        assert_eq!(channel(128), "0.502");
        assert_eq!(channel(25), "0.098");
    }
}
