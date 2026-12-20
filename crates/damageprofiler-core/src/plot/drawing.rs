//! What a plot is made of, apart from the file format: rectangles, lines,
//! text, curves and columns at coordinates in pixels from the top left. A
//! [`Drawing`] is written as SVG here and as a page of a PDF file in
//! `pdf.rs`.

use std::fmt::Write as _;

use super::Colour;

/// The fonts of SVG text. The PDF files use Helvetica.
const FONT: &str = "system-ui, -apple-system, 'Segoe UI', sans-serif";

/// A plot, ready to be written as SVG or PDF.
#[derive(Clone, Debug, PartialEq)]
pub struct Drawing {
    pub(crate) width: f64,
    pub(crate) height: f64,
    /// The accessible name, which is also the title of a PDF file.
    pub(crate) title: String,
    /// What the plot shows, for screen readers.
    pub(crate) description: String,
    pub(crate) items: Vec<Item>,
}

/// Where a text is placed relative to its point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Anchor {
    Start,
    Middle,
    End,
}

/// A line of text.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Text {
    pub(crate) x: f64,
    /// The baseline.
    pub(crate) y: f64,
    pub(crate) size: f64,
    pub(crate) bold: bool,
    pub(crate) fill: Colour,
    pub(crate) anchor: Anchor,
    /// Turned a quarter to the left, reading upwards.
    pub(crate) upright: bool,
    pub(crate) content: String,
}

/// One part of a drawing.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Item {
    Rect {
        x: f64,
        y: f64,
        width: f64,
        height: f64,
        fill: Colour,
    },
    Line {
        x1: f64,
        y1: f64,
        x2: f64,
        y2: f64,
        stroke: Colour,
        width: f64,
        round: bool,
    },
    Text(Text),
    /// Items cut off outside a rectangle.
    Clip {
        id: &'static str,
        x: f64,
        y: f64,
        width: f64,
        height: f64,
        items: Vec<Item>,
    },
    /// A line through points, broken into runs where values are missing. A
    /// run of one point is drawn as a dot. The name is shown on hover.
    Curve {
        runs: Vec<Vec<(f64, f64)>>,
        stroke: Colour,
        width: f64,
        name: String,
    },
    /// A column from `base` up to `top` with rounded upper corners.
    Column {
        left: f64,
        right: f64,
        base: f64,
        top: f64,
        radius: f64,
        fill: Colour,
        name: String,
    },
}

impl Item {
    /// The item moved by `dx` to the right and `dy` down.
    fn moved(&self, dx: f64, dy: f64) -> Self {
        match self {
            Self::Rect {
                x,
                y,
                width,
                height,
                fill,
            } => Self::Rect {
                x: x + dx,
                y: y + dy,
                width: *width,
                height: *height,
                fill: *fill,
            },
            Self::Line {
                x1,
                y1,
                x2,
                y2,
                stroke,
                width,
                round,
            } => Self::Line {
                x1: x1 + dx,
                y1: y1 + dy,
                x2: x2 + dx,
                y2: y2 + dy,
                stroke: *stroke,
                width: *width,
                round: *round,
            },
            Self::Text(text) => Self::Text(Text {
                x: text.x + dx,
                y: text.y + dy,
                ..text.clone()
            }),
            Self::Clip {
                id,
                x,
                y,
                width,
                height,
                items,
            } => Self::Clip {
                id,
                x: x + dx,
                y: y + dy,
                width: *width,
                height: *height,
                items: items.iter().map(|item| item.moved(dx, dy)).collect(),
            },
            Self::Curve {
                runs,
                stroke,
                width,
                name,
            } => Self::Curve {
                runs: runs
                    .iter()
                    .map(|run| run.iter().map(|&(x, y)| (x + dx, y + dy)).collect())
                    .collect(),
                stroke: *stroke,
                width: *width,
                name: name.clone(),
            },
            Self::Column {
                left,
                right,
                base,
                top,
                radius,
                fill,
                name,
            } => Self::Column {
                left: left + dx,
                right: right + dx,
                base: base + dy,
                top: top + dy,
                radius: *radius,
                fill: *fill,
                name: name.clone(),
            },
        }
    }
}

impl Drawing {
    /// A page of `width` by `height` that holds `items` and other drawings,
    /// each with its top left corner at the point given with it. For PDF
    /// pages: the ids of clipped parts are not made unique, as SVG would
    /// need them to be.
    pub(crate) fn page(
        width: f64,
        height: f64,
        title: String,
        mut items: Vec<Item>,
        parts: &[(&Self, f64, f64)],
    ) -> Self {
        for (part, x, y) in parts {
            items.extend(part.items.iter().map(|item| item.moved(*x, *y)));
        }
        Self {
            width,
            height,
            description: title.clone(),
            title,
            items,
        }
    }
}

/// Text with the five characters that XML gives a meaning escaped, and
/// control characters as spaces.
pub(crate) fn escape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c if c.is_control() => out.push(' '),
            c => out.push(c),
        }
    }
    out
}

/// A coordinate, with at most two decimals.
pub(crate) fn n(value: f64) -> String {
    let text = format!("{value:.2}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" {
        "0".to_owned()
    } else {
        text.to_owned()
    }
}

impl Drawing {
    /// The drawing as an SVG document.
    pub fn svg(&self) -> String {
        self.svg_with_ids("")
    }

    /// The drawing as an SVG document whose ids start with `prefix`, so
    /// that several drawings can be part of one HTML page.
    pub(crate) fn svg_with_ids(&self, prefix: &str) -> String {
        let mut out = String::new();
        let _ = write!(
            out,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" \
             role=\"img\" aria-labelledby=\"{prefix}title {prefix}description\" font-family=\"{FONT}\">\n\
             <title id=\"{prefix}title\">{t}</title>\n<desc id=\"{prefix}description\">{d}</desc>\n",
            w = n(self.width),
            h = n(self.height),
            t = escape(&self.title),
            d = escape(&self.description),
        );
        for item in &self.items {
            svg_item(&mut out, item, prefix);
        }
        out.push_str("</svg>\n");
        out
    }
}

fn svg_item(out: &mut String, item: &Item, prefix: &str) {
    match item {
        Item::Rect {
            x,
            y,
            width,
            height,
            fill,
        } => {
            let at = if *x == 0.0 && *y == 0.0 {
                String::new()
            } else {
                format!("x=\"{}\" y=\"{}\" ", n(*x), n(*y))
            };
            let _ = writeln!(
                out,
                "<rect {at}width=\"{}\" height=\"{}\" fill=\"{}\"/>",
                n(*width),
                n(*height),
                fill.hex()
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
                "<line x1=\"{}\" x2=\"{}\" y1=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"{}\"{}/>",
                n(*x1),
                n(*x2),
                n(*y1),
                n(*y2),
                stroke.hex(),
                n(*width),
                if *round {
                    " stroke-linecap=\"round\""
                } else {
                    ""
                }
            );
        }
        Item::Text(text) => {
            let _ = write!(
                out,
                "<text x=\"{x}\" y=\"{y}\" font-size=\"{}\"{} fill=\"{}\"",
                n(text.size),
                if text.bold {
                    " font-weight=\"600\""
                } else {
                    ""
                },
                text.fill.hex(),
                x = n(text.x),
                y = n(text.y),
            );
            match text.anchor {
                Anchor::Start => {}
                Anchor::Middle => out.push_str(" text-anchor=\"middle\""),
                Anchor::End => out.push_str(" text-anchor=\"end\""),
            }
            if text.upright {
                let _ = write!(
                    out,
                    " transform=\"rotate(-90 {} {})\"",
                    n(text.x),
                    n(text.y)
                );
            }
            let _ = writeln!(out, ">{}</text>", escape(&text.content));
        }
        Item::Clip {
            id,
            x,
            y,
            width,
            height,
            items,
        } => {
            let _ = writeln!(
                out,
                "<defs><clipPath id=\"{prefix}{id}\"><rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\"/></clipPath></defs>\n\
                 <g clip-path=\"url(#{prefix}{id})\" fill=\"none\" stroke-linejoin=\"round\" stroke-linecap=\"round\">",
                n(*x),
                n(*y),
                n(*width),
                n(*height),
            );
            for item in items {
                svg_item(out, item, prefix);
            }
            out.push_str("</g>\n");
        }
        Item::Curve {
            runs,
            stroke,
            width,
            name,
        } => {
            let mut path = String::new();
            for run in runs.iter().filter(|run| run.len() > 1) {
                for (index, (x, y)) in run.iter().enumerate() {
                    let command = match (index, path.is_empty()) {
                        (0, true) => "M",
                        (0, false) => " M",
                        _ => " L",
                    };
                    let _ = write!(path, "{command}{} {}", n(*x), n(*y));
                }
            }
            let name = escape(name);
            if !path.is_empty() {
                let _ = writeln!(
                    out,
                    "<path d=\"{path}\" stroke=\"{}\" stroke-width=\"{}\"><title>{name}</title></path>",
                    stroke.hex(),
                    n(*width)
                );
            }
            for run in runs.iter().filter(|run| run.len() == 1) {
                let (x, y) = run[0];
                let _ = writeln!(
                    out,
                    "<circle cx=\"{}\" cy=\"{}\" r=\"{}\" fill=\"{}\" stroke=\"none\"><title>{name}</title></circle>",
                    n(x),
                    n(y),
                    n(width + 1.0),
                    stroke.hex()
                );
            }
        }
        Item::Column {
            left,
            right,
            base,
            top,
            radius,
            fill,
            name,
        } => {
            let _ = writeln!(
                out,
                "<path d=\"M{x0} {b} L{x0} {r0} Q{x0} {t} {r1} {t} L{r2} {t} Q{x1} {t} {x1} {r0} L{x1} {b} Z\" \
                 fill=\"{}\"><title>{}</title></path>",
                fill.hex(),
                escape(name),
                x0 = n(*left),
                x1 = n(*right),
                b = n(*base),
                t = n(*top),
                r0 = n(top + radius),
                r1 = n(left + radius),
                r2 = n(right - radius),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coordinates_have_two_decimals_at_most() {
        assert_eq!(n(1.0), "1");
        assert_eq!(n(1.5), "1.5");
        assert_eq!(n(1.256), "1.26");
        assert_eq!(n(-0.001), "0");
    }

    #[test]
    fn a_page_moves_every_part_of_its_drawings() {
        let black = Colour::rgb(0, 0, 0);
        let text = |x: f64, y: f64| Text {
            x,
            y,
            size: 10.0,
            bold: false,
            fill: black,
            anchor: Anchor::Start,
            upright: true,
            content: "a".to_owned(),
        };
        // Each kind of item at (x, y), with what does not move kept.
        let items = |x: f64, y: f64| {
            vec![
                Item::Rect {
                    x,
                    y,
                    width: 3.0,
                    height: 4.0,
                    fill: black,
                },
                Item::Line {
                    x1: x,
                    y1: y,
                    x2: x + 1.0,
                    y2: y + 2.0,
                    stroke: black,
                    width: 2.0,
                    round: true,
                },
                Item::Text(text(x, y)),
                Item::Clip {
                    id: "area",
                    x,
                    y,
                    width: 5.0,
                    height: 6.0,
                    items: vec![
                        Item::Curve {
                            runs: vec![vec![(x, y), (x + 1.0, y + 2.0)], vec![(x, y)]],
                            stroke: black,
                            width: 2.0,
                            name: "curve".to_owned(),
                        },
                        Item::Column {
                            left: x,
                            right: x + 1.0,
                            base: y + 2.0,
                            top: y,
                            radius: 4.0,
                            fill: black,
                            name: "column".to_owned(),
                        },
                    ],
                },
            ]
        };
        let plot = Drawing {
            width: 20.0,
            height: 10.0,
            title: "plot".to_owned(),
            description: "a plot".to_owned(),
            items: items(1.0, 2.0),
        };
        let page = Drawing::page(
            100.0,
            50.0,
            "page".to_owned(),
            vec![Item::Text(text(7.0, 8.0))],
            &[(&plot, 0.0, 0.0), (&plot, 40.0, 30.0)],
        );
        assert_eq!((page.width, page.height), (100.0, 50.0));
        assert_eq!(page.title, "page");
        assert_eq!(page.description, "page");
        let mut expected = vec![Item::Text(text(7.0, 8.0))];
        expected.extend(items(1.0, 2.0));
        expected.extend(items(41.0, 32.0));
        assert_eq!(page.items, expected);
    }

    #[test]
    fn text_is_escaped() {
        assert_eq!(
            escape("a<b & 'c'\t\"d\""),
            "a&lt;b &amp; &apos;c&apos; &quot;d&quot;"
        );
    }
}
