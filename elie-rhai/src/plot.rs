//! Plots: pictures built by scripts (points, segments, arrows, circles,
//! text), drawn by the web page as SVG.
//!
//! ```text
//! let p = plot("Roots of G2");
//! p.points([[1,0], [0,1]], #{ color: 2, labels: ["α1", "α2"] });
//! p.segment(0, 0, 1, 0);
//! p
//! ```
//!
//! Coordinates are mathematical (y points up, equal units on both axes).
//! Colours are slots `1`..`8` of the page's categorical palette, or any CSS
//! colour given as a string.

use rhai::{Array, Dynamic, Engine, EvalAltResult, Map, Position, FLOAT, INT};

/// Largest number of elements (points, segments, ...) in one plot.
pub const MAX_ELEMENTS: usize = 200_000;

/// A colour: a palette slot (1..8) or a CSS colour.
#[derive(Clone, Debug, PartialEq)]
pub enum Color {
    Default,
    Slot(u8),
    Css(String),
}

/// Drawing options shared by the items.
#[derive(Clone, Debug, PartialEq)]
pub struct Style {
    pub color: Color,
    /// Point radius or text size in pixels; line width for strokes.
    pub size: Option<f64>,
    pub width: Option<f64>,
    pub dashed: bool,
    pub opacity: Option<f64>,
    pub fill: bool,
    /// Name shown in the legend.
    pub name: Option<String>,
}

/// One item of a plot.
#[derive(Clone, Debug, PartialEq)]
pub enum Item {
    /// Points `[x, y]`, with optional labels (drawn) and hovers (tooltips).
    Points { xy: Vec<(f64, f64)>, labels: Vec<Option<String>>, hovers: Vec<Option<String>>, style: Style },
    /// Segments `[x1, y1, x2, y2]`, optionally with arrow heads.
    Segments { s: Vec<[f64; 4]>, arrows: bool, style: Style },
    Circle { x: f64, y: f64, r: f64, style: Style },
    Text { x: f64, y: f64, text: String, style: Style },
}

/// A plot under construction.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Plot {
    pub title: Option<String>,
    pub axes: bool,
    pub items: Vec<Item>,
}

impl Plot {
    fn elements(&self) -> usize {
        self.items
            .iter()
            .map(|i| match i {
                Item::Points { xy, .. } => xy.len(),
                Item::Segments { s, .. } => s.len(),
                _ => 1,
            })
            .sum()
    }

    fn push(&mut self, item: Item) -> Result<(), Box<EvalAltResult>> {
        self.items.push(item);
        if self.elements() > MAX_ELEMENTS {
            self.items.pop();
            return Err(err(format!("A plot can have at most {MAX_ELEMENTS} elements.")));
        }
        Ok(())
    }

    /// A one-line description (the text form of a plot).
    pub fn summary(&self) -> String {
        let (mut p, mut s, mut other) = (0, 0, 0);
        for i in &self.items {
            match i {
                Item::Points { xy, .. } => p += xy.len(),
                Item::Segments { s: v, .. } => s += v.len(),
                _ => other += 1,
            }
        }
        let mut parts = Vec::new();
        if p > 0 {
            parts.push(format!("{p} point{}", if p == 1 { "" } else { "s" }));
        }
        if s > 0 {
            parts.push(format!("{s} segment{}", if s == 1 { "" } else { "s" }));
        }
        if other > 0 {
            parts.push(format!("{other} other item{}", if other == 1 { "" } else { "s" }));
        }
        let what = if parts.is_empty() { "empty".to_string() } else { parts.join(", ") };
        match &self.title {
            Some(t) => format!("Plot \"{t}\": {what}"),
            None => format!("Plot: {what}"),
        }
    }
}

fn err(msg: impl Into<String>) -> Box<EvalAltResult> {
    Box::new(EvalAltResult::ErrorRuntime(Dynamic::from(msg.into()), Position::NONE))
}

/// A number from an integer or a float.
fn num(d: &Dynamic) -> Result<f64, Box<EvalAltResult>> {
    let x = if let Ok(i) = d.as_int() {
        i as f64
    } else if let Ok(f) = d.as_float() {
        f
    } else if let Some(i) = d.read_lock::<elie::Integer>() {
        i.to_i64().map(|v| v as f64).ok_or_else(|| err("Number too large for a plot."))?
    } else {
        return Err(err(format!("Expected a number, got {}.", d.type_name())));
    };
    if x.is_finite() { Ok(x) } else { Err(err("Plot coordinates must be finite numbers.")) }
}

/// `n` numbers from an array.
fn nums(d: &Dynamic, n: usize, what: &str) -> Result<Vec<f64>, Box<EvalAltResult>> {
    let arr = d.read_lock::<Array>().ok_or_else(|| err(format!("Expected {what}.")))?;
    if arr.len() != n {
        return Err(err(format!("Expected {what}.")));
    }
    arr.iter().map(num).collect()
}

fn strings(d: Option<&Dynamic>, n: usize, key: &str) -> Result<Vec<Option<String>>, Box<EvalAltResult>> {
    let Some(d) = d else { return Ok(vec![None; n]) };
    let arr = d.read_lock::<Array>().ok_or_else(|| err(format!("Option {key} must be an array of strings.")))?;
    if arr.len() != n {
        return Err(err(format!("Option {key} has {} entries for {n} points.", arr.len())));
    }
    Ok(arr.iter().map(|x| if x.is_unit() { None } else { Some(x.to_string()) }).collect())
}

const KEYS: &[&str] = &["color", "size", "width", "dashed", "opacity", "fill", "name", "label", "labels", "hover", "hovers"];

fn style(opts: &Map) -> Result<Style, Box<EvalAltResult>> {
    for k in opts.keys() {
        if !KEYS.contains(&k.as_str()) {
            return Err(err(format!("Unknown plot option {k}; options are {}.", KEYS.join(", "))));
        }
    }
    let color = match opts.get("color") {
        None => Color::Default,
        Some(c) if c.is_string() => Color::Css(c.to_string()),
        Some(c) => match c.as_int() {
            Ok(k) if (1..=8).contains(&k) => Color::Slot(k as u8),
            _ => return Err(err("Option color is a palette slot 1..8 or a CSS colour string.")),
        },
    };
    let positive = |k: &str| -> Result<Option<f64>, Box<EvalAltResult>> {
        match opts.get(k) {
            None => Ok(None),
            Some(v) => {
                let x = num(v)?;
                if x < 0.0 { Err(err(format!("Option {k} must not be negative."))) } else { Ok(Some(x)) }
            }
        }
    };
    let flag = |k: &str| opts.get(k).map(|v| v.as_bool().unwrap_or(false)).unwrap_or(false);
    let opacity = positive("opacity")?;
    if opacity.is_some_and(|o| o > 1.0) {
        return Err(err("Option opacity is between 0 and 1."));
    }
    Ok(Style {
        color,
        size: positive("size")?,
        width: positive("width")?,
        dashed: flag("dashed"),
        opacity,
        fill: flag("fill"),
        name: opts.get("name").map(|n| n.to_string()),
    })
}

fn points(p: &mut Plot, list: &Dynamic, opts: &Map) -> Result<(), Box<EvalAltResult>> {
    let arr = list.read_lock::<Array>().ok_or_else(|| err("points expects an array of [x, y]."))?;
    let xy: Vec<(f64, f64)> = arr
        .iter()
        .map(|d| {
            let v = nums(d, 2, "points as [x, y]")?;
            Ok((v[0], v[1]))
        })
        .collect::<Result<_, Box<EvalAltResult>>>()?;
    let n = xy.len();
    let labels = strings(opts.get("labels"), n, "labels")?;
    let hovers = strings(opts.get("hovers"), n, "hovers")?;
    p.push(Item::Points { xy, labels, hovers, style: style(opts)? })
}

fn point(p: &mut Plot, x: &Dynamic, y: &Dynamic, opts: &Map) -> Result<(), Box<EvalAltResult>> {
    let label = opts.get("label").map(|l| l.to_string());
    let hover = opts.get("hover").map(|l| l.to_string());
    p.push(Item::Points { xy: vec![(num(x)?, num(y)?)], labels: vec![label], hovers: vec![hover], style: style(opts)? })
}

fn segments(p: &mut Plot, list: &Dynamic, opts: &Map, arrows: bool) -> Result<(), Box<EvalAltResult>> {
    let arr = list.read_lock::<Array>().ok_or_else(|| err("segments expects an array of [x1, y1, x2, y2]."))?;
    let s = arr
        .iter()
        .map(|d| {
            let v = nums(d, 4, "segments as [x1, y1, x2, y2]")?;
            Ok([v[0], v[1], v[2], v[3]])
        })
        .collect::<Result<_, Box<EvalAltResult>>>()?;
    p.push(Item::Segments { s, arrows, style: style(opts)? })
}

fn segment(p: &mut Plot, c: [&Dynamic; 4], opts: &Map, arrows: bool) -> Result<(), Box<EvalAltResult>> {
    let s = vec![[num(c[0])?, num(c[1])?, num(c[2])?, num(c[3])?]];
    p.push(Item::Segments { s, arrows, style: style(opts)? })
}

/// Register the `Plot` type and its functions.
pub fn register(engine: &mut Engine) {
    engine.register_type_with_name::<Plot>("Plot");
    engine.register_fn("to_string", |p: &mut Plot| p.summary());
    engine.register_fn("to_debug", |p: &mut Plot| p.summary());
    engine.register_fn("plot", Plot::default);
    engine.register_fn("plot", |title: &str| Plot { title: Some(title.to_string()), ..Plot::default() });
    engine.register_fn("title", |p: &mut Plot, t: &str| p.title = Some(t.to_string()));
    engine.register_fn("axes", |p: &mut Plot, on: bool| p.axes = on);
    let empty = Map::new;
    engine.register_fn("points", move |p: &mut Plot, l: Dynamic| points(p, &l, &empty()));
    engine.register_fn("points", |p: &mut Plot, l: Dynamic, o: Map| points(p, &l, &o));
    engine.register_fn("point", move |p: &mut Plot, x: Dynamic, y: Dynamic| point(p, &x, &y, &empty()));
    engine.register_fn("point", |p: &mut Plot, x: Dynamic, y: Dynamic, o: Map| point(p, &x, &y, &o));
    engine.register_fn("segments", move |p: &mut Plot, l: Dynamic| segments(p, &l, &empty(), false));
    engine.register_fn("segments", |p: &mut Plot, l: Dynamic, o: Map| segments(p, &l, &o, false));
    engine.register_fn("arrows", move |p: &mut Plot, l: Dynamic| segments(p, &l, &empty(), true));
    engine.register_fn("arrows", |p: &mut Plot, l: Dynamic, o: Map| segments(p, &l, &o, true));
    engine.register_fn("segment", move |p: &mut Plot, a: Dynamic, b: Dynamic, c: Dynamic, d: Dynamic| segment(p, [&a, &b, &c, &d], &empty(), false));
    engine.register_fn("segment", |p: &mut Plot, a: Dynamic, b: Dynamic, c: Dynamic, d: Dynamic, o: Map| segment(p, [&a, &b, &c, &d], &o, false));
    engine.register_fn("arrow", move |p: &mut Plot, a: Dynamic, b: Dynamic, c: Dynamic, d: Dynamic| segment(p, [&a, &b, &c, &d], &empty(), true));
    engine.register_fn("arrow", |p: &mut Plot, a: Dynamic, b: Dynamic, c: Dynamic, d: Dynamic, o: Map| segment(p, [&a, &b, &c, &d], &o, true));
    let circle = |p: &mut Plot, x: Dynamic, y: Dynamic, r: Dynamic, o: Map| -> Result<(), Box<EvalAltResult>> {
        let (x, y, r) = (num(&x)?, num(&y)?, num(&r)?);
        if r < 0.0 {
            return Err(err("The radius must not be negative."));
        }
        p.push(Item::Circle { x, y, r, style: style(&o)? })
    };
    engine.register_fn("circle", move |p: &mut Plot, x: Dynamic, y: Dynamic, r: Dynamic| circle(p, x, y, r, Map::new()));
    engine.register_fn("circle", circle);
    let text = |p: &mut Plot, x: Dynamic, y: Dynamic, t: Dynamic, o: Map| -> Result<(), Box<EvalAltResult>> {
        p.push(Item::Text { x: num(&x)?, y: num(&y)?, text: t.to_string(), style: style(&o)? })
    };
    engine.register_fn("text", move |p: &mut Plot, x: Dynamic, y: Dynamic, t: Dynamic| text(p, x, y, t, Map::new()));
    engine.register_fn("text", text);
    // Helpers for geometry.
    engine.register_fn("to_float", |x: INT| x as FLOAT);
}

/// Documentation of the plotting functions, for the reference panel:
/// `(name, signature, description)`.
pub const DOCS: &[(&str, &str, &str)] = &[
    ("plot", "plot([title]) -> Plot", "A new, empty plot. Add to it with the methods below; the value of the last expression is drawn."),
    ("points", "p.points(list, [options])", "Points from an array of [x, y]; options labels: [..] (drawn) and hovers: [..] (tooltips)."),
    ("point", "p.point(x, y, [options])", "One point; options label and hover."),
    ("segments", "p.segments(list, [options])", "Segments from an array of [x1, y1, x2, y2] (fast for thousands)."),
    ("segment", "p.segment(x1, y1, x2, y2, [options])", "One segment."),
    ("arrows", "p.arrows(list, [options])", "Arrows from an array of [x1, y1, x2, y2]."),
    ("arrow", "p.arrow(x1, y1, x2, y2, [options])", "One arrow."),
    ("circle", "p.circle(x, y, r, [options])", "A circle of radius r (in plot units); option fill: true."),
    ("text", "p.text(x, y, text, [options])", "Text centred at (x, y)."),
    ("title", "p.title(text)", "Set the title."),
    ("axes", "p.axes(true)", "Draw the x and y axes through the origin."),
    ("options", "#{ color, size, width, dashed, opacity, fill, name }", "color: palette slot 1..8 or a CSS colour; size: point radius or text size (px); width: line width (px); name: legend entry."),
];

#[cfg(test)]
mod tests {
    use super::*;
    use crate::LieEngine;

    fn run(src: &str) -> Result<Plot, String> {
        let mut l = LieEngine::new();
        let r = l.eval(src);
        r.result.map(|d| d.cast::<Plot>())
    }

    #[test]
    fn building_a_plot() {
        let p = run(r#"let p = plot("t"); p.points([[0,0],[1,2.5]], #{color: 2, labels: ["a", ()]});
                       p.segment(0,0,1,1, #{dashed: true}); p.arrow(0,0,0,1); p.circle(0,0,1.5);
                       p.text(1,1,"x", #{size: 14}); p.axes(true); p"#)
        .unwrap();
        assert_eq!(p.title.as_deref(), Some("t"));
        assert!(p.axes);
        assert_eq!(p.items.len(), 5);
        match &p.items[0] {
            Item::Points { xy, labels, style, .. } => {
                assert_eq!(xy, &vec![(0.0, 0.0), (1.0, 2.5)]);
                assert_eq!(labels, &vec![Some("a".to_string()), None]);
                assert_eq!(style.color, Color::Slot(2));
            }
            other => panic!("{other:?}"),
        }
        assert_eq!(p.summary(), "Plot \"t\": 2 points, 2 segments, 2 other items");
    }

    #[test]
    fn errors() {
        assert!(run("let p = plot(); p.points([[0]]); p").unwrap_err().contains("[x, y]"));
        assert!(run("let p = plot(); p.point(0, 0, #{colour: 1}); p").unwrap_err().contains("Unknown plot option"));
        assert!(run("let p = plot(); p.point(0, 0, #{color: 9}); p").unwrap_err().contains("slot 1..8"));
        assert!(run("let p = plot(); p.points([[0,0]], #{labels: [\"a\", \"b\"]}); p").unwrap_err().contains("2 entries"));
        assert!(run("let p = plot(); p.point(1.0/0.0, 0); p").unwrap_err().contains("finite"));
    }
}
