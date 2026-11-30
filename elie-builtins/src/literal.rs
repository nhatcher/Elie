//! A reader for LiE values as LiE prints them: integers, vectors
//! (`[1,2]`), matrices (`[[1,0],[0,1]]`, `null(0,3)`), polynomials
//! (`2X[1,0] -X[0,1]`) and groups (`A2B3T1`), plus calls whose arguments are
//! such literals (`dim([1,0],A2)`).
//!
//! This is not the LiE language parser: it reads literal values only. It is
//! used by the golden tests and can read values pasted from LiE sessions.

use crate::value::Value;
use elie::{Entry, Integer, Matrix, Poly};

struct Reader<'a> {
    s: &'a [u8],
    pos: usize,
}

impl<'a> Reader<'a> {
    fn ws(&mut self) {
        while self.pos < self.s.len() && (self.s[self.pos] as char).is_whitespace() {
            self.pos += 1;
        }
    }
    fn peek(&mut self) -> Option<u8> {
        self.ws();
        self.s.get(self.pos).copied()
    }
    fn eat(&mut self, c: u8) -> bool {
        if self.peek() == Some(c) {
            self.pos += 1;
            true
        } else {
            false
        }
    }
    fn expect(&mut self, c: u8) -> Result<(), String> {
        if self.eat(c) { Ok(()) } else { Err(format!("expected '{}' at {}", c as char, self.pos)) }
    }
    fn integer(&mut self) -> Result<Integer, String> {
        self.ws();
        let start = self.pos;
        if matches!(self.s.get(self.pos), Some(b'-') | Some(b'+')) {
            self.pos += 1;
            self.ws();
        }
        let dstart = self.pos;
        while self.pos < self.s.len() && self.s[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        if dstart == self.pos {
            return Err(format!("expected integer at {start}"));
        }
        let txt: String = std::str::from_utf8(&self.s[start..self.pos]).unwrap().chars().filter(|c| !c.is_whitespace()).collect();
        txt.parse::<Integer>().map_err(|e| e.to_string())
    }
    fn vector(&mut self) -> Result<Vec<Entry>, String> {
        self.expect(b'[')?;
        let mut v = Vec::new();
        if self.eat(b']') {
            return Ok(v);
        }
        loop {
            v.push(self.integer()?.to_i64().ok_or("entry too big")?);
            if self.eat(b']') {
                return Ok(v);
            }
            self.expect(b',')?;
        }
    }
    fn value(&mut self) -> Result<Value, String> {
        match self.peek() {
            Some(b'[') => {
                let save = self.pos;
                self.pos += 1;
                if self.peek() == Some(b'[') {
                    let mut rows = Vec::new();
                    loop {
                        rows.push(self.vector()?);
                        if self.eat(b']') {
                            break;
                        }
                        self.expect(b',')?;
                    }
                    Matrix::from_rows(&rows).map(Value::Mat).map_err(|e| e.to_string())
                } else {
                    self.pos = save;
                    Ok(Value::Vec(self.vector()?))
                }
            }
            Some(b'n') if self.s[self.pos..].starts_with(b"null(") => {
                self.pos += 5;
                let r = self.integer()?.to_i64().unwrap() as usize;
                self.expect(b',')?;
                let c = self.integer()?.to_i64().unwrap() as usize;
                self.expect(b')')?;
                Ok(Value::Mat(Matrix::zero(r, c)))
            }
            Some(c) if c.is_ascii_uppercase() && c != b'X' => {
                let start = self.pos;
                while self.pos < self.s.len() && self.s[self.pos].is_ascii_alphanumeric() {
                    self.pos += 1;
                }
                let name = String::from_utf8(self.s[start..self.pos].to_vec()).unwrap();
                name.parse().map(Value::Grp).map_err(|e: elie::LieError| e.to_string())
            }
            _ => {
                // Integer, or polynomial: a sum of terms [c]X[...]
                let mut terms: Vec<(Vec<Entry>, Integer)> = Vec::new();
                let mut first = true;
                loop {
                    let save = self.pos;
                    let c = match self.peek() {
                        Some(b'X') => Integer::ONE,
                        Some(b'+') | Some(b'-') if !first => {
                            let neg = self.s[self.pos] == b'-';
                            self.pos += 1;
                            let c = if self.peek() == Some(b'X') { Integer::ONE } else { self.integer()? };
                            if neg { -c } else { c }
                        }
                        None if !first => break,
                        _ if !first => {
                            self.pos = save;
                            break;
                        }
                        _ => self.integer()?,
                    };
                    if self.eat(b'X') {
                        let e = self.vector()?;
                        terms.push((e, c));
                    } else if first {
                        return Ok(Value::Int(c));
                    } else {
                        return Err("bad polynomial".into());
                    }
                    first = false;
                }
                let n = terms[0].0.len();
                Poly::from_terms(n, terms).map(Value::Pol).map_err(|e| e.to_string())
            }
        }
    }
}

/// Parse a single printed LiE value.
pub fn parse_value(s: &str) -> Result<Value, String> {
    let mut r = Reader { s: s.as_bytes(), pos: 0 };
    let v = r.value()?;
    if r.peek().is_some() {
        return Err(format!("trailing input at {} in {s:?}", r.pos));
    }
    Ok(v)
}

/// Parse a call `name(arg1,arg2,...)` whose arguments are literal values.
pub fn parse_call(s: &str) -> Result<(String, Vec<Value>), String> {
    let s = s.trim();
    let open = s.find('(').ok_or("no '('")?;
    let name = s[..open].trim().to_string();
    let mut r = Reader { s: s.as_bytes(), pos: open + 1 };
    let mut args = Vec::new();
    if !r.eat(b')') {
        loop {
            args.push(r.value()?);
            if r.eat(b')') {
                break;
            }
            r.expect(b',')?;
        }
    }
    Ok((name, args))
}

