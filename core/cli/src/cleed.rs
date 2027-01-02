//! The lines of CLEED's `.bul` and `.inp` files which the phase shifts depend on, as CLEED's manual
//! describes them. Other keywords (displacements, damping, angles, search settings) do not change a
//! phase shift and are not read.
//!
//! The files are bytes, and only ASCII is syntax, as in C: white space is that of ASCII. A byte above 127
//! can stand in a comment or in a word which is not read, and it is never changed. An atom name is ASCII.

use crate::{unsupported, Error};

/// One `pb:` or `po:` line.
#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    /// The phase shift name.
    pub name: String,
    /// x, y, z in Å, as printed in the file.
    pub position: [f64; 3],
}

/// What the file of `-b` says.
#[derive(Clone, Debug, PartialEq)]
pub struct Bulk {
    /// a1, a2, a3 in Å. a3 points into the crystal.
    pub a: [[f64; 3]; 3],
    /// `b1 = m11 a1 + m12 a2`, `b2 = m21 a1 + m22 a2`.
    pub superstructure: [[i32; 2]; 2],
    /// `b1:` and `b2:` in Å, if the file gives them.
    pub vectors: Option<[[f64; 2]; 2]>,
    /// The `pb:` lines.
    pub atoms: Vec<Atom>,
    /// `vr:` in eV, never above 0.
    pub vr: f64,
    /// `ei:` in eV, against the vacuum.
    pub start: f64,
    /// `es:` in eV.
    pub step: f64,
    /// The number of energies.
    pub count: u32,
    /// `lm:`.
    pub l_max: u32,
}

/// The keywords which are read.
const KEYWORDS: [&str; 14] = ["a1", "a2", "a3", "m1", "m2", "b1", "b2", "pb", "po", "vr", "ei", "ef", "es", "lm"];

/// The white space of C. No byte above 127 is one, also not the no-break space of Latin-1.
fn blank(byte: &u8) -> bool {
    matches!(byte, b'\t'..=b'\r' | b' ')
}

fn trim(text: &[u8]) -> &[u8] {
    &text[text.iter().position(|b| !blank(b)).unwrap_or(text.len())..]
}

/// What stands before the first colon of a line and what follows it. `None` for a comment.
fn parts(line: &[u8]) -> Option<(&[u8], &[u8])> {
    let line = trim(line);
    let colon = line.iter().position(|b| *b == b':').filter(|_| !line.starts_with(b"#"))?;
    Some((&line[..colon], &line[colon + 1..]))
}

/// The keyword of a line in small letters and what follows its colon.
fn keyword(line: &[u8]) -> Option<(String, &[u8])> {
    let (key, rest) = parts(line)?;
    if key.is_empty() || key.iter().any(blank) || !key.is_ascii() {
        return None;
    }
    Some((String::from_utf8_lossy(key).to_ascii_lowercase(), rest))
}

/// A keyword which is read, with bytes above 127 in or before it, such as a byte order mark. To pass
/// over such a line would leave it out without a word.
fn hidden_keyword(line: &[u8]) -> bool {
    let Some((key, _)) = parts(line).filter(|(key, _)| !key.is_ascii()) else {
        return false;
    };
    let ascii: Vec<u8> = key.iter().copied().filter(u8::is_ascii).collect();
    let mut words = ascii.split(blank).filter(|w| !w.is_empty());
    let word = words.next().filter(|_| words.next().is_none());
    word.is_some_and(|w| KEYWORDS.iter().any(|k| w.eq_ignore_ascii_case(k.as_bytes())))
}

/// Gives each keyword line to `take`. Its error gets the file, the line number and the line.
fn each_line(text: &[u8], file: &str, mut take: impl FnMut(&str, &[u8]) -> Result<(), Error>) -> Result<(), Error> {
    for (n, line) in text.split_inclusive(|b| *b == b'\n').enumerate() {
        let line = line.strip_suffix(b"\n").map_or(line, |l| l.strip_suffix(b"\r").unwrap_or(l));
        let at = |e: Error| {
            let shown = String::from_utf8_lossy(line);
            Error::new(e.code, format!("{file} file, line {}: {} ({shown})", n + 1, e.message))
        };
        if hidden_keyword(line) {
            return Err(at(Error::new(2, "a byte which is not ASCII in or before a keyword")));
        }
        if let Some((key, rest)) = keyword(line) {
            take(&key, rest).map_err(at)?;
        }
    }
    Ok(())
}

/// The words behind a keyword, up to a comment.
fn words(rest: &[u8]) -> impl Iterator<Item = &[u8]> {
    rest.split(blank).filter(|w| !w.is_empty()).take_while(|w| !matches!(w[0], b'#' | b'!' | b';'))
}

fn float(word: &[u8]) -> Option<f64> {
    std::str::from_utf8(word).ok()?.parse().ok()
}

/// Whether a word is a number or an attempt at one, such as `1.d-4`.
fn is_number(word: &[u8]) -> bool {
    float(word).is_some() || word.iter().find(|b| !b"+-.".contains(b)).is_some_and(u8::is_ascii_digit)
}

/// The first `n` numbers behind a keyword. Text behind them is ignored.
fn numbers<const N: usize>(rest: &[u8], key: &str) -> Result<[f64; N], Error> {
    let mut words = words(rest);
    let mut out = [0.0; N];
    for x in &mut out {
        *x = words
            .next()
            .and_then(float)
            .filter(|x: &f64| x.is_finite())
            .ok_or_else(|| Error::new(2, format!("{key}: a number is missing or not complete")))?;
    }
    Ok(out)
}

fn atom(rest: &[u8], key: &str) -> Result<Atom, Error> {
    let rest = trim(rest);
    let end = rest.iter().position(blank).unwrap_or(rest.len());
    let name = &rest[..end];
    if name.is_empty() {
        return Err(Error::new(2, format!("{key}: an atom line without a name")));
    }
    let shown = String::from_utf8_lossy(name);
    if !name.is_ascii() {
        let rule = "a name needs 1 to 24 ASCII letters, digits or _";
        return Err(unsupported(format!("an atom name with a byte which is not ASCII ({shown}), {rule}")));
    }
    if name.contains(&b'*') {
        return Err(unsupported(format!("mixed sites and vacancies ({shown})")));
    }
    Ok(Atom { name: shown.into_owned(), position: numbers(&rest[end..], key)? })
}

/// The lattice lines of one file.
#[derive(Default)]
struct Lattice {
    a: [Option<[f64; 3]>; 3],
    m: [Option<[f64; 2]>; 2],
    b: [Option<[f64; 2]>; 2],
}

impl Lattice {
    /// Takes the line if it is a lattice line.
    fn take(&mut self, key: &str, rest: &[u8]) -> Result<(), Error> {
        match key {
            "a1" | "a2" => {
                let [x, y] = numbers(rest, key)?;
                // z is optional and must be 0. Only the end of the line or a comment leaves it out.
                let z = match words(rest).nth(2) {
                    Some(_) => numbers::<3>(rest, key)?[2],
                    None => 0.0,
                };
                self.a[usize::from(key == "a2")] = Some([x, y, z]);
            }
            "a3" => self.a[2] = Some(numbers(rest, key)?),
            "m1" | "m2" => self.m[usize::from(key == "m2")] = Some(numbers(rest, key)?),
            "b1" | "b2" => self.b[usize::from(key == "b2")] = Some(numbers(rest, key)?),
            _ => {}
        }
        Ok(())
    }

    /// The superstructure matrix. `b1:` and `b2:` come before `m1:` and `m2:`.
    fn superstructure(&self, a1: [f64; 3], a2: [f64; 3]) -> Result<[[i32; 2]; 2], Error> {
        let mut m = [self.m[0].unwrap_or([1.0, 0.0]), self.m[1].unwrap_or([0.0, 1.0])];
        let vectors = match self.b {
            [Some(b1), Some(b2)] => Some([b1, b2]),
            [None, None] => None,
            _ => return Err(unsupported("only one of b1: and b2:")),
        };
        if let Some(b) = vectors {
            let area = a1[0] * a2[1] - a1[1] * a2[0];
            for (row, v) in m.iter_mut().zip(b) {
                // the coefficients of a1 and a2 are "whole numbers (to 0.001)": no length in Å
                let c = [(v[0] * a2[1] - v[1] * a2[0]) / area, (a1[0] * v[1] - a1[1] * v[0]) / area];
                *row = c.map(f64::round);
                if (0..2).any(|i| (c[i] - row[i]).abs() > 0.001) {
                    return Err(unsupported("b1:, b2: are not whole multiples of a1, a2"));
                }
            }
        }
        if m.iter().flatten().any(|x| x.fract() != 0.0 || x.abs() > 1000.0) {
            return Err(unsupported("a superstructure matrix which is not of small whole numbers"));
        }
        Ok(m.map(|row| row.map(|x| x as i32)))
    }
}

/// Reads the file of `-b`.
pub fn read_bulk(text: impl AsRef<[u8]>) -> Result<Bulk, Error> {
    let mut lattice = Lattice::default();
    let (mut atoms, mut vr) = (Vec::new(), 0.0);
    let (mut ei, mut ef, mut es, mut lm) = (None, None, 4.0, None);
    each_line(text.as_ref(), "bulk", |key, rest| {
        lattice.take(key, rest)?;
        match key {
            "pb" => atoms.push(atom(rest, "pb")?),
            "vr" => {
                if trim(rest).get(..8).is_some_and(|w| w.eq_ignore_ascii_case(b"rundgren")) {
                    return Err(unsupported("vr: rundgren, a potential which changes with the energy"));
                }
                // CLEED uses a positive value with a negative sign
                vr = -numbers::<1>(rest, "vr")?[0].abs();
                // the manual: a further number is an error, a word is ignored
                if words(rest).skip(1).any(is_number) {
                    return Err(Error::new(2, "vr: a further number"));
                }
            }
            "ei" => ei = Some(numbers::<1>(rest, "ei")?[0]),
            "ef" => ef = Some(numbers::<1>(rest, "ef")?[0]),
            "es" => es = numbers::<1>(rest, "es")?[0],
            "lm" => lm = Some(numbers::<1>(rest, "lm")?[0]),
            _ => {}
        }
        Ok(())
    })?;
    let [Some(a1), Some(a2), Some(mut a3)] = lattice.a else {
        return Err(unsupported("a bulk file without a1:, a2: and a3:"));
    };
    if a3[2] > 0.0 {
        a3 = a3.map(|x| -x);
    }
    let top = atoms.iter().map(|x| x.position[2]).fold(f64::MIN, f64::max);
    if atoms.iter().any(|x| top - x.position[2] > -a3[2] + 1e-6) {
        return Err(unsupported("a pb: atom deeper than a3 below the highest one (CLEED leaves it out)"));
    }
    let (Some(start), Some(end), Some(l_max)) = (ei, ef, lm) else {
        return Err(unsupported("a bulk file without ei:, ef: and lm:"));
    };
    if !(es > 0.0 && start > 0.0 && end >= start + es && (end - start) / es < 1e4) {
        return Err(unsupported("fewer than two energies, or ei:, ef:, es: out of range"));
    }
    if !(1.0..=1000.0).contains(&l_max) || l_max.fract() != 0.0 {
        return Err(unsupported("lm: which is not a whole number above 0"));
    }
    Ok(Bulk {
        superstructure: lattice.superstructure(a1, a2)?,
        vectors: lattice.b[0].zip(lattice.b[1]).map(|(b1, b2)| [b1, b2]),
        a: [a1, a2, a3],
        atoms,
        vr,
        start,
        step: es,
        // the last energy is ei plus a whole number of steps, not above ef
        count: ((end - start) / es + 1e-6).floor() as u32 + 1,
        l_max: l_max as u32,
    })
}

/// Reads the `po:` lines of the file of `-i`. Its lattice lines are for the search only, the LEED
/// program takes the lattice from the file of `-b`.
pub fn read_overlayer(text: impl AsRef<[u8]>) -> Result<Vec<Atom>, Error> {
    let mut atoms = Vec::new();
    each_line(text.as_ref(), "overlayer", |key, rest| {
        if key == "po" {
            atoms.push(atom(rest, "po")?);
        }
        Ok(())
    })?;
    Ok(atoms)
}

/// The same file in which the names of the `key` lines are `prefix0`, `prefix1`, ... No other byte
/// changes.
pub fn rename(text: &[u8], key: &str, prefix: char) -> Vec<u8> {
    let mut n = 0;
    let mut out = Vec::with_capacity(text.len());
    for line in text.split_inclusive(|b| *b == b'\n') {
        match keyword(line) {
            Some((k, rest)) if k == key => {
                let name = trim(rest);
                let from = line.len() - name.len();
                let to = from + name.iter().position(blank).unwrap_or(name.len());
                out.extend_from_slice(&line[..from]);
                out.extend_from_slice(format!("{prefix}{n}").as_bytes());
                out.extend_from_slice(&line[to..]);
                n += 1;
            }
            _ => out.extend_from_slice(line),
        }
    }
    out
}
