//! The lines of CLEED's `.bul` and `.inp` files which the phase shifts depend on, as CLEED's manual
//! describes them. Other keywords (displacements, damping, angles, search settings) do not change a
//! phase shift and are not read.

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

/// The keyword of a line in small letters and what follows its colon. `None` for a comment.
fn keyword(line: &str) -> Option<(String, &str)> {
    let line = line.trim_start();
    if line.starts_with('#') {
        return None;
    }
    let (key, rest) = line.split_once(':')?;
    if key.is_empty() || key.contains(char::is_whitespace) {
        return None;
    }
    Some((key.to_ascii_lowercase(), rest))
}

/// The first `n` numbers behind a keyword. Text behind them is ignored.
fn numbers<const N: usize>(rest: &str, key: &str) -> Result<[f64; N], Error> {
    let mut words = rest.split_whitespace();
    let mut out = [0.0; N];
    for x in &mut out {
        *x = words
            .next()
            .and_then(|w| w.parse().ok())
            .filter(|x: &f64| x.is_finite())
            .ok_or_else(|| Error::new(2, format!("{key}: a number is missing or not complete")))?;
    }
    Ok(out)
}

fn atom(rest: &str, key: &str) -> Result<Atom, Error> {
    let rest = rest.trim_start();
    let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
    let name = &rest[..end];
    if name.is_empty() {
        return Err(Error::new(2, format!("{key}: an atom line without a name")));
    }
    if name.contains('*') {
        return Err(unsupported(format!("mixed sites and vacancies ({name})")));
    }
    Ok(Atom { name: name.to_string(), position: numbers(&rest[end..], key)? })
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
    fn take(&mut self, key: &str, rest: &str) -> Result<(), Error> {
        match key {
            "a1" | "a2" => {
                let [x, y] = numbers(rest, key)?;
                // z is optional and must be 0
                let z = rest.split_whitespace().nth(2).and_then(|w| w.parse().ok());
                self.a[usize::from(key == "a2")] = Some([x, y, z.unwrap_or(0.0)]);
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
                *row = [((v[0] * a2[1] - v[1] * a2[0]) / area).round(), ((a1[0] * v[1] - a1[1] * v[0]) / area).round()];
                if (0..2).any(|i| (row[0] * a1[i] + row[1] * a2[i] - v[i]).abs() > 0.001) {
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
pub fn read_bulk(text: &str) -> Result<Bulk, Error> {
    let mut lattice = Lattice::default();
    let (mut atoms, mut vr) = (Vec::new(), 0.0);
    let (mut ei, mut ef, mut es, mut lm) = (None, None, 4.0, None);
    for (key, rest) in text.lines().filter_map(keyword) {
        lattice.take(&key, rest)?;
        match key.as_str() {
            "pb" => atoms.push(atom(rest, "pb")?),
            "vr" => {
                if rest.trim_start().to_ascii_lowercase().starts_with("rundgren") {
                    return Err(unsupported("vr: rundgren, a potential which changes with the energy"));
                }
                // CLEED uses a positive value with a negative sign
                vr = -numbers::<1>(rest, "vr")?[0].abs();
            }
            "ei" => ei = Some(numbers::<1>(rest, "ei")?[0]),
            "ef" => ef = Some(numbers::<1>(rest, "ef")?[0]),
            "es" => es = numbers::<1>(rest, "es")?[0],
            "lm" => lm = Some(numbers::<1>(rest, "lm")?[0]),
            _ => {}
        }
    }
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
pub fn read_overlayer(text: &str) -> Result<Vec<Atom>, Error> {
    let lines = text.lines().filter_map(keyword);
    lines.filter(|(key, _)| key == "po").map(|(_, rest)| atom(rest, "po")).collect()
}

/// The same file in which the names of the `key` lines are `prefix0`, `prefix1`, ... Nothing else
/// changes.
pub fn rename(text: &str, key: &str, prefix: char) -> String {
    let mut n = 0;
    let mut out = String::with_capacity(text.len());
    for line in text.split_inclusive('\n') {
        match keyword(line) {
            Some((k, rest)) if k == key => {
                let name = rest.trim_start();
                let from = line.len() - name.len();
                let to = from + name.find(char::is_whitespace).unwrap_or(name.len());
                out.push_str(&format!("{}{prefix}{n}{}", &line[..from], &line[to..]));
                n += 1;
            }
            _ => out.push_str(line),
        }
    }
    out
}
