//! Reader for the files in tests/reference, used by the tests and the example `dump`.
use std::path::PathBuf;

#[allow(dead_code)] // each user needs only a part
pub struct Case {
    pub charge: f64,
    pub radius: f64,
    pub c: f64,
    pub l_max: usize,
    pub r: Vec<f64>,
    pub v: Vec<f64>,
    pub energies: Vec<f64>,
    /// up and down for each energy and l
    pub expected: Vec<[f64; 2]>,
}

pub fn read(name: &str) -> Case {
    let path: PathBuf = [env!("CARGO_MANIFEST_DIR"), "tests", "reference", &format!("{name}.txt")].iter().collect();
    let text = std::fs::read_to_string(path).unwrap();
    let mut numbers = text.split_whitespace().map(|x| x.parse::<f64>().unwrap());
    let mut take = |n: usize| -> Vec<f64> { (0..n).map(|_| numbers.next().unwrap()).collect() };
    let head = take(6);
    let (n, m, l_max) = (head[3] as usize, head[4] as usize, head[5] as usize);
    let (r, v, energies) = (take(n), take(n), take(m));
    let expected = take(2 * m * (l_max + 1)).chunks(2).map(|x| [x[0], x[1]]).collect();
    Case { charge: head[0], radius: head[1], c: head[2], l_max, r, v, energies, expected }
}
