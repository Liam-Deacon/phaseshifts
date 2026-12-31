//! The tables of `phsh run` against the job called here, and the header of CLEED's manual.

mod common;

use common::{ok, text, Folder, BCC};
use phsh_cli::{plan, tables, CORE_VERSION, VERSION};
use phsh_job::prepare;

/// Energies and phases (for each energy) of a table, after the header "number lmax unit".
fn read(table: &str) -> (usize, Vec<f64>, Vec<f64>) {
    let mut lines = table.lines();
    let head: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
    let (count, l_max): (usize, usize) = (head[0].parse().unwrap(), head[1].parse().unwrap());
    assert_eq!(head[2], "Hartree");
    let (mut energies, mut phases) = (Vec::new(), Vec::new());
    for _ in 0..count {
        energies.push(lines.next().unwrap().parse().unwrap());
        let line = lines.next().unwrap();
        assert!(line.len() <= 255, "CLEED reads 255 characters, the line has {}", line.len());
        phases.extend(line.split_whitespace().map(|w| w.parse::<f64>().unwrap()));
    }
    assert_eq!(lines.next(), None);
    assert_eq!(phases.len(), count * (l_max + 1));
    (l_max, energies, phases)
}

fn compare(folder: &Folder, run: &str, exact: bool) {
    let sealed = plan::read(&folder.read("plan.json")).unwrap();
    let start: Vec<[f64; 3]> = sealed.overlayer.iter().map(|s| s.position).collect();
    let response = prepare(&sealed).unwrap().evaluate(&start).unwrap();
    assert_eq!(tables::names(&response), ["B0", "B1", "O0"]);
    for (site, name) in ["B0", "B1", "O0"].iter().enumerate() {
        let (l_max, energies, phases) = read(&folder.read(&format!("{run}/{name}.phs")));
        assert_eq!(l_max, sealed.l_max as usize);
        let bits = |x: &[f64]| x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&energies), bits(&response.energies));
        let means: Vec<f64> = response.sites[site].phases.iter().map(|p| p.mean).collect();
        if exact {
            assert_eq!(bits(&phases), bits(&means), "{name}");
        } else {
            let worst = phases.iter().zip(&means).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            assert!(worst <= 1e-14, "{name}: {worst}");
        }
    }
}

#[test]
fn read_back() {
    let folder = Folder::new("tables");
    folder.surface(&BCC, 1.6);
    ok(&folder.phsh(&["run", "plan.json", "-o", "run"]));
    compare(&folder, "run", true);
    assert_eq!(folder.names().iter().filter(|n| n.starts_with('.')).count(), 0);
    ok(&folder.phsh(&["check", "run"]));

    // at lm: 12 a line with 17 digits would be longer than CLEED reads
    folder.write("p.bul", &BCC.bulk.replace("lm: 7", "lm: 12"));
    ok(&folder.phsh(&["seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.inp", "-o", "plan.json"]));
    ok(&folder.phsh(&["run", "plan.json", "-o", "run12"]));
    compare(&folder, "run12", false);
    ok(&folder.phsh(&["check", "run12"]));
    assert!(tables::text(&[1.0], &[-1.5; 60]).is_err());
    assert_eq!(tables::text(&[1.0], &[-1.5; 30]).unwrap().lines().count(), 3);

    // positions of another trial
    folder.write("p.par", &BCC.over_at(1.7));
    ok(&folder.phsh(&["run", "plan.json", "-o", "moved", "-i", "p.par"]));
    assert_ne!(folder.read("moved/O0.phs"), folder.read("run12/O0.phs"));
    assert_eq!(folder.read("moved/B0.phs"), folder.read("run12/B0.phs"));

    // check finds one changed digit, and a changed response even with a new hash of the table
    let table = folder.read("run/O0.phs");
    let changed = table.replacen("e0", "e1", 1);
    folder.write("run/O0.phs", &changed);
    assert_eq!(folder.phsh(&["check", "run"]).status.code(), Some(4));
    let record = folder.read("run/record.json");
    let hash = |t: &str| phsh_cli::sha256(t.as_bytes());
    folder.write("run/record.json", &record.replace(&hash(&table), &hash(&changed)));
    let out = folder.phsh(&["check", "run"]);
    assert_eq!(out.status.code(), Some(4), "{}", text(&out.stderr));
    // an existing folder is not written into
    assert_eq!(folder.phsh(&["run", "plan.json", "-o", "run"]).status.code(), Some(5));
}

#[test]
fn version() {
    let folder = Folder::new("version");
    let out = folder.phsh(&["--version"]);
    ok(&out);
    assert_eq!(text(&out.stdout), format!("{VERSION}\n"));
    assert!(VERSION.contains("Rust program") && VERSION.contains(CORE_VERSION));
    let manifest = include_str!("../../Cargo.toml");
    assert!(manifest.contains(&format!("\nversion = \"{CORE_VERSION}\"")));
}
