//! The command line of `phsh`, the Rust program. No crate reads the command line.

use std::ffi::OsString;
use std::path::PathBuf;
use std::process::ExitCode;

use phsh_cli::eval::{self, Settings};
use phsh_cli::{check, unsupported, Error, VERSION};

const HELP: &str = "phsh (Rust): phase shifts for each trial structure of a CLEED search
  phsh seal --atoms atoms.json -b p.bul -i p.inp -o plan.json
  phsh [cleed] -b p.bul -i p.par -o p.res    needs PHSH_PLAN, PHASESHIFTS_LEED; PHSH_RECORD is optional
  phsh run plan.json -o NEWDIR [-i p.par]
  phsh check DIR
  phsh --version
For cluster inputs, other programs and other options use phsh.py.";

/// The values of the options `-b`, `-i`, `-o`, `--atoms`, and the other words.
#[derive(Default)]
struct Args {
    options: [Option<PathBuf>; 4],
    words: Vec<OsString>,
    unknown: Option<String>,
}

const OPTIONS: [&str; 4] = ["-b", "-i", "-o", "--atoms"];

fn parse(args: impl Iterator<Item = OsString>) -> Result<Args, Error> {
    let mut args = args.peekable();
    let mut out = Args::default();
    while let Some(word) = args.next() {
        let name = word.to_str().unwrap_or("");
        if !name.starts_with('-') {
            out.words.push(word);
            continue;
        }
        let option = OPTIONS.iter().position(|o| *o == name);
        if option.is_none() && name != "--backend" {
            out.unknown = out.unknown.or_else(|| Some(name.to_string()));
            continue;
        }
        let value = args.next().ok_or_else(|| Error::new(2, format!("{name} needs a value")))?;
        match option {
            Some(i) => out.options[i] = Some(value.into()),
            None if value != "core" => out.unknown = Some(format!("--backend {}", value.to_string_lossy())),
            None => {}
        }
    }
    Ok(out)
}

fn variable(name: &str) -> Option<OsString> {
    std::env::var_os(name).filter(|v| !v.is_empty())
}

fn run(mut words: Vec<OsString>) -> Result<(), Error> {
    if words.first().is_some_and(|w| w == "cleed") {
        words.remove(0);
    }
    let command = words.first().and_then(|w| w.to_str()).unwrap_or("").to_string();
    match command.as_str() {
        "--version" => println!("{VERSION}"),
        "-h" | "--help" => println!("{HELP}"),
        "" if words.is_empty() => return Err(Error::new(2, format!("no command\n{HELP}"))),
        "seal" | "run" | "check" => {
            let mut args = parse(words.into_iter().skip(1))?;
            if let Some(option) = args.unknown {
                return Err(unsupported(format!("option {option}, use phsh.py")));
            }
            let usage = || Error::new(2, format!("wrong arguments\n{HELP}"));
            let [bulk, over, out, atoms] = std::mem::take(&mut args.options);
            match (command.as_str(), args.words.as_slice()) {
                ("seal", []) => {
                    let (Some(bulk), Some(over), Some(out), Some(atoms)) = (bulk, over, out, atoms) else {
                        return Err(usage());
                    };
                    check::seal(&atoms, &bulk, &over, &out)?;
                }
                ("run", [plan]) if bulk.is_none() && atoms.is_none() => {
                    check::run(plan.as_ref(), over.as_deref(), &out.ok_or_else(usage)?)?;
                }
                ("check", [dir]) if (&bulk, &over, &out, &atoms) == (&None, &None, &None, &None) => {
                    check::check(dir.as_ref())?;
                }
                _ => return Err(usage()),
            }
        }
        _ => {
            if !command.starts_with('-') {
                return Err(unsupported(format!("the command {command}, use phsh.py")));
            }
            let args = parse(words.into_iter())?;
            let [bulk, over, out, atoms] = args.options;
            let (Some(bulk), Some(over), Some(out)) = (bulk, over, out) else {
                if let Some(option) = args.unknown {
                    return Err(unsupported(format!("option {option}, use phsh.py")));
                }
                // phsh.py takes a cluster input with -i alone, or writes it from a -b file
                return Err(unsupported("one evaluation needs -b, -i and -o, for other inputs use phsh.py"));
            };
            // first of all, so that no error below leaves an old result behind
            let plan = variable("PHSH_PLAN").map(PathBuf::from);
            let inputs = [Some(bulk.as_path()), Some(over.as_path()), plan.as_deref()];
            eval::remove_old(&out, &inputs.into_iter().flatten().collect::<Vec<_>>())?;
            let extra = args.unknown.or_else(|| atoms.map(|_| "--atoms".to_string()));
            let extra = extra.or_else(|| args.words.first().map(|w| format!("{w:?}")));
            if let Some(option) = extra {
                return Err(unsupported(format!("{option}, use phsh.py")));
            }
            let plan = plan.ok_or_else(|| Error::new(2, "PHSH_PLAN is not set"))?;
            let leed = variable("PHASESHIFTS_LEED").ok_or_else(|| Error::new(127, "PHASESHIFTS_LEED is not set"))?;
            let record = variable("PHSH_RECORD").map(PathBuf::from);
            eval::evaluate(&bulk, &over, &out, &Settings { plan, leed, record })?;
        }
    }
    Ok(())
}

fn main() -> ExitCode {
    match run(std::env::args_os().skip(1).collect()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{}", e.message);
            // only the low byte of a code reaches the caller, and 0 must not
            ExitCode::from(u8::try_from(e.code).ok().filter(|c| *c != 0).unwrap_or(4))
        }
    }
}
