//! The command line of `phsh`, the Rust program. No crate reads the command line.

use std::ffi::OsString;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use phsh_cli::eval::{self, Settings};
use phsh_cli::{check, record, unsupported, Error, VERSION};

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
    /// An option at the end of the line has no value.
    no_value: Option<Error>,
    /// Why it is not clear which file `-o` names.
    unclear: Option<String>,
    /// Every value of `-b`, `-i` and `--atoms`, also one which a later value replaces. Never removed.
    inputs: Vec<PathBuf>,
}

const OPTIONS: [&str; 4] = ["-b", "-i", "-o", "--atoms"];

/// Reads the whole line, also when it is wrong.
fn parse(mut args: impl Iterator<Item = OsString>) -> Args {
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
        let Some(value) = args.next() else {
            out.no_value = Some(Error::new(2, format!("{name} needs a value")));
            break;
        };
        if value == "-o" {
            out.unclear = Some(format!("-o stands where the value of {name} belongs"));
        }
        if name == "-o" {
            if value.to_string_lossy().starts_with('-') {
                out.unclear = Some("the value of -o begins with -".into());
            } else if out.options[2].as_ref().is_some_and(|old| old.as_os_str() != value) {
                out.unclear = Some("two different values of -o".into());
            }
        } else if option.is_some() {
            out.inputs.push(value.clone().into());
        }
        match option {
            Some(i) => out.options[i] = Some(value.into()),
            None if value != "core" => out.unknown = Some(format!("--backend {}", value.to_string_lossy())),
            None => {}
        }
    }
    out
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
            let mut args = parse(words.into_iter().skip(1));
            if let Some(error) = args.no_value {
                return Err(error);
            }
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
        _ => evaluation(&command, parse(words.into_iter()))?,
    }
    Ok(())
}

/// Added to each error which leaves all files as they were. Nothing shows that a file at `-o` is ours.
const NOT_CURRENT: &str =
    "phsh: NOT CURRENT: this call failed and removed nothing. A file at -o is not its result, do not use it";

/// `phsh -b F -i F -o F`.
fn evaluation(command: &str, args: Args) -> Result<(), Error> {
    let plan = variable("PHSH_PLAN").map(PathBuf::from);
    let record = variable("PHSH_RECORD").map(PathBuf::from);
    let leed = variable("PHASESHIFTS_LEED");
    let others = [plan.clone(), leed.clone().map(PathBuf::from)];
    let claimed = claim_result(command, args, record.as_deref(), others);
    let (bulk, over, out, claim) = claimed.map_err(|mut e| {
        e.message = format!("{}\n{NOT_CURRENT}", e.message);
        e
    })?;
    // the old result is gone: no error below leaves one behind
    let plan = plan.ok_or_else(|| Error::new(2, "PHSH_PLAN is not set"))?;
    let leed = leed.ok_or_else(|| Error::new(127, "PHASESHIFTS_LEED is not set"))?;
    eval::evaluate(&bulk, &over, &out, &Settings { plan, leed, record }, &claim)
}

/// The files of `-b`, `-i` and `-o`, the last one claimed and its old result removed.
type Claimed = (PathBuf, PathBuf, PathBuf, eval::Claim);

/// Everything up to the removal of the old result. After an error all files are as they were.
fn claim_result(
    command: &str,
    args: Args,
    record: Option<&Path>,
    others: [Option<PathBuf>; 2],
) -> Result<Claimed, Error> {
    if !command.starts_with('-') {
        return Err(unsupported(format!("the command {command}, use phsh.py")));
    }
    if let Some(why) = args.unclear {
        return Err(Error::new(2, format!("{why}, so it is not clear which file is the result")));
    }
    if let Some(error) = args.no_value {
        return Err(error);
    }
    let [bulk, over, out, atoms] = args.options;
    let complete = bulk.is_some() && over.is_some() && out.is_some();
    let unknown = args.unknown.map(|o| if complete { o } else { format!("option {o}") });
    let extra = unknown.or_else(|| atoms.filter(|_| complete).map(|_| "--atoms".to_string()));
    let extra = extra.or_else(|| args.words.first().filter(|_| complete).map(|w| format!("{w:?}")));
    if let Some(extra) = extra {
        return Err(unsupported(format!("{extra}, use phsh.py")));
    }
    let (Some(bulk), Some(over), Some(out)) = (bulk, over, out) else {
        // phsh.py takes a cluster input with -i alone, or writes it from a -b file
        return Err(unsupported("one evaluation needs -b, -i and -o, for other inputs use phsh.py"));
    };
    // first the claim: without it the old result can belong to another run. It is held to the end
    let claim = eval::Claim::new(&out)?;
    // the old result can be the record under another name: then nothing is touched
    if record.is_some_and(|r| record::same_file(r, &out)) {
        return Err(record::alias());
    }
    let inputs = args.inputs.iter().chain(others.iter().flatten()).map(PathBuf::as_path);
    eval::remove_old(&out, &inputs.collect::<Vec<_>>())?;
    Ok((bulk, over, out, claim))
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
