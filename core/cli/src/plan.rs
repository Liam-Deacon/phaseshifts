//! `atoms.json`, the plan of `phsh seal` and the request made from them and from CLEED's files.

use phsh_job::{EnergiesV1, RequestV1, SiteV1};
use serde_json::{json, Value};

use crate::cleed::{Atom, Bulk};
use crate::{sha256, unsupported, Error, CORE_VERSION, VERSION};

/// Depth of the bulk below the overlayer in Å, if `atoms.json` has no `depth_A`.
pub const DEPTH_ANGSTROM: f64 = 20.0;

const ELEMENTS: &str = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn \
    Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd \
    Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf \
    Es Fm Md No Lr";

fn get<'a>(value: &'a Value, key: &str) -> Result<&'a Value, Error> {
    value.get(key).ok_or_else(|| unsupported(format!("no \"{key}\"")))
}

fn number(value: &Value, key: &str) -> Result<f64, Error> {
    get(value, key)?.as_f64().ok_or_else(|| unsupported(format!("\"{key}\" is not a number")))
}

fn text<'a>(value: &'a Value, key: &str) -> Result<&'a str, Error> {
    get(value, key)?.as_str().ok_or_else(|| unsupported(format!("\"{key}\" is not a text")))
}

fn only(value: &Value, keys: &[&str]) -> Result<(), Error> {
    let object = value.as_object().ok_or_else(|| unsupported("an entry which is not an object"))?;
    match object.keys().find(|k| !keys.contains(&k.as_str())) {
        // charges and the like must not be left out without a word
        Some(k) => Err(unsupported(format!("\"{k}\" in atoms.json (charges are not supported)"))),
        None => Ok(()),
    }
}

/// The request for the structure of CLEED's files, with element and radius from `atoms.json`.
pub fn request(atoms: &str, bulk: &Bulk, overlayer: &[Atom]) -> Result<(RequestV1, f64), Error> {
    let file: Value = serde_json::from_str(atoms).map_err(|e| Error::new(2, format!("atoms.json: {e}")))?;
    only(&file, &["v", "atoms", "depth_A"])?;
    if number(&file, "v")? != 1.0 {
        return Err(unsupported("atoms.json of another version than 1"));
    }
    let depth = match file.get("depth_A") {
        Some(_) => number(&file, "depth_A")?,
        None => DEPTH_ANGSTROM,
    };
    if !(depth > 0.0 && depth <= 1000.0) {
        return Err(unsupported("depth_A must be above 0 and at most 1000"));
    }
    let table = get(&file, "atoms")?;
    let site = |atom: &Atom| -> Result<SiteV1, Error> {
        let entry = table.get(&atom.name).ok_or_else(|| unsupported(format!("{} is not in atoms.json", atom.name)))?;
        only(entry, &["element", "radius_A"])?;
        let symbol = text(entry, "element")?;
        let z = ELEMENTS.split_whitespace().position(|s| s == symbol);
        Ok(SiteV1 {
            label: atom.name.clone(),
            z: z.ok_or_else(|| unsupported(format!("unknown element {symbol}")))? as u32 + 1,
            position: atom.position,
            radius: number(entry, "radius_A")?,
        })
    };
    let request = RequestV1 {
        a: bulk.a,
        superstructure: bulk.superstructure,
        repeats: ((depth / -bulk.a[2][2] - 1e-9).ceil()).clamp(1.0, 1e6) as u32,
        bulk: bulk.atoms.iter().map(site).collect::<Result<_, _>>()?,
        overlayer: overlayer.iter().map(site).collect::<Result<_, _>>()?,
        energies: EnergiesV1 { start: bulk.start, step: bulk.step, count: bulk.count, vr: bulk.vr },
        l_max: bulk.l_max,
        constant: None,
    };
    Ok((request, depth))
}

/// `b1:` and `b2:` in Å.
pub type Vectors = [[f64; 2]; 2];

/// The first field of the plan which the files of a trial contradict. `given` are the [`vectors`] of
/// the plan, which a trial must have bit for bit. The positions of the overlayer atoms are what a
/// trial may change.
pub fn differs(plan: &RequestV1, given: Option<Vectors>, bulk: &Bulk, overlayer: &[Atom]) -> Option<String> {
    for (i, name) in ["a1", "a2", "a3"].iter().enumerate() {
        if plan.a[i] != bulk.a[i] {
            return Some(name.to_string());
        }
    }
    if plan.superstructure != bulk.superstructure {
        return Some("superstructure".into());
    }
    let bits = |b: Option<Vectors>| b.map(|b| b.map(|v| v.map(f64::to_bits)));
    if bits(given) != bits(bulk.vectors) {
        return Some("b1, b2".into());
    }
    let e = &plan.energies;
    for (same, name) in [
        (e.start == bulk.start, "ei"),
        (e.step == bulk.step, "es"),
        (e.count == bulk.count, "ef (number of energies)"),
        (e.vr == bulk.vr, "vr"),
        (plan.l_max == bulk.l_max, "lm"),
        (plan.bulk.len() == bulk.atoms.len(), "number of pb atoms"),
        (plan.overlayer.len() == overlayer.len(), "number of po atoms"),
    ] {
        if !same {
            return Some(name.into());
        }
    }
    if let Some(i) = (0..plan.bulk.len())
        .find(|&i| plan.bulk[i].label != bulk.atoms[i].name || plan.bulk[i].position != bulk.atoms[i].position)
    {
        return Some(format!("pb atom B{i}"));
    }
    (0..overlayer.len())
        .find(|&i| plan.overlayer[i].label != overlayer[i].name)
        .map(|i| format!("name of po atom O{i}"))
}

fn sites(sites: &[SiteV1]) -> Value {
    sites.iter().map(|s| json!({"label": s.label, "z": s.z, "position": s.position, "radius_A": s.radius})).collect()
}

/// The text of the plan file for a sealed request. `depth` is in Å. `plan_sha256` is the SHA-256 of all
/// other fields as compact JSON, so it also has the depth and the sign of a zero.
pub fn write(r: &RequestV1, depth: f64) -> String {
    write_with(r, depth, None)
}

/// [`write`] for a file of `-b` which gives `b1:` and `b2:` (`given`, in Å). The plan then holds them
/// as `b1_b2_A`.
pub fn write_with(r: &RequestV1, depth: f64, given: Option<Vectors>) -> String {
    let e = &r.energies;
    let constant = r.constant.unwrap_or(f64::NAN);
    let mut plan = json!({
        "format": "phsh-plan-1",
        "program": VERSION,
        "core": CORE_VERSION,
        "depth_A": depth,
        "a": r.a,
        "superstructure": r.superstructure,
        "repeats": r.repeats,
        "bulk": sites(&r.bulk),
        "overlayer": sites(&r.overlayer),
        "energies": {"start_eV": e.start, "step_eV": e.step, "count": e.count, "vr_eV": e.vr},
        "l_max": r.l_max,
        "constant_hartree": constant,
        "constant_hex": format!("{:016x}", constant.to_bits()),
    });
    if let Some(given) = given {
        plan["b1_b2_A"] = json!(given);
    }
    plan["plan_sha256"] = sha256(plan.to_string().as_bytes()).into();
    format!("{plan:#}\n")
}

/// The `b1:` and `b2:` in Å which the plan holds. Call [`read`] first, which checks the whole plan.
pub fn vectors(plan: &str) -> Result<Option<Vectors>, Error> {
    let p: Value = serde_json::from_str(plan).map_err(|e| Error::new(2, format!("plan: {e}")))?;
    let given = p.get("b1_b2_A").map(|b| serde_json::from_value(b.clone()));
    given.transpose().map_err(|_| unsupported("b1, b2 of the plan are not two times two numbers"))
}

/// A whole number of the plan which fits the type `T`, never cut to it.
fn whole<T: TryFrom<i64>>(value: &Value) -> Result<T, Error> {
    let number = value.as_i64().and_then(|n| T::try_from(n).ok());
    number.ok_or_else(|| unsupported("a number of the plan is not whole or out of range"))
}

fn triple(value: &Value) -> Result<[f64; 3], Error> {
    let v: Option<Vec<f64>> = value.as_array().and_then(|a| a.iter().map(Value::as_f64).collect());
    v.and_then(|v| v.try_into().ok()).ok_or_else(|| unsupported("a vector of the plan is not three numbers"))
}

fn read_sites(value: &Value) -> Result<Vec<SiteV1>, Error> {
    let list = value.as_array().ok_or_else(|| unsupported("a list of atoms of the plan is missing"))?;
    list.iter()
        .map(|s| {
            Ok(SiteV1 {
                label: text(s, "label")?.to_string(),
                z: whole(get(s, "z")?)?,
                position: triple(get(s, "position")?)?,
                radius: number(s, "radius_A")?,
            })
        })
        .collect()
}

/// Reads a plan. It is refused if it was made by another version, or if it is not, byte for byte, the
/// text which [`write`] gives for its numbers. So a field which is added, doubled or changed, also a
/// decimal constant which is not the hexadecimal one, is not silently ignored.
///
/// The hash has no key. It finds a plan which was damaged or edited by mistake. It does not protect
/// against a person who changes a plan on purpose and writes a new hash.
pub fn read(plan: &str) -> Result<RequestV1, Error> {
    let p: Value = serde_json::from_str(plan).map_err(|e| Error::new(2, format!("plan: {e}")))?;
    let made_by = (text(&p, "format")?, text(&p, "program")?, text(&p, "core")?);
    if made_by != ("phsh-plan-1", VERSION, CORE_VERSION) {
        return Err(unsupported("a plan of another version, run phsh seal again"));
    }
    let e = get(&p, "energies")?;
    let at = |key: &str, i: usize| get(&p, key).map(|v| &v[i]);
    let m = |i: usize, j: usize| whole::<i32>(&at("superstructure", i)?[j]);
    let hex = u64::from_str_radix(text(&p, "constant_hex")?, 16);
    let request = RequestV1 {
        a: [triple(at("a", 0)?)?, triple(at("a", 1)?)?, triple(at("a", 2)?)?],
        superstructure: [[m(0, 0)?, m(0, 1)?], [m(1, 0)?, m(1, 1)?]],
        repeats: whole(get(&p, "repeats")?)?,
        bulk: read_sites(get(&p, "bulk")?)?,
        overlayer: read_sites(get(&p, "overlayer")?)?,
        energies: EnergiesV1 {
            start: number(e, "start_eV")?,
            step: number(e, "step_eV")?,
            count: whole(get(e, "count")?)?,
            vr: number(e, "vr_eV")?,
        },
        l_max: whole(get(&p, "l_max")?)?,
        constant: Some(f64::from_bits(hex.map_err(|_| unsupported("constant_hex of the plan"))?)),
    };
    if write_with(&request, number(&p, "depth_A")?, vectors(plan)?) != plan {
        return Err(unsupported("the plan was changed after phsh seal or is damaged, run phsh seal again"));
    }
    Ok(request)
}
