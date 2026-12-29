//! Which shells are filled in free atoms and in their usual ions.

/// Electrons in one shell, for example 3d8 is n = 3, l = 2, 8 electrons.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Shell {
    /// Principal quantum number from 1 to 8. A large value can put the orbital outside the mesh.
    pub n: u32,
    /// Orbital angular momentum index. It must be below n and at most 3 (an f shell).
    pub l: u32,
    /// Electron count from zero to 2(2l + 1). Local models allow fractional counts in
    /// several shells. Hartree-Fock allows a fraction in at most one shell.
    pub electrons: f64,
}

/// Ground states of the free atoms and positive ions, from the NIST Atomic Spectra Database,
/// https://physics.nist.gov/asd (December 2026). First the neutral atoms in the order of the nuclear
/// charge, then the ions, which are our own choice. The negative ions are not from there, they have the
/// closed shells which they have in salts.
const TABLE: &str = "H 1s1|He 1s2|Li [He] 2s1|Be [He] 2s2|B [He] 2s2 2p1|C [He] 2s2 2p2|N [He] 2s2 2p3|\
O [He] 2s2 2p4|F [He] 2s2 2p5|Ne [He] 2s2 2p6|Na [Ne] 3s1|Mg [Ne] 3s2|Al [Ne] 3s2 3p1|Si [Ne] 3s2 3p2|P [Ne] 3s2 3p3|\
S [Ne] 3s2 3p4|Cl [Ne] 3s2 3p5|Ar [Ne] 3s2 3p6|K [Ar] 4s1|Ca [Ar] 4s2|Sc [Ar] 3d1 4s2|Ti [Ar] 3d2 4s2|V [Ar] 3d3 4s2|\
Cr [Ar] 3d5 4s1|Mn [Ar] 3d5 4s2|Fe [Ar] 3d6 4s2|Co [Ar] 3d7 4s2|Ni [Ar] 3d8 4s2|Cu [Ar] 3d10 4s1|Zn [Ar] 3d10 4s2|\
Ga [Zn] 4p1|Ge [Zn] 4p2|As [Zn] 4p3|Se [Zn] 4p4|Br [Zn] 4p5|Kr [Zn] 4p6|Rb [Kr] 5s1|Sr [Kr] 5s2|Y [Kr] 4d1 5s2|\
Zr [Kr] 4d2 5s2|Nb [Kr] 4d4 5s1|Mo [Kr] 4d5 5s1|Tc [Kr] 4d5 5s2|Ru [Kr] 4d7 5s1|Rh [Kr] 4d8 5s1|Pd [Kr] 4d10|\
Ag [Kr] 4d10 5s1|Cd [Kr] 4d10 5s2|In [Cd] 5p1|Sn [Cd] 5p2|Sb [Cd] 5p3|Te [Cd] 5p4|I [Cd] 5p5|Xe [Cd] 5p6|Cs [Xe] 6s1|\
Ba [Xe] 6s2|La [Xe] 5d1 6s2|Ce [Xe] 4f1 5d1 6s2|Pr [Xe] 4f3 6s2|Nd [Xe] 4f4 6s2|Pm [Xe] 4f5 6s2|Sm [Xe] 4f6 6s2|\
Eu [Xe] 4f7 6s2|Gd [Xe] 4f7 5d1 6s2|Tb [Xe] 4f9 6s2|Dy [Xe] 4f10 6s2|Ho [Xe] 4f11 6s2|Er [Xe] 4f12 6s2|\
Tm [Xe] 4f13 6s2|Yb [Xe] 4f14 6s2|Lu [Yb+2] 5d1 6s2|Hf [Yb+2] 5d2 6s2|Ta [Yb+2] 5d3 6s2|W [Yb+2] 5d4 6s2|\
Re [Yb+2] 5d5 6s2|Os [Yb+2] 5d6 6s2|Ir [Yb+2] 5d7 6s2|Pt [Yb+2] 5d9 6s1|Au [Yb+2] 5d10 6s1|Hg [Yb+2] 5d10 6s2|\
Tl [Hg] 6p1|Pb [Hg] 6p2|Bi [Hg] 6p3|Po [Hg] 6p4|At [Hg] 6p5|Rn [Hg] 6p6|Fr [Rn] 7s1|Ra [Rn] 7s2|Ac [Rn] 6d1 7s2|\
Th [Rn] 6d2 7s2|Pa [Rn] 5f2 6d1 7s2|U [Rn] 5f3 6d1 7s2|Np [Rn] 5f4 6d1 7s2|Pu [Rn] 5f6 7s2|Am [Rn] 5f7 7s2|\
Cm [Rn] 5f7 6d1 7s2|Bk [Rn] 5f9 7s2|Cf [Rn] 5f10 7s2|Es [Rn] 5f11 7s2|Fm [Rn] 5f12 7s2|Md [Rn] 5f13 7s2|\
No [Rn] 5f14 7s2|Lr [Rn] 5f14 7s2 7p1|\
Li+1 [He]|Be+2 [He]|Na+1 [Ne]|Mg+2 [Ne]|Al+3 [Ne]|Si+4 [Ne]|K+1 [Ar]|Ca+2 [Ar]|Sc+3 [Ar]|Ti+2 [Ar] 3d2|Ti+3 [Ar] 3d1|\
Ti+4 [Ar]|V+2 [Ar] 3d3|V+3 [Ar] 3d2|V+4 [Ar] 3d1|V+5 [Ar]|Cr+2 [Ar] 3d4|Cr+3 [Ar] 3d3|Cr+6 [Ar]|Mn+2 [Ar] 3d5|\
Mn+3 [Ar] 3d4|Mn+4 [Ar] 3d3|Fe+2 [Ar] 3d6|Fe+3 [Ar] 3d5|Co+2 [Ar] 3d7|Co+3 [Ar] 3d6|Ni+2 [Ar] 3d8|Cu+1 [Ar] 3d10|\
Cu+2 [Ar] 3d9|Zn+2 [Ar] 3d10|Ga+3 [Ar] 3d10|Ge+4 [Ar] 3d10|Rb+1 [Kr]|Sr+2 [Kr]|Y+3 [Kr]|Zr+4 [Kr]|Nb+5 [Kr]|\
Mo+4 [Kr] 4d2|Mo+6 [Kr]|Ru+4 [Kr] 4d4|Rh+3 [Kr] 4d6|Pd+2 [Kr] 4d8|Ag+1 [Pd]|Cd+2 [Pd]|In+3 [Pd]|Sn+2 [Cd]|Sn+4 [Pd]|\
Sb+3 [Cd]|Cs+1 [Xe]|Ba+2 [Xe]|La+3 [Xe]|Ce+3 [Xe] 4f1|Ce+4 [Xe]|Pr+3 [Xe] 4f2|Pr+4 [Xe] 4f1|Nd+3 [Xe] 4f3|\
Pm+3 [Xe] 4f4|Sm+2 [Xe] 4f6|Sm+3 [Xe] 4f5|Eu+2 [Xe] 4f7|Eu+3 [Xe] 4f6|Gd+3 [Xe] 4f7|Tb+3 [Xe] 4f8|Tb+4 [Xe] 4f7|\
Dy+3 [Xe] 4f9|Ho+3 [Xe] 4f10|Er+3 [Xe] 4f11|Tm+3 [Xe] 4f12|Yb+2 [Xe] 4f14|Yb+3 [Xe] 4f13|Lu+3 [Yb+2]|Hf+4 [Yb+2]|\
Ta+5 [Yb+2]|W+4 [Yb+2] 5d2|W+6 [Yb+2]|Re+4 [Yb+2] 5d3|Os+4 [Yb+2] 5d4|Ir+4 [Yb+2] 5d5|Pt+2 [Yb+2] 5d8|\
Pt+4 [Yb+2] 5d6|Au+1 [Yb+2] 5d10|Au+3 [Yb+2] 5d8|Hg+2 [Au+1]|Tl+1 [Hg]|Tl+3 [Au+1]|Pb+2 [Hg]|Pb+4 [Au+1]|Bi+3 [Hg]|\
Th+4 [Rn]|U+4 [Rn] 5f2|U+6 [Rn]|\
H-1 [He]|O-2 [Ne]|F-1 [Ne]|S-2 [Ar]|Cl-1 [Ar]|Se-2 [Kr]|Br-1 [Kr]|Te-2 [Xe]|I-1 [Xe]";

/// Default shells for neutral atoms with 1 to 103 protons and selected ions. Returns None for other inputs.
/// Negative ions use closed shells as in salts. Not every entry describes an isolated ground state.
pub fn configuration(z: u32, charge: i32) -> Option<Vec<Shell>> {
    let neutral = TABLE.split('|').take(103).nth(z.checked_sub(1)? as usize)?;
    if charge == 0 {
        return shells(neutral);
    }
    let name = format!("{}{charge:+} ", neutral.split(' ').next()?);
    shells(TABLE.split('|').find(|entry| entry.starts_with(&name))?)
}

/// Shells of an entry of the table. A name in brackets stands for the shells of another entry.
fn shells(entry: &str) -> Option<Vec<Shell>> {
    let mut list = vec![];
    for word in entry.split(' ').skip(1) {
        if let Some(core) = word.strip_prefix('[') {
            let core = core.trim_end_matches(']');
            list = shells(TABLE.split('|').find(|entry| entry.split(' ').next() == Some(core))?)?;
        } else {
            let l = "spdf".find(&word[1..2])? as u32;
            list.push(Shell { n: word[..1].parse().ok()?, l, electrons: word[2..].parse().ok()? });
        }
    }
    Some(list)
}
