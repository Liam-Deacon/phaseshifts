//! The direct Rust way of parity.sh: calls phsh-job. All other ways are compared with this one.
//! direct folder case.txt...

use phsh_job::{encode_request, encode_response, prepare, seal, EnergiesV1, FailureV1, RequestV1, ResponseV1, SiteV1};
use std::path::Path;
use std::str::{FromStr, SplitAsciiWhitespace};

fn next<T: FromStr>(words: &mut SplitAsciiWhitespace) -> T {
    words.next().and_then(|word| word.parse().ok()).expect("a word of the case")
}

fn vector(words: &mut SplitAsciiWhitespace) -> [f64; 3] {
    [next(words), next(words), next(words)]
}

fn sites(words: &mut SplitAsciiWhitespace) -> Vec<SiteV1> {
    (0..next::<usize>(words))
        .map(|_| SiteV1 { label: next(words), z: next(words), position: vector(words), radius: next(words) })
        .collect()
}

fn line(name: &str, f: FailureV1) -> String {
    let core = f.core.map_or("-".into(), |core| core.to_string());
    let (ids, forbidden) = (f.ids.join(","), f.forbidden() as u8);
    format!(
        "{name} code={} stage={} ids={ids} core={core} forbidden={forbidden} message={}\n",
        f.code, f.stage, f.message
    )
}

fn warnings(response: &ResponseV1) -> String {
    format!("bulk={} slab={}\n", response.bulk_warnings, response.slab_warnings)
}

fn main() {
    let mut args = std::env::args().skip(1);
    let out = args.next().expect("a folder");
    for file in args {
        let text = std::fs::read_to_string(&file).expect("the case");
        let w = &mut text.split_ascii_whitespace();
        let mut request = RequestV1 {
            a: [vector(w), vector(w), vector(w)],
            superstructure: [[next(w), next(w)], [next(w), next(w)]],
            repeats: next(w),
            bulk: sites(w),
            overlayer: sites(w),
            energies: EnergiesV1 { start: next(w), step: next(w), count: next(w), vr: next(w) },
            l_max: next(w),
            constant: None,
        };
        let atoms = request.overlayer.len();
        let once = next::<String>(w) == "once";
        let positions = |w: &mut SplitAsciiWhitespace| (0..atoms).map(|_| vector(w)).collect::<Vec<_>>();
        let a = positions(w);
        let folder = Path::new(&out).join(Path::new(&file).file_stem().expect("a name"));
        std::fs::create_dir_all(&folder).expect("a folder");
        let write = |name: &str, bytes: &[u8]| std::fs::write(folder.join(name), bytes).expect("a file");

        let sealed = seal(&request).expect("seal");
        write("request.bin", &encode_request(&sealed));
        let job = prepare(&sealed).expect("prepare");
        if once {
            match job.evaluate(&a) {
                Ok(response) => {
                    write("response-A.bin", &encode_response(&response));
                    write("warnings.txt", warnings(&response).as_bytes());
                }
                Err(failure) => write("failures.txt", line("A", failure).as_bytes()),
            }
            continue;
        }

        let [b, overlap] = [(); 2].map(|_| positions(w));
        let mut bad = request.clone();
        (bad.l_max, bad.energies.vr) = (next(w), next(w));
        let trial = |positions| job.evaluate(positions).map(|response| encode_response(&response));
        let first = job.evaluate(&a).expect("A");
        write("response-A.bin", &encode_response(&first));
        write("warnings.txt", warnings(&first).as_bytes());
        write("response-B.bin", &trial(&b).expect("B"));
        let mut failures = line("overlap", trial(&overlap).expect_err("overlap"));
        write("response-A2.bin", &trial(&a).expect("A again"));
        request.constant = sealed.constant.map(|c| f64::from_bits(c.to_bits() ^ 1));
        failures += &line("constant", prepare(&request).expect_err("constant"));
        failures += &line("bad", seal(&bad).expect_err("bad"));
        write("failures.txt", failures.as_bytes());
    }
}
