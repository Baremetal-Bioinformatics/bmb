#!/usr/bin/env python3
"""Trace the Rust dupRadar fit without instrumenting the production binary.

Run with the pinned cargo on PATH (under the repository's lock on macOS).
The R side is scripts/rnaseq_dupradar_probe.R, run in the golden image.
"""

import argparse
import csv
from pathlib import Path
import re
import struct
import subprocess
import tempfile


MAIN = r'''
fn dump(iter: usize, stage: &str, values: impl IntoIterator<Item = f64>) {
    for (index, value) in values.into_iter().enumerate() {
        println!("{iter}\t{stage}\t{}\t{:016x}", index + 1, value.to_bits());
    }
}

fn main() {
    let path = std::env::args_os().nth(1).expect("dupMatrix file");
    let input = std::fs::read_to_string(path).unwrap();
    let mut rows = input.lines().map(|line| line.split('\t').collect::<Vec<_>>());
    let header = rows.next().unwrap();
    let column = |name| header.iter().position(|&column| column == name).unwrap();
    let number = |row: &[&str], name| row[column(name)].parse::<f64>().unwrap();
    let mut rpk = Vec::new();
    let mut ys = Vec::new();
    for row in rows {
        let count = number(&row, "allCounts");
        if count > 0.0 {
            rpk.push(count * (1000.0 / number(&row, "geneLength")));
            ys.push(number(&row, "dupsPerId") / count);
        }
    }
    println!("iteration\tstage\trow\thex");
    let xs: Vec<_> = rpk.iter().copied().map(log10_rpk).collect();
    dump(0, "rpk", rpk);
    dump(0, "log10", xs.iter().copied());
    dump(0, "response", ys.iter().copied());
    let (b0, b1) = fit_binomial_logit_glm(&xs, &ys);
    dump(0, "exp_coef", [libm::exp(b0), libm::exp(b1)]);
}
'''


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"trace location changed: {old!r}")
    return source.replace(old, new, 1)


def trace(matrix, system_math):
    repo = Path(__file__).resolve().parents[1]
    qc = repo / "crates/nomics-rnaseq-qc/src"
    source = (qc / "dupradar.rs").read_text().split("fn log10_rpk(", 1)[1]
    source = "fn log10_rpk(" + source.split("// Output structs & writers", 1)[0]
    source = replace_once(source, "for _ in 0..25 {", "for iter in 1..=25 {\n"
                          '        dump(iter, "eta", eta.iter().copied());\n'
                          '        dump(iter, "mu", mus.iter().copied());\n'
                          '        let (mut zs, mut ws) = (Vec::new(), Vec::new());')
    source = replace_once(source, "a0.push(w);", "zs.push(z);\n            ws.push(w);\n            a0.push(w);")
    qr = "(beta0, beta1) = qr_solve_2(&mut a0, &mut a1, &mut rhs);"
    source = replace_once(source, qr, 'dump(iter, "z", zs);\n        dump(iter, "w", ws);\n        '
                          + qr + '\n        dump(iter, "coef", [beta0, beta1]);')
    main = MAIN
    if system_math:
        _, rest = source.split("\nfn y_log_y", 1)
        source = "fn log10_rpk(x: f64) -> f64 { x.log10() }\n\nfn y_log_y" + rest
        source = source.replace("libm::log(", "f64::ln(").replace("libm::exp(", "f64::exp(")
        main = main.replace("libm::exp(b0), libm::exp(b1)", "b0.exp(), b1.exp()")
    lock = (repo / "Cargo.lock").read_text()
    version = re.search(r'name = "libm"\nversion = "([^\"]+)"', lock)[1]
    with tempfile.TemporaryDirectory(prefix="nomics-dupradar-probe-") as temp:
        temp = Path(temp)
        (temp / "src").mkdir()
        (temp / "src/r_fmt.rs").write_text((qc / "r_fmt.rs").read_text())
        (temp / "src/main.rs").write_text("#[allow(dead_code)]\nmod r_fmt;\n" + source + main)
        (temp / "Cargo.toml").write_text(
            '[package]\nname = "dupradar-probe"\nversion = "0.0.0"\nedition = "2024"\n'
            f'[dependencies]\nlibm = {{ version = "={version}", default-features = false }}\n'
            '[profile.release]\nstrip = "none"\n'
        )
        subprocess.run(["cargo", "run", "--offline", "--quiet", "--release", "--", matrix.resolve()],
                       cwd=temp, check=True)


def read_trace(path):
    with path.open() as stream:
        return {
            (int(row["iteration"]), row["stage"], int(row["row"])):
                struct.pack(">d", float.fromhex(row["hex"])).hex()
                if row["hex"].startswith(("0x", "-0x")) else row["hex"]
            for row in csv.DictReader(stream, delimiter="\t")
        }


def compare(reference, port):
    reference, port = read_trace(reference), read_trace(port)
    stages = {}
    for key in dict.fromkeys((*reference, *port)):
        if reference.get(key) != port.get(key):
            stages.setdefault(key[:2], []).append(key)
    for (iteration, stage), keys in stages.items():
        key = keys[0]
        print(f"iteration={iteration} {stage}: {len(keys)} differences, first row {key[2]} "
              f"R={reference.get(key)} compared={port.get(key)}")
    return bool(stages)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    rust = commands.add_parser("rust")
    rust.add_argument("matrix", type=Path)
    rust.add_argument("--system-math", action="store_true", help="use the current platform libm for the diagnostic run")
    diff = commands.add_parser("compare")
    diff.add_argument("reference", type=Path)
    diff.add_argument("port", type=Path)
    args = parser.parse_args()
    if args.command == "rust":
        trace(args.matrix, args.system_math)
    else:
        raise SystemExit(compare(args.reference, args.port))
