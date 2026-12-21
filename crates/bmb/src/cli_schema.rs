//! The CLI's own list of commands and long flags, taken from the clap definitions.
//!
//! `bmb dev cli-flags` prints it as JSON so the website (which can't see clap) can check
//! its hand-written commands against a committed copy; the tests below check the docs.

use std::collections::{BTreeMap, BTreeSet};

use clap::CommandFactory;

/// Every command path (`""` for `bmb` itself, `"germline"`, `"somatic chain"`, ...), aliases
/// included, mapped to the long flags it accepts (`--help` and `--version` included).
pub fn flags() -> BTreeMap<String, BTreeSet<String>> {
    let mut out = BTreeMap::new();
    walk(&crate::Cli::command(), &[], &mut out);
    out
}

fn walk(cmd: &clap::Command, path: &[String], out: &mut BTreeMap<String, BTreeSet<String>>) {
    let mut cmd = cmd.clone();
    cmd.build();
    let mut longs: BTreeSet<String> = BTreeSet::new();
    for arg in cmd.get_arguments() {
        if let Some(long) = arg.get_long() {
            longs.insert(format!("--{long}"));
        }
        for alias in arg.get_all_aliases().unwrap_or_default() {
            longs.insert(format!("--{alias}"));
        }
    }
    let names: Vec<String> = if path.is_empty() {
        vec![String::new()]
    } else {
        let (parent, _) = path.split_at(path.len() - 1);
        let mut names = vec![path.join(" ")];
        for alias in cmd.get_all_aliases() {
            let mut p = parent.to_vec();
            p.push(alias.to_string());
            names.push(p.join(" "));
        }
        names
    };
    for name in names {
        out.insert(name, longs.clone());
    }
    for sub in cmd.get_subcommands() {
        if sub.get_name() == "help" {
            continue;
        }
        let mut p = path.to_vec();
        p.push(sub.get_name().to_string());
        walk(sub, &p, out);
    }
}

/// `{"schema": "bmb.cli-flags/1", "version": ..., "commands": {"germline": ["--fastq1", ...], ...}}`
pub fn to_json(flags: &BTreeMap<String, BTreeSet<String>>) -> String {
    let mut s = format!(
        "{{\n  \"schema\": \"bmb.cli-flags/1\",\n  \"version\": \"{}\",\n  \"commands\": {{",
        env!("CARGO_PKG_VERSION")
    );
    for (i, (name, longs)) in flags.iter().enumerate() {
        let list: Vec<String> = longs.iter().map(|l| format!("\"{l}\"")).collect();
        s.push_str(if i == 0 { "\n" } else { ",\n" });
        s.push_str(&format!("    \"{name}\": [{}]", list.join(", ")));
    }
    s.push_str("\n  }\n}\n");
    s
}

#[cfg(test)]
/// Problems with the `bmb` commands in a Markdown document: unknown commands and flags the
/// CLI doesn't accept. Returns the number of commands checked and the problems found.
///
/// Checked: commands in fenced code blocks (with `\` continuations joined) and in inline code
/// spans that start with `bmb`. With `table_cmd`, the flags in the first cell of table rows
/// that start with a backticked `--flag` are checked against that command too.
pub fn check_markdown(
    text: &str,
    flags: &BTreeMap<String, BTreeSet<String>>,
    table_cmd: Option<&str>,
) -> (usize, Vec<String>) {
    let mut checked = 0;
    let mut problems = Vec::new();
    let mut snippets: Vec<(usize, String)> = Vec::new();
    let mut in_fence = false;
    let mut pending = String::new();
    let mut pending_line = 0;
    for (i, line) in text.lines().enumerate() {
        let n = i + 1;
        if line.trim_start().starts_with("```") {
            in_fence = !in_fence;
            continue;
        }
        if in_fence {
            if pending.is_empty() {
                pending_line = n;
            }
            let t = line.trim_end();
            if let Some(head) = t.strip_suffix('\\') {
                pending.push_str(head);
                pending.push(' ');
                continue;
            }
            pending.push_str(t);
            snippets.push((pending_line, std::mem::take(&mut pending)));
            continue;
        }
        for (k, span) in line.split('`').enumerate() {
            if k % 2 == 1 && span.trim_start().starts_with("bmb ") {
                snippets.push((n, span.to_string()));
            }
        }
        if let Some(cmd) = table_cmd {
            let row = line.trim_start();
            if row.starts_with("| `--") {
                // Only the first cell: later ones may name sarek's parameters.
                let first_cell = row[1..].split('|').next().unwrap_or("");
                let known = flags.get(cmd);
                for (k, span) in first_cell.split('`').enumerate() {
                    if k % 2 == 1 && span.starts_with("--") {
                        let flag = span.split(['=', ' ']).next().unwrap_or(span);
                        checked += 1;
                        if !known.is_some_and(|f| f.contains(flag)) {
                            problems.push(format!("line {n}: `bmb {cmd}` has no flag {flag}"));
                        }
                    }
                }
            }
        }
    }
    for (n, snippet) in snippets {
        for cmd in commands_in(&snippet) {
            checked += 1;
            if let Err(e) = check_command(&cmd, flags) {
                problems.push(format!("line {n}: {e}"));
            }
        }
    }
    (checked, problems)
}

#[cfg(test)]
/// The token lists following each `bmb` invocation in one shell snippet, cut at shell operators.
fn commands_in(snippet: &str) -> Vec<Vec<String>> {
    let snippet = snippet.split(" #").next().unwrap_or(snippet);
    let tokens: Vec<&str> = snippet.split_whitespace().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < tokens.len() {
        let t = tokens[i].trim_start_matches(['$', '(']);
        let is_bmb = t == "bmb" || t.ends_with("/bmb");
        let at_start = i == 0
            || matches!(tokens[i - 1], "$" | "|" | "&&" | "||" | ";" | "time" | "exec" | "nohup" | "sudo")
            || is_env_assignment(tokens[i - 1]);
        // `bmb bench: PASS ...` is program output shown in a code block, not a command.
        let is_output = tokens.get(i + 1).is_some_and(|next| next.ends_with(':'));
        if is_bmb && at_start && !is_output {
            let mut cmd = Vec::new();
            i += 1;
            while i < tokens.len() && !matches!(tokens[i], "|" | "&&" | "||" | ";" | ">" | ">>" | "2>" | "2>&1" | "&") {
                cmd.push(tokens[i].trim_end_matches(')').to_string());
                i += 1;
            }
            out.push(cmd);
        } else {
            i += 1;
        }
    }
    out
}

#[cfg(test)]
fn is_env_assignment(token: &str) -> bool {
    token.split_once('=').is_some_and(|(name, _)| {
        !name.is_empty() && name.chars().all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '_')
    })
}

#[cfg(test)]
fn check_command(tokens: &[String], flags: &BTreeMap<String, BTreeSet<String>>) -> Result<(), String> {
    // A placeholder like `bmb <command> --help` names no particular command.
    if tokens.first().is_some_and(|t| t.starts_with('<')) {
        return Ok(());
    }
    let mut path = String::new();
    let mut rest = tokens;
    while let Some((tok, tail)) = rest.split_first() {
        if tok.starts_with('-') {
            break;
        }
        let next = if path.is_empty() { tok.clone() } else { format!("{path} {tok}") };
        if flags.contains_key(&next) {
            path = next;
            rest = tail;
            continue;
        }
        let has_subcommands = flags.keys().any(|k| k.starts_with(&format!("{path} ")) || (path.is_empty() && !k.is_empty()));
        if has_subcommands && !tok.starts_with('<') {
            let shown = if path.is_empty() { "bmb".to_string() } else { format!("bmb {path}") };
            return Err(format!("`{shown}` has no subcommand `{tok}`"));
        }
        break;
    }
    let known = &flags[&path];
    for tok in rest {
        if tok.starts_with("--") && tok.len() > 2 {
            let flag = tok.split('=').next().unwrap_or(tok);
            if !known.contains(flag) {
                let shown = if path.is_empty() { "bmb".to_string() } else { format!("bmb {path}") };
                return Err(format!("`{shown}` has no flag {flag}"));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    fn repo() -> &'static Path {
        Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap().parent().unwrap()
    }

    /// The user docs show only flags the CLI accepts. Add a document here when it starts
    /// showing `bmb` commands; leave out design specs that describe flags not built yet.
    #[test]
    fn docs_show_only_real_flags() {
        let flags = flags();
        let root = repo();
        let mut docs: Vec<(String, Option<&str>)> = vec![
            ("README.md".into(), None),
            ("docs/README.md".into(), None),
            ("docs/GETTING-STARTED.md".into(), None),
            // The public AGENTS.md: kept under scripts/public/overlay/ in the private tree,
            // at the root of the public one.
            (
                if root.join("scripts/public/overlay/AGENTS.md").exists() {
                    "scripts/public/overlay/AGENTS.md"
                } else {
                    "AGENTS.md"
                }
                .into(),
                None,
            ),
        ];
        for (file, cmd) in [
            ("germline", Some("germline")),
            ("rnaseq", Some("rnaseq")),
            ("rnavar", Some("rnavar")),
            ("scrnaseq", Some("scrnaseq")),
            ("somatic", None),
            ("longread", Some("longread")),
        ] {
            docs.push((format!("docs/pipelines/{file}.md"), cmd));
        }
        let mut total = 0;
        let mut problems = Vec::new();
        for (doc, table_cmd) in &docs {
            let text = std::fs::read_to_string(root.join(doc)).unwrap_or_else(|e| panic!("{doc}: {e}"));
            let (n, p) = check_markdown(&text, &flags, *table_cmd);
            total += n;
            problems.extend(p.into_iter().map(|p| format!("{doc} {p}")));
        }
        assert!(problems.is_empty(), "docs show flags or commands bmb doesn't have:\n  {}", problems.join("\n  "));
        // A parser that finds nothing would pass silently; the docs show far more than this.
        assert!(total >= 40, "only {total} bmb commands and flags found in the docs; is the parser broken?");
    }

    #[test]
    fn catches_a_wrong_flag_and_command() {
        let flags = flags();
        let doc = "```sh\nbmb germline --fastq1 a.fq \\\n  --no-such-flag x\nbmb nosuchcommand --x\n```\nRun `bmb doctor --jsn`.\n";
        let (n, problems) = check_markdown(doc, &flags, None);
        assert_eq!(n, 3, "{problems:?}");
        assert_eq!(problems.len(), 3, "{problems:?}");
        assert!(problems[0].contains("--no-such-flag"));
        assert!(problems[1].contains("nosuchcommand"));
        assert!(problems[2].contains("--jsn"));
    }

    #[test]
    fn accepts_aliases_paths_and_placeholders() {
        let flags = flags();
        let doc = "```\n$ ./target/release/bmb run --fastq1 a --fastq2 b | tee log\nbmb <command> --help\nX=1 bmb doctor --json > d.json\n```\n";
        let (n, problems) = check_markdown(doc, &flags, None);
        assert!(problems.is_empty(), "{problems:?}");
        assert_eq!(n, 3);
    }

    #[test]
    fn json_lists_commands() {
        let json = to_json(&flags());
        assert!(json.contains("\"schema\": \"bmb.cli-flags/1\""));
        assert!(json.contains("\"germline\": ["));
        assert!(json.contains("\"run\": ["));
    }
}
