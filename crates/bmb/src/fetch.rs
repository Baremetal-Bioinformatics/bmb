//! Install public, checksum-pinned inputs for the germline pipeline and tier0.

use std::fs::{self, File};
use std::io::{self, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode};

use bmb_io::cram::md5::file_md5;
use bmb_io::gzip::gunzip_to;
use clap::{Args, Subcommand};

use crate::tier0;

const REFERENCE_DIR: &str = "GATK.GRCh38";
const REFERENCE: &str = include_str!("../../../reference/fetch-grch38.tsv");
const TIER0: &str = include_str!("../../../reference/fetch-tier0.tsv");
const KEEP_LIST: &[u8] = include_bytes!("../../../reference/tier0-spots.txt.gz");
const ENA_READS: [&str; 2] = ["fastq/SRR14724482_1.fastq.gz", "fastq/SRR14724482_2.fastq.gz"];

#[derive(Subcommand)]
pub enum Fetch {
    /// Fetch the iGenomes GRCh38 files used by the sarek germline pipeline.
    Reference {
        /// Reference directory to use with bmb run --reference.
        #[arg(long, default_value = REFERENCE_DIR)]
        dest: PathBuf,
        #[command(flatten)]
        options: Options,
    },
    /// Fetch the HG002 tier0 FASTQs, GRCh38 bundle and Agilent v7 targets.
    Tier0 {
        /// Write FASTQs, Agilent_v7.bed and GATK.GRCh38 here.
        #[arg(long, default_value = "tier0")]
        dest: PathBuf,
        #[command(flatten)]
        options: Options,
    },
}

#[derive(Args)]
pub struct Options {
    /// Print the plan using pinned sizes and local checksums, without writing files.
    #[arg(long)]
    plan: bool,
    /// Existing iGenomes GATK.GRCh38 directory to reuse by checksum.
    #[arg(long)]
    reuse: Option<PathBuf>,
}

#[derive(Args)]
pub struct ExtractArgs {
    #[arg(long)]
    fastq1: PathBuf,
    #[arg(long)]
    fastq2: PathBuf,
    /// New directory for the extracted pair of FASTQs.
    #[arg(long)]
    outdir: PathBuf,
    /// Override the bundled keep-list with sorted decimal spot numbers, one per line.
    #[arg(long)]
    keep_list: Option<PathBuf>,
}

struct Asset<'a> {
    path: &'a str,
    bytes: u64,
    md5: &'a str,
    url: &'a str,
}

fn assets(manifest: &str) -> impl Iterator<Item = Asset<'_>> {
    manifest.lines().filter(|line| !line.starts_with('#') && !line.is_empty()).map(|line| {
        let mut columns = line.split('\t');
        let (Some(path), Some(bytes), Some(md5), Some(url), None) = (
            columns.next(), columns.next(), columns.next(), columns.next(), columns.next(),
        ) else {
            panic!("invalid fetch manifest line: {line}");
        };
        Asset { path, bytes: bytes.parse().expect("manifest file size"), md5, url }
    })
}

fn tier0_outputs() -> [Asset<'static>; 2] {
    assets(TIER0).filter(|asset| asset.url == "-").collect::<Vec<_>>().try_into()
        .unwrap_or_else(|_| panic!("expected two tier0 output FASTQs in the manifest"))
}

fn at<T>(path: &Path, result: io::Result<T>) -> io::Result<T> {
    result.map_err(|error| io::Error::new(error.kind(), format!("{}: {error}", path.display())))
}

fn size(path: &Path, metadata: io::Result<fs::Metadata>) -> io::Result<Option<u64>> {
    match metadata {
        Ok(metadata) if metadata.is_file() => Ok(Some(metadata.len())),
        Ok(_) => Err(io::Error::other(format!("{}: expected a regular file", path.display()))),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(error) => at(path, Err(error)),
    }
}

impl Asset<'_> {
    fn matches(&self, path: &Path) -> io::Result<bool> {
        if size(path, fs::metadata(path))? != Some(self.bytes) {
            return Ok(false);
        }
        let (md5, bytes) = at(path, file_md5(path))?;
        Ok(md5 == self.md5 && bytes == self.bytes)
    }

    fn verify(&self, path: &Path) -> io::Result<()> {
        let bytes = size(path, fs::symlink_metadata(path))?;
        if bytes != Some(self.bytes) {
            let actual = bytes.map_or_else(|| "missing file".into(), |n| format!("{n} bytes"));
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!(
                "{}: expected {} bytes, got {actual}", path.display(), self.bytes,
            )));
        }
        let (md5, bytes) = at(path, file_md5(path))?;
        if md5 != self.md5 || bytes != self.bytes {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!(
                "{}: expected MD5 {} ({} bytes), got {md5} ({bytes} bytes)",
                path.display(), self.md5, self.bytes,
            )));
        }
        Ok(())
    }
}

enum Action {
    Present,
    Reuse(PathBuf),
    Download(u64),
    Skip,
}

struct Entry<'a> {
    asset: Asset<'a>,
    path: PathBuf,
    action: Action,
}

fn partial(path: &Path) -> PathBuf {
    let mut name = path.as_os_str().to_owned();
    name.push(".part");
    PathBuf::from(name)
}

fn action(asset: &Asset<'_>, path: &Path, reuse: Option<&Path>) -> io::Result<Action> {
    if asset.matches(path)? {
        return Ok(Action::Present);
    }
    if let Some(source) = reuse.map(|dir| dir.join(asset.path)) {
        if asset.matches(&source)? {
            return Ok(Action::Reuse(source));
        }
    }
    let staged = partial(path);
    let have = size(&staged, fs::symlink_metadata(&staged))?.unwrap_or(0);
    let remaining = if have > asset.bytes { asset.bytes } else { asset.bytes - have };
    Ok(Action::Download(remaining))
}

fn plan_files<'a>(
    manifest: &'a str,
    dest: &Path,
    reuse: Option<&Path>,
    skip: &[&str],
) -> io::Result<Vec<Entry<'a>>> {
    assets(manifest).filter(|asset| asset.url != "-").map(|asset| {
        let path = dest.join(asset.path);
        let action = if skip.contains(&asset.path) { Action::Skip } else { action(&asset, &path, reuse)? };
        Ok(Entry { asset, path, action })
    }).collect()
}

fn show_files(entries: &[Entry<'_>], log: &mut impl Write) -> io::Result<u64> {
    let mut bytes = 0;
    for Entry { asset, path, action } in entries {
        let status = match action {
            Action::Present => "present (verified)".into(),
            Action::Reuse(source) => format!("reuse {}", source.display()),
            Action::Download(left) => {
                bytes += left;
                match *left {
                    0 => "verify completed partial".into(),
                    n if n == asset.bytes => "download".into(),
                    n => format!("resume ({n} bytes remaining)"),
                }
            }
            Action::Skip => "skip (both tier0 FASTQs already verified)".into(),
        };
        writeln!(log, "{}  {} bytes  MD5 {}  {status}", path.display(), asset.bytes, asset.md5)?;
        writeln!(log, "  {}", asset.url)?;
    }
    Ok(bytes)
}

fn remove_file(path: &Path) -> io::Result<()> {
    match fs::remove_file(path) {
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(()),
        result => at(path, result),
    }
}

fn curl(asset: &Asset<'_>, path: &Path) -> io::Result<()> {
    let protocol = if cfg!(test) && asset.url.starts_with("file://") { "=file" } else { "=https" };
    let status = at(path, Command::new("curl")
        .args(["-q", "--fail", "--location", "--proto", protocol, "--proto-redir", "=https",
            "--connect-timeout", "20", "--continue-at", "-", "--output"])
        .arg(path)
        .arg(asset.url)
        .status())?;
    if !status.success() {
        return Err(io::Error::other(format!("{}: curl failed ({status})", path.display())));
    }
    Ok(())
}

fn download(asset: &Asset<'_>, staged: &Path, log: &mut impl Write) -> io::Result<()> {
    for attempt in 0..2 {
        let have = size(staged, fs::symlink_metadata(staged))?;
        if have.is_none_or(|n| n < asset.bytes) {
            curl(asset, staged)?;
        }
        match asset.verify(staged) {
            Ok(()) => return Ok(()),
            Err(error) if error.kind() == io::ErrorKind::InvalidData => {
                remove_file(staged)?;
                if attempt == 1 {
                    return Err(error);
                }
                writeln!(log, "{error}. Retrying download from the beginning.")?;
                log.flush()?;
            }
            Err(error) => return Err(error),
        }
    }
    unreachable!("the second attempt returns a verification result")
}

fn install(entry: &Entry<'_>, log: &mut impl Write) -> io::Result<()> {
    let Entry { asset, path, action } = entry;
    if matches!(action, Action::Present | Action::Skip) {
        return Ok(());
    }
    let parent = path.parent().expect("asset path has a parent");
    at(parent, fs::create_dir_all(parent))?;
    let staged = partial(path);
    size(&staged, fs::symlink_metadata(&staged))?;
    // Clear a pre-existing mismatch at the canonical path before staging new bytes.
    remove_file(path)?;
    match action {
        Action::Reuse(source) => {
            remove_file(&staged)?;
            // A symlink source is usable, but the installed file must be self-contained.
            let metadata = at(source, fs::symlink_metadata(source))?;
            if !metadata.is_file() || fs::hard_link(source, &staged).is_err() {
                at(&staged, fs::copy(source, &staged))?;
            }
            if let Err(error) = asset.verify(&staged) {
                remove_file(&staged)?;
                return Err(error);
            }
        }
        Action::Download(_) => download(asset, &staged, log)?,
        Action::Present | Action::Skip => unreachable!(),
    }
    at(path, fs::rename(&staged, path))?;
    writeln!(log, "{}: verified", path.display())
}

fn lock(dest: &Path, plan: bool) -> io::Result<Option<File>> {
    if plan {
        return Ok(None);
    }
    at(dest, fs::create_dir_all(dest))?;
    let path = dest.join(".bmb-fetch.lock");
    let file = at(&path, File::options().write(true).create(true).truncate(false).open(&path))?;
    // A child that another thread is spawning (curl, between fork and exec) briefly holds a
    // copy of every descriptor, this lock included, so retry for a few seconds before
    // deciding another fetch owns the directory.
    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(5);
    loop {
        match file.try_lock() {
            Ok(()) => return Ok(Some(file)),
            Err(std::fs::TryLockError::WouldBlock) if std::time::Instant::now() < deadline => {
                std::thread::sleep(std::time::Duration::from_millis(50));
            }
            Err(std::fs::TryLockError::WouldBlock) => {
                return Err(io::Error::new(
                    io::ErrorKind::WouldBlock,
                    format!("{}: another `bmb fetch` is using this directory", dest.display()),
                ));
            }
            Err(std::fs::TryLockError::Error(e)) => return at(&path, Err(e)),
        }
    }
}

fn fetch_reference(dest: &Path, options: &Options, manifest: &str, mut log: impl Write) -> io::Result<()> {
    let _lock = lock(dest, options.plan)?;
    let entries = plan_files(manifest, dest, options.reuse.as_deref(), &[])?;
    writeln!(log, "GRCh38 fetch plan for {}", dest.display())?;
    let bytes = show_files(&entries, &mut log)?;
    writeln!(log, "Download: {bytes} bytes")?;
    log.flush()?;
    if !options.plan {
        for entry in &entries {
            install(entry, &mut log)?;
        }
    }
    Ok(())
}

fn extract_canonical(
    fastq1: &Path,
    fastq2: &Path,
    outputs: &[Asset<'_>; 2],
    paths: &[PathBuf; 2],
) -> io::Result<usize> {
    let mut spots = Vec::new();
    gunzip_to(KEEP_LIST, &mut |data| {
        spots.extend_from_slice(data);
        Ok(())
    })?;
    let pairs = at(fastq1, tier0::extract(fastq1, fastq2, paths, spots.as_slice()))?;
    for (asset, path) in outputs.iter().zip(paths) {
        asset.verify(path)?;
    }
    Ok(pairs)
}

fn fetch_tier0(dest: &Path, options: &Options, mut log: impl Write) -> io::Result<()> {
    let _lock = lock(dest, options.plan)?;
    let reference_dir = dest.join(REFERENCE_DIR);
    let _reference_lock = lock(&reference_dir, options.plan)?;

    let outputs = tier0_outputs();
    let paths = outputs.each_ref().map(|asset| dest.join(asset.path));
    let existing = [outputs[0].matches(&paths[0])?, outputs[1].matches(&paths[1])?];
    let have_tier0 = existing.into_iter().all(|ok| ok);
    let skip: &[&str] = if have_tier0 { &ENA_READS } else { &[] };
    let mut entries = plan_files(TIER0, dest, None, skip)?;
    entries.extend(plan_files(REFERENCE, &reference_dir, options.reuse.as_deref(), &[])?);

    writeln!(log, "tier0 fetch plan for {}", dest.display())?;
    let bytes = show_files(&entries, &mut log)?;
    for (asset, present) in outputs.iter().zip(existing) {
        let status = if present { "present (verified)" } else { "extract" };
        writeln!(log, "{}  {} bytes  MD5 {}  {status}", asset.path, asset.bytes, asset.md5)?;
        writeln!(log, "  SRR14724482 pairs selected by the bundled tier0 keep-list")?;
    }
    writeln!(log, "Download: {bytes} bytes")?;
    log.flush()?;
    if options.plan {
        return Ok(());
    }

    for entry in &entries {
        install(entry, &mut log)?;
    }
    if !have_tier0 {
        let staged = paths.each_ref().map(|path| partial(path));
        for ((stage, path), present) in staged.iter().zip(&paths).zip(existing) {
            size(stage, fs::symlink_metadata(stage))?;
            if !present {
                remove_file(path)?;
            }
        }
        let [fastq1, fastq2] = ENA_READS.map(|path| dest.join(path));
        let pairs = extract_canonical(&fastq1, &fastq2, &outputs, &staged)?;
        for ((stage, path), present) in staged.iter().zip(&paths).zip(existing) {
            if present {
                remove_file(stage)?;
            } else {
                at(path, fs::rename(stage, path))?;
            }
        }
        writeln!(log, "Extracted and verified {pairs} pairs")?;
    }
    writeln!(log, "Zook et al. (2016), Scientific Data 3, 160025. https://doi.org/10.1038/sdata.2016.25")?;
    writeln!(log, "Baid et al. (2020), bioRxiv. https://doi.org/10.1101/2020.12.11.422022")?;
    Ok(())
}

fn extract_local(args: &ExtractArgs) -> io::Result<()> {
    at(&args.outdir, fs::create_dir(&args.outdir))?;
    let outputs = tier0_outputs();
    let paths = outputs.each_ref().map(|asset| args.outdir.join(asset.path));
    let pairs = if let Some(list) = &args.keep_list {
        let keep = BufReader::new(at(list, File::open(list))?);
        tier0::extract(&args.fastq1, &args.fastq2, &paths, keep)?
    } else {
        extract_canonical(&args.fastq1, &args.fastq2, &outputs, &paths)?
    };
    println!("Extracted {pairs} pairs");
    Ok(())
}

pub fn run(command: Fetch) -> ExitCode {
    let (name, result) = match command {
        Fetch::Reference { dest, options } => (
            "reference", fetch_reference(&dest, &options, REFERENCE, io::stdout()),
        ),
        Fetch::Tier0 { dest, options } => ("tier0", fetch_tier0(&dest, &options, io::stdout())),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("fetch {name}: {error}. Rerun the same command to resume.");
            ExitCode::FAILURE
        }
    }
}

pub fn run_extract(args: &ExtractArgs) -> ExitCode {
    match extract_local(args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("extract-tier0: {error}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ASSET: &str = "Sequence/reference.fai";
    const MD5: &str = "e80b5017098950fc58aad83c8c14978e";

    struct Fixture {
        root: PathBuf,
        dest: PathBuf,
        source: PathBuf,
        manifest: String,
    }

    impl Fixture {
        fn new(name: &str) -> Self {
            let root = std::env::temp_dir().join(format!("bmb-fetch-{}-{name}", std::process::id()));
            fs::create_dir(&root).unwrap();
            let source = root.join("remote.fai");
            fs::write(&source, b"abcdef").unwrap();
            let manifest = format!("{ASSET}\t6\t{MD5}\tfile://{}\n", source.display());
            let dest = root.join("dest");
            Self { root, dest, source, manifest }
        }

        fn fetch(&self, plan: bool, reuse: Option<PathBuf>) -> (io::Result<()>, String) {
            let mut log = Vec::new();
            let result = fetch_reference(&self.dest, &Options { plan, reuse }, &self.manifest, &mut log);
            (result, String::from_utf8(log).unwrap())
        }

        fn prepare_partial(&self, bytes: &[u8]) -> PathBuf {
            let final_path = self.dest.join(ASSET);
            fs::create_dir_all(final_path.parent().unwrap()).unwrap();
            fs::write(partial(&final_path), bytes).unwrap();
            final_path
        }
    }

    impl Drop for Fixture {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.root);
        }
    }

    #[test]
    fn reference_plan_leaves_destination_untouched_and_reports_reuse() {
        let fixture = Fixture::new("plan");
        let reuse = fixture.root.join("reuse");
        let reuse_file = reuse.join(ASSET);
        fs::create_dir_all(reuse_file.parent().unwrap()).unwrap();
        fs::write(&reuse_file, b"abcdef").unwrap();

        let (result, log) = fixture.fetch(true, None);
        result.unwrap();
        assert!(log.contains("Download: 6 bytes"), "{log}");

        let (result, log) = fixture.fetch(true, Some(reuse.clone()));
        result.unwrap();
        assert!(log.contains(&format!("reuse {}", reuse_file.display())), "{log}");
        assert!(log.contains("Download: 0 bytes"), "{log}");
        assert!(!fixture.dest.exists());

        fs::remove_file(&fixture.source).unwrap();
        fixture.fetch(false, Some(reuse)).0.unwrap();
        assert_eq!(fs::read(fixture.dest.join(ASSET)).unwrap(), b"abcdef");
    }

    #[test]
    fn reference_resumes_and_skips_a_matching_destination() {
        let fixture = Fixture::new("resume");
        let final_path = fixture.prepare_partial(b"abc");
        let (result, log) = fixture.fetch(false, None);
        result.unwrap();
        assert!(log.contains("resume (3 bytes remaining)"), "{log}");
        assert!(log.contains("Download: 3 bytes"), "{log}");
        assert!(!log.contains("Retrying"), "{log}");
        assert_eq!(fs::read(&final_path).unwrap(), b"abcdef");
        assert!(!partial(&final_path).exists());

        fs::remove_file(&fixture.source).unwrap();
        let (result, log) = fixture.fetch(false, None);
        result.unwrap();
        assert!(log.contains("present (verified)"), "{log}");
        assert!(log.contains("Download: 0 bytes"), "{log}");
    }

    #[test]
    fn reference_retries_with_a_fresh_download_after_corrupt_partial() {
        let fixture = Fixture::new("retry");
        let final_path = fixture.prepare_partial(b"xyz");
        let (result, log) = fixture.fetch(false, None);
        result.unwrap();
        assert!(log.contains("Retrying download from the beginning"), "{log}");
        assert_eq!(fs::read(final_path).unwrap(), b"abcdef");
    }

    #[test]
    fn reference_checksum_failure_leaves_no_final_file() {
        let fixture = Fixture::new("checksum");
        fs::write(&fixture.source, b"uvwxyz").unwrap();
        let final_path = fixture.prepare_partial(b"uvw");
        fs::write(&final_path, b"bad final").unwrap();
        let (result, log) = fixture.fetch(false, None);
        let error = result.unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("expected MD5"), "{error}");
        assert!(log.contains("Retrying download from the beginning"), "{log}");
        assert!(!final_path.exists());
        assert!(!partial(&final_path).exists());
    }
}
