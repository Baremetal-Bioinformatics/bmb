//! Growing FASTQ files produced by overlapped prep.
use std::fs::File;
use std::io;
use std::path::PathBuf;
use std::time::Duration;

/// A file read while another thread is still appending to it: at the end of
/// the data it waits for more until `done` is set (after the writer's last
/// flush), then reports end of file. Opens the file once it exists.
pub struct FollowReader {
    path: PathBuf,
    file: Option<File>,
    done: std::sync::Arc<std::sync::atomic::AtomicBool>,
}

impl FollowReader {
    pub fn new(path: PathBuf, done: std::sync::Arc<std::sync::atomic::AtomicBool>) -> Self {
        FollowReader {
            path,
            file: None,
            done,
        }
    }
}

impl std::io::Read for FollowReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        use std::sync::atomic::Ordering::Acquire;
        loop {
            // Check before reading: once done is seen, one more read drains
            // everything the writer flushed before setting it.
            let finished = self.done.load(Acquire);
            if self.file.is_none() {
                match File::open(&self.path) {
                    Ok(f) => self.file = Some(f),
                    Err(e) if e.kind() == io::ErrorKind::NotFound && !finished => {
                        std::thread::sleep(Duration::from_millis(5));
                        continue;
                    }
                    Err(e) => return Err(e),
                }
            }
            let n = self.file.as_mut().expect("opened above").read(buf)?;
            if n > 0 || finished {
                return Ok(n);
            }
            std::thread::sleep(Duration::from_millis(5));
        }
    }
}

