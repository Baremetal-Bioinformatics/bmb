//! A minimal ZIP writer (PKWARE APPNOTE 6.3): small files, not compressed.
//! Every date is 1980-01-01, so the same input gives the same bytes.

use std::io;

use crate::crc32::crc32;

const HEADER: u32 = 0x0403_4b50;
const DIRECTORY: u32 = 0x0201_4b50;
const END: u32 = 0x0605_4b50;

/// An archive of `(name, contents)` entries. A name that ends in `/` is a folder.
pub fn archive(files: &[(&str, &[u8])]) -> io::Result<Vec<u8>> {
    let too_large = |_| io::Error::new(io::ErrorKind::InvalidInput, "too much data for a plain ZIP archive");
    let count = u16::try_from(files.len()).map_err(too_large)?;
    let (mut out, mut directory) = (Vec::new(), Vec::new());
    for &(name, data) in files {
        let offset = u32::try_from(out.len()).map_err(too_large)?;
        // Shared by both headers: version 2.0, no flags, stored, midnight, 1980-01-01.
        let mut common = Vec::with_capacity(26);
        for value in [20u16, 0, 0, 0, 0x21] {
            common.extend_from_slice(&value.to_le_bytes());
        }
        let size = u32::try_from(data.len()).map_err(too_large)?;
        for value in [crc32(data), size, size] {
            common.extend_from_slice(&value.to_le_bytes());
        }
        common.extend_from_slice(&u16::try_from(name.len()).map_err(too_large)?.to_le_bytes());
        common.extend_from_slice(&[0; 2]); // no extra field

        out.extend_from_slice(&HEADER.to_le_bytes());
        out.extend_from_slice(&common);
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(data);

        directory.extend_from_slice(&DIRECTORY.to_le_bytes());
        directory.extend_from_slice(&[20, 3]); // made by version 2.0 on Unix
        directory.extend_from_slice(&common);
        directory.extend_from_slice(&[0; 6]); // no comment, disk 0, binary
        // Unix mode, and the DOS folder flag.
        let mode = if name.ends_with('/') { 0o040_755u32 << 16 | 0x10 } else { 0o100_644 << 16 };
        directory.extend_from_slice(&mode.to_le_bytes());
        directory.extend_from_slice(&offset.to_le_bytes());
        directory.extend_from_slice(name.as_bytes());
    }
    let start = u32::try_from(out.len()).map_err(too_large)?;
    let length = u32::try_from(directory.len()).map_err(too_large)?;
    out.append(&mut directory);
    out.extend_from_slice(&END.to_le_bytes());
    out.extend_from_slice(&[0; 4]); // disk 0
    out.extend_from_slice(&count.to_le_bytes());
    out.extend_from_slice(&count.to_le_bytes());
    out.extend_from_slice(&length.to_le_bytes());
    out.extend_from_slice(&start.to_le_bytes());
    out.extend_from_slice(&[0; 2]); // no comment
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_directory_points_at_every_file() {
        let files: [(&str, &[u8]); 4] =
            [("d/a.txt", b"123456789"), ("e/", b""), ("d/empty", b""), ("d/b.txt", b"two\n")];
        let zip = archive(&files).unwrap();
        let u16_at = |at: usize| u16::from_le_bytes(zip[at..at + 2].try_into().unwrap()) as usize;
        let u32_at = |at: usize| u32::from_le_bytes(zip[at..at + 4].try_into().unwrap()) as usize;
        let end = zip.len() - 22;
        assert_eq!((u32_at(end), u16_at(end + 10)), (END as usize, files.len()));
        let mut entry = u32_at(end + 16);
        assert_eq!(entry + u32_at(end + 12), end);
        for (name, data) in files {
            assert_eq!(u32_at(entry), DIRECTORY as usize);
            let (header, length) = (u32_at(entry + 42), u16_at(entry + 28));
            assert_eq!(&zip[entry + 46..entry + 46 + length], name.as_bytes());
            assert_eq!(u32_at(header), HEADER as usize);
            assert_eq!(zip[header + 4..header + 30], zip[entry + 6..entry + 32]);
            assert_eq!(&zip[header + 30..header + 30 + length], name.as_bytes());
            assert_eq!(&zip[header + 30 + length..][..u32_at(header + 18)], data);
            entry += 46 + length;
        }
        assert_eq!(entry, end);
        // The standard check value of CRC-32.
        assert_eq!(u32_at(14), 0xcbf4_3926);
    }
}
