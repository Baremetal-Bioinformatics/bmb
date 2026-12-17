//! The subset of R serialization v3 used by the pinned SummarizedExperiment
//! objects. Only symbols are shared in the reference table.
use std::collections::HashMap;
use std::io::{self, Write};

pub(super) struct Xdr<W> {
    pub out: W,
    symbols: HashMap<&'static str, i32>,
}

impl<W: Write> Xdr<W> {
    pub fn new(mut out: W) -> io::Result<Self> {
        out.write_all(b"X\n")?;
        let mut xdr = Self { out, symbols: HashMap::new() };
        // Serialization version, R 4.3.3 writer, minimum reader R 3.5.0.
        for word in [3, 0x40303, 0x30500, 14] {
            xdr.word(word)?;
        }
        xdr.out.write_all(b"ANSI_X3.4-1968")?;
        Ok(xdr)
    }

    pub fn word(&mut self, word: i32) -> io::Result<()> {
        self.out.write_all(&word.to_be_bytes())
    }

    pub fn vector(&mut self, flags: i32, len: usize) -> io::Result<()> {
        let len = i32::try_from(len).map_err(io::Error::other)?;
        self.word(flags)?;
        self.word(len)
    }

    pub fn string(&mut self, value: Option<&str>) -> io::Result<()> {
        match value {
            Some(value) => {
                // R's ASCII flag lives in the CHARSXP levels, above the type tag.
                self.vector(0x40009, value.len())?;
                self.out.write_all(value.as_bytes())
            }
            None => {
                self.word(9)?;
                self.word(-1)
            }
        }
    }

    pub fn strings<'a>(
        &mut self,
        flags: i32,
        values: impl ExactSizeIterator<Item = Option<&'a str>>,
    ) -> io::Result<()> {
        self.vector(flags, values.len())?;
        for value in values {
            self.string(value)?;
        }
        Ok(())
    }

    pub fn text(&mut self, values: &[&str]) -> io::Result<()> {
        self.strings(16, values.iter().copied().map(Some))
    }

    pub fn symbol(&mut self, name: &'static str) -> io::Result<()> {
        if let Some(&index) = self.symbols.get(name) {
            self.word((index << 8) | 255)
        } else {
            self.symbols.insert(name, self.symbols.len() as i32 + 1);
            self.word(1)?;
            self.string(Some(name))
        }
    }

    pub fn slot(&mut self, name: &'static str) -> io::Result<()> {
        self.word(0x402)?; // LISTSXP node with a tag
        self.symbol(name)
    }

    pub fn null(&mut self) -> io::Result<()> {
        self.word(254)
    }

    pub fn class(&mut self, class: &str, package: &str) -> io::Result<()> {
        self.slot("class")?;
        self.strings(0x210, [Some(class)].into_iter())?;
        self.slot("package")?;
        self.text(&[package])?;
        self.null()
    }

    pub fn s4(&mut self) -> io::Result<()> {
        self.word(0x10319) // S4SXP, object, attributes, S4 bit
    }
}
