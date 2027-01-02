// Observe successful writes, including seeks and backpatches. A digest is
// reusable only if we saw every byte and no later write invalidated it.
// Incomplete pages are reread once from the sealed shard.
use super::{
    Grant,
    files::{Hash, Pin, Sink, digest},
    metrics,
};
use anyhow::{Result, ensure};
use std::io::{Read, Seek, SeekFrom};
pub const CHUNK: usize = 1 << 20;

struct Page {
    number: usize,
    bytes: Vec<u8>,
    runs: Vec<(usize, usize)>,
    _space: Grant,
}
impl Page {
    fn new(number: usize) -> Result<Self> {
        let _space = Grant::new(CHUNK + 8192)?;
        Ok(Self {
            number,
            bytes: vec![0; CHUNK],
            runs: Vec::new(),
            _space,
        })
    }
    fn insert(&mut self, start: usize, b: &[u8]) {
        self.bytes[start..start + b.len()].copy_from_slice(b);
        let mut lo = start;
        let mut hi = start + b.len();
        self.runs.retain(|&(a, z)| {
            if z < lo || a > hi {
                return true;
            }
            lo = lo.min(a);
            hi = hi.max(z);
            false
        });
        if self.runs.len() >= 256 {
            self.runs.clear();
        }
        self.runs.push((lo, hi));
    }
    fn complete(&self, len: usize) -> Option<Hash> {
        (self.runs.as_slice() == [(0, len)]).then(|| digest(&self.bytes[..len]))
    }
}
#[derive(Default)]
pub struct Builder {
    partial: Vec<Page>,
    sealed: Vec<Option<Hash>>,
    space: Grant,
    extent: u64,
    writes: u64,
}
impl Builder {
    pub fn observe(&mut self, mut offset: u64, mut bytes: &[u8]) {
        self.extent = self.extent.max(offset + bytes.len() as u64);
        self.writes += bytes.len() as u64;
        while !bytes.is_empty() {
            let page = offset as usize / CHUNK;
            let start = offset as usize % CHUNK;
            let n = bytes.len().min(CHUNK - start);
            let data = &bytes[..n];
            offset += n as u64;
            bytes = &bytes[n..];
            if page >= self.sealed.len() {
                let need = ((page + 1) * 80).next_multiple_of(8192);
                if need > self.space.bytes() && self.space.resize(need).is_err() {
                    continue;
                }
                self.sealed.resize(page + 1, None);
            }
            self.sealed[page] = None;
            let current = self.partial.iter().position(|x| x.number == page);
            if n == CHUNK {
                if let Some(i) = current {
                    self.partial.swap_remove(i);
                }
                self.sealed[page] = Some(digest(data));
                continue;
            }
            // Reserve a small set of pages across seeks for the front
            // directory and column-end patches. Eviction costs one reread.
            let i = if let Some(i) = current {
                i
            } else {
                if self.partial.len() >= 8 {
                    let drop = self.partial.iter().position(|x| x.number != 0).unwrap();
                    self.partial.swap_remove(drop);
                }
                let Ok(slot) = Page::new(page) else { continue };
                self.partial.push(slot);
                self.partial.len() - 1
            };
            self.partial[i].insert(start, data);
            if let Some(h) = self.partial[i].complete(CHUNK) {
                self.sealed[page] = Some(h);
                self.partial.swap_remove(i);
            }
        }
    }
    pub fn write(mut self, pin: &mut Pin, out: &mut Sink, len: u64) -> Result<()> {
        ensure!(
            len == self.extent && len >= 208,
            "unobserved angular output"
        );
        let mut reread = 0;
        for slot in self.partial.drain(..) {
            let n = CHUNK.min(len as usize - slot.number * CHUNK);
            self.sealed[slot.number] = slot.complete(n);
        }
        out.put(&len.to_le_bytes())?;
        let mut scratch = Vec::new();
        let mut fallback = Grant::default();
        for offset in (0..len).step_by(CHUNK) {
            let n = (len - offset).min(CHUNK as u64) as usize;
            let hash = if let Some(Some(h)) = self.sealed.get(offset as usize / CHUNK) {
                *h
            } else {
                if scratch.is_empty() {
                    fallback.resize(CHUNK.min(len as usize))?;
                    scratch.resize(fallback.bytes(), 0);
                }
                pin.file.seek(SeekFrom::Start(offset))?;
                pin.file.read_exact(&mut scratch[..n])?;
                reread += n as u64;
                digest(&scratch[..n])
            };
            out.put(&hash)?;
        }
        if std::env::var_os("RELATOM_CI_METRICS").is_some() {
            use std::io::Write;
            let _ = std::io::stderr().write_all(
                format!(
                    "CI_PROOF bytes={len} observed={} reread={reread} limit={} rank={}\n",
                    self.writes,
                    metrics::buffer(),
                    metrics::rank()
                )
                .as_bytes(),
            );
        }
        Ok(())
    }
}
