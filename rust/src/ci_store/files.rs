// Immutable readers, per-key nonblocking writer, staged publication and integrity.
// Disk space and the byte budget are checked before extending a staged file.
use super::{catalog, metrics};
use anyhow::{Context, Result, ensure};
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Seek, SeekFrom, Write},
    os::unix::fs::MetadataExt,
    path::{Path, PathBuf},
};

pub type Hash = [u8; 32];
pub fn digest(data: &[u8]) -> Hash {
    Sha256::digest(data).into()
}
pub fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|n| format!("{n:02x}")).collect()
}
thread_local! {static BUDGET:std::cell::Cell<u64>=const{std::cell::Cell::new(0)};}
pub fn set_budget(bytes: u64) {
    BUDGET.set(bytes);
}

// Serialize growth across jobs sharing a root. Reserve in the file itself,
// including unfinished generations. The writer lock guards stale .part cleanup.
fn reserve(file: &File, root: &Path, next: u64, limit: u64) -> Result<u64> {
    use std::os::fd::AsRawFd;
    let lock = File::options()
        .write(true)
        .create(true)
        .truncate(false)
        .open(root.join(".allocation.lock"))?;
    lock.lock()?;
    let mut used = 0u64;
    for dir in ["tables", "pairs", "angular", "order"] {
        let path = root.join(dir);
        if !path.exists() {
            continue;
        }
        ensure!(!path.is_symlink(), "unsafe cache directory");
        for entry in fs::read_dir(path)? {
            let meta = entry?.metadata()?;
            if meta.is_file() {
                used = used
                    .checked_add(meta.len().max(meta.blocks().saturating_mul(512)))
                    .context("cache size overflow")?;
            }
        }
    }
    let old = file.metadata()?.len();
    let mut info = std::mem::MaybeUninit::<libc::statvfs>::uninit();
    ensure!(
        unsafe { libc::fstatvfs(file.as_raw_fd(), info.as_mut_ptr()) } == 0,
        "cannot observe disk space"
    );
    let info = unsafe { info.assume_init() };
    let free = info.f_bavail.saturating_mul(info.f_frsize);
    let unit = info.f_frsize.max(1);
    let available = BUDGET.get().saturating_sub(used).min(free) / unit * unit;
    metrics::reservation(used, free);

    let reserved = next
        .next_multiple_of(1024 * 1024)
        .min(limit)
        .min(old.saturating_add(available));
    ensure!(reserved >= next, "persistent root over budget");
    // posix_fallocate refuses a short reservation before numerical output is published.
    let code =
        unsafe { libc::posix_fallocate(file.as_raw_fd(), old as i64, (reserved - old) as i64) };
    ensure!(
        code == 0,
        "cannot reserve optional storage: {}",
        std::io::Error::from_raw_os_error(code)
    );
    Ok(reserved)
}

#[derive(PartialEq, Eq)]
pub struct Stamp(u64, u64, u64, i64, i64, i64, i64);
pub fn stamp(m: fs::Metadata) -> Stamp {
    Stamp(
        m.dev(),
        m.ino(),
        m.len(),
        m.mtime(),
        m.mtime_nsec(),
        m.ctime(),
        m.ctime_nsec(),
    )
}
pub struct Pin {
    pub path: PathBuf,
    pub file: File,
    before: Stamp,
}
impl Pin {
    pub fn open(path: &Path) -> Result<Self> {
        let file = File::open(path)?;
        let m = file.metadata()?;
        ensure!(m.is_file(), "not a regular file");
        Ok(Self {
            path: path.to_owned(),
            file,
            before: stamp(m),
        })
    }
    pub fn check(&self) -> Result<()> {
        ensure!(
            self.before == stamp(self.file.metadata()?)
                && self.before == stamp(fs::metadata(&self.path)?),
            "source replaced or changed: {}",
            self.path.display()
        );
        Ok(())
    }
}
const HEAD: u64 = 80;
const PAGE: usize = 256 * 1024;
pub struct Snapshot {
    pub pin: Pin,
    pub len: u64,
    pos: u64,
    hashes: Vec<Hash>,
    page: u64,
    buf: Vec<u8>,
}
impl Snapshot {
    pub fn open(path: &Path, key: Hash) -> Result<Self> {
        let receipt = if path.extension().is_some_and(|x| x == "ci-proof") {
            None
        } else {
            Some(catalog::lookup(path).context("unpublished cache object")?)
        };
        let path = receipt.as_ref().map_or(path, |r| r.0.as_path());
        ensure!(
            !path.is_symlink() && !path.parent().unwrap().is_symlink(),
            "unsafe snapshot"
        );
        let mut pin = Pin::open(path)?;
        let size = pin.file.metadata()?.len();
        let mut b = [0; HEAD as usize];
        pin.file.read_exact(&mut b)?;
        let paged = &b[..8] == b"CI-INV02";
        ensure!(
            (paged || &b[..8] == b"CI-INV01") && b[8..40] == key,
            "invalid cache identity"
        );
        if let Some((_, total, h)) = receipt {
            ensure!(total == size && h == hex(&b[48..]), "catalog mismatch");
        }
        let len = u64::from_le_bytes(b[40..48].try_into()?);
        let trailer = if paged {
            len.div_ceil(PAGE as u64) * 32
        } else {
            0
        };
        ensure!(
            len.checked_add(HEAD + trailer) == Some(size)
                && trailer <= metrics::buffer() as u64 / 4,
            "invalid size or insufficient page budget"
        );
        let mut hashes = Vec::new();
        if paged {
            pin.file.seek(SeekFrom::Start(HEAD + len))?;
            let mut table = vec![0; trailer as usize];
            pin.file.read_exact(&mut table)?;
            ensure!(digest(&table) == b[48..], "corrupt digest directory");
            hashes = table
                .chunks_exact(32)
                .map(|x| x.try_into().unwrap())
                .collect();
        } else {
            let mut h = Sha256::new();
            std::io::copy(&mut pin.file, &mut h)?;
            ensure!(h.finalize()[..] == b[48..], "cache digest mismatch");
            metrics::add(0, len);
        }
        pin.check()?;
        Ok(Self {
            pin,
            len,
            pos: 0,
            hashes,
            page: u64::MAX,
            buf: Vec::new(),
        })
    }
    pub fn tell(&self) -> u64 {
        self.pos
    }
    pub fn seek(&mut self, pos: u64) -> Result<()> {
        ensure!(pos <= self.len, "out of range cache seek");
        self.pos = pos;
        Ok(())
    }
    pub fn read(&mut self, mut out: &mut [u8]) -> Result<()> {
        ensure!(
            out.len() as u64 <= self.len - self.pos,
            "short cache record"
        );
        while !out.is_empty() {
            let page = self.pos / PAGE as u64;
            let off = (self.pos % PAGE as u64) as usize;
            if self.page != page {
                let base = page * PAGE as u64;
                self.pin.file.seek(SeekFrom::Start(HEAD + base))?;
                self.buf
                    .resize((self.len - base).min(PAGE as u64) as usize, 0);
                self.pin.file.read_exact(&mut self.buf)?;
                metrics::add(2, 1);
                if !self.hashes.is_empty() {
                    ensure!(
                        digest(&self.buf) == self.hashes[page as usize],
                        "changed cache page"
                    );
                    metrics::add(0, self.buf.len() as u64);
                }
                self.page = page;
            }
            let take = out.len().min(self.buf.len() - off);
            out[..take].copy_from_slice(&self.buf[off..off + take]);
            self.pos += take as u64;
            out = &mut out[take..];
        }
        Ok(())
    }
    pub fn done(&mut self) -> Result<()> {
        ensure!(self.pos == self.len, "unconsumed cache bytes");
        self.pin.check()
    }
}
pub struct Sink {
    _lock: File,
    path: PathBuf,
    part: PathBuf,
    out: BufWriter<File>,
    key: Hash,
    h: Sha256,
    pending: usize,
    hashes: Option<Vec<u8>>,
    sealed: bool,
    written: u64,
    reserved: u64,
    limit: u64,
}
impl Sink {
    pub fn is_empty(&self) -> bool {
        self.written == HEAD
    }
    pub fn cancel_empty(mut self) {
        self.sealed = true;
    }
    pub fn matches(&self, k: Hash) -> bool {
        self.key == k
    }
    pub fn remaining(&self) -> u64 {
        self.limit - self.written
    }
    pub fn new(path: &Path, key: Hash, limit: u64) -> Result<Self> {
        ensure!(limit >= HEAD, "no write budget");
        let parent = path.parent().context("cache root missing")?;
        fs::create_dir_all(parent)?;
        ensure!(
            !parent.is_symlink() && !path.with_added_extension("lock").is_symlink(),
            "unsafe staging path"
        );
        let lock = File::options()
            .create(true)
            .truncate(false)
            .write(true)
            .open(path.with_added_extension("lock"))?;
        lock.try_lock()
            .map_err(|_| anyhow::anyhow!("writer busy"))?;
        let part = path.with_added_extension("part");
        if part.exists() {
            fs::remove_file(&part)?;
        }
        let mut out = BufWriter::new(File::create_new(&part)?);
        let reserved = if path.extension().is_some_and(|x| x == "ci-proof") {
            u64::MAX
        } else {
            0
        };
        out.write_all(&[0; HEAD as usize])?;
        Ok(Self {
            _lock: lock,
            path: path.to_owned(),
            part,
            out,
            key,
            h: Sha256::new(),
            pending: 0,
            hashes: matches!(
                parent.file_name().and_then(|v| v.to_str()),
                Some("angular" | "order")
            )
            .then(Vec::new)
            .filter(|_| reserved == 0),
            sealed: false,
            written: HEAD,
            reserved,
            limit,
        })
    }
    pub fn put(&mut self, b: &[u8]) -> Result<()> {
        let next = self
            .written
            .checked_add(b.len() as u64)
            .context("length overflow")?;
        ensure!(next <= self.limit, "shared_cache_max_bytes exceeded");
        if next > self.reserved {
            let root = self
                .path
                .parent()
                .and_then(Path::parent)
                .context("invalid root")?;
            self.reserved = reserve(self.out.get_ref(), root, next, self.limit)?;
        }
        self.out.write_all(b)?;
        if let Some(dir) = self.hashes.as_mut() {
            let mut bytes = b;
            while !bytes.is_empty() {
                let take = bytes.len().min(PAGE - self.pending);
                self.h.update(&bytes[..take]);
                self.pending += take;
                bytes = &bytes[take..];
                if self.pending == PAGE {
                    ensure!(
                        dir.len() + 32 <= metrics::buffer() / 4,
                        "page directory budget"
                    );
                    dir.extend_from_slice(&self.h.finalize_reset());
                    self.pending = 0;
                }
            }
        } else {
            self.h.update(b);
        }
        self.written = next;
        Ok(())
    }
    pub fn finish(mut self) -> Result<()> {
        let payload = self.written - HEAD;
        let paged = self.hashes.is_some();
        if let Some(mut hashes) = self.hashes.take() {
            if self.pending > 0 {
                hashes.extend_from_slice(&self.h.finalize_reset());
            }
            self.put(&hashes)?;
        }
        let checksum: Hash = self.h.clone().finalize().into();
        self.out.flush()?;
        self.out.get_ref().set_len(self.written)?;
        self.out.rewind()?;
        self.out
            .write_all(if paged { b"CI-INV02" } else { b"CI-INV01" })?;
        self.out.write_all(&self.key)?;
        self.out.write_all(&payload.to_le_bytes())?;
        self.out.write_all(&checksum)?;
        self.out.flush()?;
        ensure!(
            self.out.get_ref().metadata()?.len() == self.written,
            "short staged file"
        );
        self.out.get_ref().sync_all()?;
        if self.reserved == u64::MAX {
            fs::rename(&self.part, &self.path)?;
        } else {
            catalog::stage(&self.path, &self.part, self.written, checksum)?;
        }
        self.sealed = true;
        eprintln!("CI sealed bytes={} {}", self.written, self.path.display());
        Ok(())
    }
}
impl Drop for Sink {
    fn drop(&mut self) {
        if !self.sealed && self.reserved != u64::MAX {
            catalog::fail();
        }
        let _ = fs::remove_file(&self.part);
    }
}
pub fn optional<T>(r: Result<T>) -> Option<T> {
    match r {
        Ok(x) => Some(x),
        Err(e) => {
            eprintln!("CI optional cache skipped: {e:#}");
            None
        }
    }
}
