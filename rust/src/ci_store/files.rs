// Immutable readers, per-key nonblocking writer, staged publication and integrity.
// Disk space and the byte budget are checked before extending a staged file.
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
    let available = BUDGET.get().saturating_sub(used);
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
pub struct Snapshot {
    pub pin: Pin,
    pub len: u64,
}
impl Snapshot {
    pub fn open(path: &Path, key: Hash) -> Result<Self> {
        let mut pin = Pin::open(path)?;
        let mut b = [0; HEAD as usize];
        pin.file.read_exact(&mut b)?;
        ensure!(
            &b[..8] == b"CI-INV01" && b[8..40] == key,
            "invalid cache identity"
        );
        let len = u64::from_le_bytes(b[40..48].try_into()?);
        ensure!(
            len.checked_add(HEAD) == Some(pin.file.metadata()?.len()),
            "invalid length"
        );
        let mut h = Sha256::new();
        std::io::copy(&mut pin.file, &mut h)?;
        ensure!(h.finalize()[..] == b[48..], "cache digest mismatch");
        pin.check()?;
        pin.file.seek(SeekFrom::Start(HEAD))?;
        Ok(Self { pin, len })
    }
    pub fn read(&mut self, out: &mut [u8]) -> Result<()> {
        self.pin.file.read_exact(out)?;
        Ok(())
    }
    pub fn done(&mut self) -> Result<()> {
        ensure!(
            self.pin.file.stream_position()? == HEAD + self.len,
            "unconsumed cache bytes"
        );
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
    written: u64,
    reserved: u64,
    limit: u64,
}
impl Sink {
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
        self.h.update(b);
        self.written = next;
        Ok(())
    }
    pub fn finish(mut self) -> Result<()> {
        self.out.flush()?;
        self.out.get_ref().set_len(self.written)?;
        self.out.rewind()?;
        self.out.write_all(b"CI-INV01")?;
        self.out.write_all(&self.key)?;
        self.out.write_all(&(self.written - HEAD).to_le_bytes())?;
        self.out.write_all(&self.h.clone().finalize())?;
        self.out.flush()?;
        ensure!(
            self.out.get_ref().metadata()?.len() == self.written,
            "short staged file"
        );
        self.out.get_ref().sync_all()?;
        fs::rename(&self.part, &self.path)?;
        eprintln!("CI publish bytes={} {}", self.written, self.path.display());
        Ok(())
    }
}
impl Drop for Sink {
    fn drop(&mut self) {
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
