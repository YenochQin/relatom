// Cooperating jobs under the same root advertise outstanding mandatory
// storage with a locked file per rank. Replicas of one job count once.
use super::metrics;
use anyhow::{Context, Result, ensure};
use std::{
    cell::Cell,
    collections::BTreeMap,
    fs::{self, File},
    io::{Read, Write},
    os::fd::AsRawFd,
    os::unix::fs::MetadataExt,
    path::{Path, PathBuf},
};
thread_local! {
    static BUDGET:Cell<u64>=const{Cell::new(0)};
    static NATIVE:Cell<u64>=const{Cell::new(0)};
    static GUARD:Cell<u64>=const{Cell::new(0)};
}
pub fn same_device(root: &Path, target: &Path, estimate: u64) -> u64 {
    let existing = root.ancestors().find_map(|p| p.metadata().ok());
    match (existing, target.metadata()) {
        (Some(a), Ok(b)) if a.dev() != b.dev() => 0,
        _ => estimate,
    }
}
pub fn configure(limit: u64, native: u64) {
    BUDGET.set(limit);
    let margin = std::env::var("RELATOM_CI_DISK_RESERVE_BYTES")
        .map_or(0, |s| s.parse::<u64>().unwrap_or(u64::MAX));
    NATIVE.set(native.saturating_add(margin));
    GUARD.set(0);
}
pub fn guard() -> u64 {
    GUARD.get()
}
fn lock(root: &Path) -> Result<File> {
    let path = root.join(".allocation.lock");
    ensure!(!path.is_symlink(), "unsafe allocation lock");
    let file = File::options()
        .write(true)
        .create(true)
        .truncate(false)
        .open(path)?;
    file.lock()?;
    Ok(file)
}
pub struct Claim {
    path: PathBuf,
    _file: File,
}
impl Drop for Claim {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}
impl Claim {
    pub fn open(root: &Path, token: &str, rank: i32, ranks: i32) -> Result<Self> {
        let _lock = lock(root)?;
        let path = root.join("stage").join(format!("{token}.{rank}.reserve"));
        let mut file = File::create_new(&path)?;
        file.try_lock()?;
        let current = root.join("CURRENT");
        let manifest = if current.try_exists()? {
            current.metadata()?.len()
        } else {
            0
        };
        // One receipt and its directory blocks per rank, plus the next
        // catalog and the worst-case names of all produced objects.
        let metadata = manifest
            .saturating_add(16384u64.saturating_mul(ranks as u64))
            .saturating_add(16384);
        writeln!(file, "{} {}", NATIVE.get(), metadata)?;
        let claim = Self { path, _file: file };
        room(root, &claim._file, 0)?;
        Ok(claim)
    }
}
fn charge(m: &fs::Metadata) -> u64 {
    m.len().max(m.blocks().saturating_mul(512))
}
fn room(root: &Path, file: &File, next: u64) -> Result<u64> {
    let mut used = 0u64;
    let mut claims = BTreeMap::<String, (u64, u64)>::new();
    let device = file.metadata()?.dev();
    ensure!(device == root.metadata()?.dev(), "split cache filesystems");
    for dir in ["tables", "pairs", "angular", "order", "stage"] {
        let path = root.join(dir);
        if !path.try_exists()? {
            continue;
        }
        ensure!(
            !path.is_symlink() && path.metadata()?.dev() == device,
            "unsafe cache directory"
        );
        for item in fs::read_dir(path)? {
            let entry = item?;
            let p = entry.path();
            let m = match entry.metadata() {
                Ok(x) => x,
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
                Err(e) => return Err(e.into()),
            };
            ensure!(m.is_file(), "unexpected cache entry");
            used = used.saturating_add(charge(&m));
            if dir != "stage" || !p.extension().is_some_and(|x| x == "reserve") {
                continue;
            }
            let mut f = match File::open(&p) {
                Ok(f) => f,
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
                Err(e) => return Err(e.into()),
            };
            match f.try_lock() {
                Ok(()) => continue, // no owner, safe to ignore the stale claim
                Err(std::fs::TryLockError::WouldBlock) => {}
                Err(e) => return Err(e.into()),
            }
            ensure!(m.len() <= 128, "invalid allocation claim");
            let mut record = String::new();
            f.read_to_string(&mut record)?;
            let (native, meta) = record
                .trim()
                .split_once(' ')
                .context("bad allocation claim")?;
            let token = entry
                .file_name()
                .to_string_lossy()
                .split('.')
                .next()
                .unwrap()
                .to_owned();
            let item = claims.entry(token).or_default();
            item.0 = item.0.max(native.parse()?);
            item.1 = item.1.max(meta.parse()?);
        }
    }
    for name in ["CURRENT", ".lease", ".allocation.lock", ".commit.lock"] {
        let p = root.join(name);
        if p.try_exists()? {
            used = used.saturating_add(charge(&p.metadata()?));
        }
    }
    let mut native = 0u64;
    let mut meta = 0u64;
    for (a, b) in claims.values() {
        native = native.saturating_add(*a);
        meta = meta.saturating_add(*b);
    }
    let mut info = std::mem::MaybeUninit::<libc::statvfs>::uninit();
    ensure!(
        unsafe { libc::fstatvfs(file.as_raw_fd(), info.as_mut_ptr()) } == 0,
        "cannot observe disk space"
    );
    let info = unsafe { info.assume_init() };
    let unit = info.f_frsize.max(1);
    let free = info.f_bavail.saturating_mul(unit);
    metrics::reservation(used, free);
    let guard = native.saturating_add(meta);
    GUARD.set(guard);
    let capacity = BUDGET
        .get()
        .saturating_sub(used.saturating_add(meta))
        .min(free.saturating_sub(guard))
        / unit
        * unit;
    ensure!(
        free > guard && capacity >= next.max(1),
        "CI disk budget: allocated={used} free={free} reserve={guard} request={next}"
    );
    Ok(capacity)
}
pub fn reserve(file: &File, root: &Path, next: u64, limit: u64) -> Result<u64> {
    let _lock = lock(root)?;
    let old = file.metadata()?.len();
    let capacity = room(root, file, next.saturating_sub(old))?;
    let reserved = next
        .next_multiple_of(1024 * 1024)
        .min(limit)
        .min(old.saturating_add(capacity));
    ensure!(
        reserved >= next && reserved <= i64::MAX as u64,
        "persistent root over budget"
    );
    let code =
        unsafe { libc::posix_fallocate(file.as_raw_fd(), old as i64, (reserved - old) as i64) };
    ensure!(
        code == 0,
        "cannot reserve optional storage: {}",
        std::io::Error::from_raw_os_error(code)
    );
    Ok(reserved)
}
pub fn check_metadata(root: &Path, path: &Path, size: u64) -> Result<()> {
    let _lock = lock(root)?;
    let file = File::open(path)?;
    room(root, &file, size)?;
    Ok(())
}
