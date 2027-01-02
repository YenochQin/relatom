// Each process pins one view. The commit lock serializes only the final merge.
// Readers and writers share a maintenance lease, so pruning never races a job.
use super::files::{Hash, digest, hex};
use super::{disk, resources::Grant};
use anyhow::{Context, Result, ensure};
use std::{
    cell::RefCell,
    collections::BTreeMap,
    fs::{self, File},
    io::{Read, Write},
    path::{Path, PathBuf},
};
type Entries = BTreeMap<String, (String, u64, String)>;
#[derive(Default)]
struct Batch {
    root: PathBuf,
    generation: String,
    rank: i32,
    ranks: i32,
    writable: bool,
    failed: bool,
    view: Entries,
    staged: Entries,
    _claim: Option<disk::Claim>,
    _workspace: Grant,
    _lease: Option<File>,
}
thread_local! {static ACTIVE:RefCell<Batch>=RefCell::new(Batch::default());}
fn lock(path: &Path) -> Result<File> {
    ensure!(!path.is_symlink(), "unsafe cache lock");
    Ok(File::options()
        .create(true)
        .truncate(false)
        .read(true)
        .write(true)
        .open(path)?)
}
fn read(path: &Path) -> Result<Entries> {
    ensure!(
        !path.is_symlink() && path.metadata()?.len() <= 64 << 20,
        "invalid catalog"
    );
    let bytes = fs::read(path)?;
    ensure!(
        bytes.len() >= 32 && digest(&bytes[32..]) == bytes[..32],
        "bad catalog digest"
    );
    let items: Entries = serde_json::from_slice(&bytes[32..])?;
    for (name, (file, _, sig)) in &items {
        let (dir, key) = name.split_once('/').context("bad object path")?;
        let (token, object) = file
            .strip_prefix(&format!("{dir}/"))
            .and_then(|x| x.split_once('-'))
            .context("invalid generation")?;
        let valid = |s: &str| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit());
        let suffix = if dir == "order" { ".ci-order" } else { ".bin" };
        ensure!(
            matches!(dir, "pairs" | "angular" | "tables" | "order")
                && valid(token)
                && valid(sig)
                && key.strip_suffix(suffix).is_some_and(valid)
                && object == key,
            "invalid object name"
        );
    }
    Ok(items)
}
fn current(root: &Path) -> Result<Entries> {
    let path = root.join("CURRENT");
    if !path.try_exists()? {
        return Ok(Entries::new());
    }
    read(&path)
}
fn write(path: &Path, items: &Entries) -> Result<()> {
    let bytes = serde_json::to_vec(items)?;
    ensure!(bytes.len() + 32 <= 64 << 20, "catalog too large");
    let root = path
        .parent()
        .and_then(Path::parent)
        .context("missing root")?;
    disk::check_metadata(root, root, (32 + bytes.len()) as u64)?;
    let part = path.with_added_extension("part");
    let mut file = File::create_new(&part)?;
    file.write_all(&digest(&bytes))?;
    file.write_all(&bytes)?;
    file.sync_all()?;
    fs::rename(part, path)?;
    File::open(path.parent().unwrap())?.sync_all()?;
    Ok(())
}
pub fn start(root: &Path, rank: i32, ranks: i32, identity: &[u8], writable: bool) -> Result<()> {
    ACTIVE.with_borrow_mut(|s| *s = Batch::default());
    if writable {
        fs::create_dir_all(root.join("stage"))?;
    }
    let path = root.join(".lease");
    if !writable && !path.exists() {
        return Ok(());
    }
    ensure!(
        !root.is_symlink() && !path.is_symlink() && !root.join("stage").is_symlink(),
        "unsafe cache root"
    );
    let lease = if writable {
        lock(&path)?
    } else {
        File::open(path)?
    };
    lease
        .try_lock_shared()
        .map_err(|_| anyhow::anyhow!("cache maintenance"))?;
    let mut token = digest(identity);
    if writable && ranks == 1 {
        File::open("/dev/urandom")?.read_exact(&mut token)?;
    }
    let estimate = |path: &Path| -> Result<usize> {
        if !path.try_exists()? {
            return Ok(0);
        }
        let len = path.metadata()?.len();
        ensure!(len <= 64 << 20, "oversized catalog");
        Ok(len as usize * 6)
    };
    let _workspace = Grant::new(estimate(&root.join("CURRENT"))? + 65536)?;
    let _claim = if writable {
        Some(disk::Claim::open(root, &hex(&token), rank, ranks)?)
    } else {
        None
    };
    let mut view = current(root)?;
    // A missing sibling invalidates its entire still-live transaction.
    let mut incomplete = std::collections::BTreeSet::new();
    let generation_of = |file: &str| file.split_once('/').unwrap().1[..64].to_owned();
    for (name, _, _) in view.values() {
        let path = root.join(name);
        if path.is_symlink() || !path.is_file() {
            incomplete.insert(generation_of(name));
        }
    }
    if !incomplete.is_empty() {
        eprintln!("CI rejected {} incomplete generations", incomplete.len());
        view.retain(|_, (name, _, _)| !incomplete.contains(&generation_of(name)));
    }
    let batch = Batch {
        root: root.into(),
        rank,
        ranks,
        generation: hex(&token),
        view,
        writable,
        _claim,
        _workspace,
        _lease: Some(lease),
        ..Default::default()
    };
    ACTIVE.with_borrow_mut(|s| *s = batch);
    Ok(())
}
fn name(path: &Path) -> String {
    format!(
        "{}/{}",
        path.parent()
            .unwrap()
            .file_name()
            .unwrap()
            .to_string_lossy(),
        path.file_name().unwrap().to_string_lossy()
    )
}
pub fn lookup(path: &Path) -> Option<(PathBuf, u64, String)> {
    ACTIVE.with_borrow(|s| {
        s.view
            .get(&name(path))
            .map(|(p, len, h)| (s.root.join(p), *len, h.clone()))
    })
}
pub fn fail() {
    ACTIVE.with_borrow_mut(|s| s.failed = true);
}
pub fn stage(path: &Path, part: &Path, len: u64, hash: Hash) -> Result<()> {
    ACTIVE.with_borrow_mut(|s| {
        ensure!(s.writable && !s.failed, "inactive batch");
        let dest = path.with_file_name(format!(
            "{}-{}",
            s.generation,
            path.file_name().unwrap().to_string_lossy()
        ));
        ensure!(!dest.try_exists()?, "generation collision");
        fs::rename(part, &dest)?;
        File::open(dest.parent().unwrap())?.sync_all()?;
        s.staged.insert(name(path), (name(&dest), len, hex(&hash)));
        Ok(())
    })
}
impl Batch {
    fn ticket(&self, rank: i32) -> PathBuf {
        self.root
            .join("stage")
            .join(format!("{}.{rank}", self.generation))
    }
}
pub fn prepare() -> Result<()> {
    ACTIVE.with_borrow(|s| {
        if !s.writable {
            return Ok(());
        }
        ensure!(!s.failed, "incomplete rank batch");
        write(&s.ticket(s.rank), &s.staged)
    })
}
pub fn commit() -> Result<()> {
    ACTIVE.with_borrow(|s| {
        if !s.writable || s.rank != 0 {
            return Ok(());
        }
        let guard = lock(&s.root.join(".commit.lock"))?;
        guard.lock()?;
        let now = s.root.join("CURRENT");
        let mut merge = Grant::new(if now.exists() {
            usize::try_from(now.metadata()?.len())?.saturating_mul(6)
        } else {
            0
        })?;
        let mut entries = current(&s.root)?;
        let mut added = 0;
        for r in 0..s.ranks {
            let bytes = usize::try_from(s.ticket(r).metadata()?.len())?;
            merge.resize(merge.bytes().saturating_add(bytes.saturating_mul(6)))?;
            for (key, item) in read(&s.ticket(r))? {
                let path = s.root.join(&item.0);
                ensure!(
                    item.0
                        == format!(
                            "{}/{}-{}",
                            key.split_once('/').unwrap().0,
                            s.generation,
                            key.split_once('/').unwrap().1
                        )
                        && !path.is_symlink()
                        && path.metadata()?.len() == item.1,
                    "incomplete generation"
                );
                entries.insert(key, item);
                added += 1;
            }
        }
        if added != 0 {
            let staged = s.root.join("stage").join(format!("{}.ready", s.generation));
            write(&staged, &entries)?;
            fs::rename(staged, s.root.join("CURRENT"))?;
            File::open(&s.root)?.sync_all()?;
            eprintln!(
                "CI commit generation={} ranks={} objects={added}",
                s.generation, s.ranks
            );
        }
        for r in 0..s.ranks {
            let _ = fs::remove_file(s.ticket(r));
        }
        Ok(())
    })
}

pub fn identity() -> Hash {
    ACTIVE.with_borrow(|s| {
        if s.view.is_empty() {
            [0; 32]
        } else {
            digest(&serde_json::to_vec(&s.view).unwrap())
        }
    })
}

pub fn release() {
    ACTIVE.with_borrow_mut(|s| *s = Batch::default());
}
