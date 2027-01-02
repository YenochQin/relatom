// One process-local session. No CI state is shared between ranks in memory.
// Every input is opened read-only; only complete, independently keyed objects
// can be published. ABI callers own the argument buffers for each call.
mod angular;
mod catalog;
mod disk;
mod proof;
mod resources;
use resources::Grant;
mod files;
mod metrics;
mod pairs;
use angular::{Angular, Producer, i32at};
use anyhow::{Context, Result, ensure};
use files::*;
use sha2::{Digest, Sha256};
use std::{
    cell::RefCell,
    collections::HashMap,
    ffi::{CStr, c_char},
    path::{Path, PathBuf},
    slice,
};

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Term {
    l: [i32; 6],
    v: f64,
}
#[repr(C)]
struct Action {
    v: f64,
    col: i32,
    pad: i32,
}
#[derive(Default)]
struct Row {
    t: HashMap<i32, Term>,
    v: HashMap<i32, Vec<Term>>,
    scalar: bool,
    ordered: bool,
    terms: HashMap<(i32, i32), Vec<Term>>,
    actions: Vec<Action>,
    mapped_actions: Vec<Action>,
    raw: Vec<u8>,
    mask: i32,
    prefix: i32,
    mapped: bool,
    singleton: HashMap<i32, Term>,
    terms_space: Grant,
    index_space: Grant,
    directory: Vec<(i32, i32, u64, usize)>,
    end: u64,
}
impl Row {
    fn charge_terms(&mut self, n: usize) -> bool {
        let wanted = (512 * n).next_multiple_of(16384);
        wanted <= self.terms_space.bytes() || self.terms_space.resize(wanted).is_ok()
    }
    fn charge_index(&mut self, n: usize) -> bool {
        let wanted = (320 * n).next_multiple_of(16384);
        wanted <= self.index_space.bytes() || self.index_space.resize(wanted).is_ok()
    }
    fn needs(&self, j: i32) -> bool {
        if self.mapped {
            return self.mapped_actions.is_empty()
                || self
                    .mapped_actions
                    .binary_search_by_key(&j, |x| x.col.abs())
                    .ok()
                    .is_some_and(|k| self.mapped_actions[k].col < 0);
        }
        j > self.prefix
            && (self.actions.is_empty()
                || self
                    .actions
                    .binary_search_by_key(&j, |a| a.col.abs())
                    .ok()
                    .is_some_and(|i| self.actions[i].col < 0))
    }
    fn clear_angular(&mut self) {
        self.singleton = HashMap::new();
        self.t = HashMap::new();
        self.v = HashMap::new();
    }
    fn load(&mut self, src: &mut Snapshot, kind: i32, ket: i32, nw: i32) -> Result<()> {
        let Ok(i) = self
            .directory
            .binary_search_by_key(&(ket, kind), |x| (x.0, x.1))
        else {
            return Ok(());
        };
        let (_, _, at, count) = self.directory[i];
        ensure!(count <= metrics::buffer() / 64, "raw group too large");
        src.seek(at)?;
        self.terms.clear();
        let terms = self.terms.entry((kind, ket)).or_default();
        for _ in 0..count {
            let mut b = [0; 32];
            src.read(&mut b)?;
            let l = std::array::from_fn(|k| i32at(&b, 4 * k));
            let v = f64::from_le_bytes(b[24..].try_into()?);
            ensure!(
                matches!((kind,l[5]),(1,9)|(2,0)|(4,-6..=-1|1..=6))
                    && v.is_finite()
                    && v.abs() > 1e-12
                    && l[..if kind == 1 { 2 } else { 4 }]
                        .iter()
                        .all(|a| (1..=nw).contains(a)),
                "invalid raw group"
            );
            terms.push(Term { l, v });
        }
        metrics::add(3, count as u64);
        src.seek(self.end)?;
        Ok(())
    }
}
#[derive(Default)]
struct Store {
    root: PathBuf,
    physical: Hash,
    radial_keys: [Hash; 9],
    angular: Option<Angular>,
    mapped: Option<angular::Mapped>,
    rank: i32,
    nw: i32,
    pairs: Option<Snapshot>,
    shards: Vec<Option<pairs::Shard>>,
    mapped_hits: u64,
    last_block: i32,
    shell_mask: Hash,
    breit: bool,
    pair_out: Option<Sink>,
    raw: Option<Snapshot>,
    raw_out: Option<Sink>,
    row: Row,
    budget: u64,
    radial: bool,
    radial_in: HashMap<i32, Snapshot>,
    radial_grants: [Grant; 9],
    pair_space: Grant,
    directory_space: Grant,
    operand_space: Grant,
    write_space: Grant,
    radial_out: Vec<Sink>,
    hits: [u64; 5],
    loaded: [u64; 4],
}
thread_local! {
    static WRITER:RefCell<Option<Producer>>=const{RefCell::new(None)};
    static STORE:RefCell<Store>=RefCell::new(Store::default());
}
fn guarded(f: impl FnOnce() -> Result<i32>) -> i32 {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(Ok(x)) => x,
        Ok(Err(e)) => {
            eprintln!("CI reuse: {e:#}");
            -1
        }
        Err(_) => {
            eprintln!("CI reuse invalid input");
            -1
        }
    }
}
unsafe fn text<'a>(p: *const c_char) -> Result<&'a str> {
    Ok(unsafe { CStr::from_ptr(p) }.to_str()?)
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_order_begin(
    path: *const c_char,
    root: *const c_char,
    header: *const u8,
    limit: i64,
    ranks: i32,
    room: i64,
) -> i32 {
    guarded(|| {
        let src = unsafe { slice::from_raw_parts(header, 184) };
        metrics::set_room(room, i32at(src, 88));
        let limit = if metrics::buffer() < 1024 * 1024 {
            0
        } else {
            limit
        };

        let root_path = Path::new(unsafe { text(root)? });
        // Keep headroom for the primary shard set and its receipts on the same device.
        let n = angular::u64at(src, 120);
        let estimate = n
            .saturating_mul(n.saturating_add(1))
            .saturating_mul(16)
            .saturating_add((ranks as u64).saturating_mul(2 << 20));
        let main = Path::new(unsafe { text(path)? })
            .parent()
            .unwrap_or(Path::new("."));
        disk::configure(limit as u64, disk::same_device(root_path, main, estimate));
        let ready = optional(catalog::start(
            root_path,
            i32at(src, 88),
            ranks,
            &src[..88]
                .iter()
                .chain(&src[92..112])
                .copied()
                .collect::<Vec<_>>(),
            limit > 0,
        ))
        .is_some();
        let writer = Producer::start(
            unsafe { text(path)? }.into(),
            Path::new(unsafe { text(root)? }),
            if ready {
                limit as u64 / ranks as u64
            } else {
                0
            },
            src,
        );
        let active = writer.order.is_some();
        WRITER.with(|s| *s.borrow_mut() = Some(writer));
        Ok(active as i32)
    })
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_order_bytes(offset: i64, bytes: *const u8, n: i64) {
    if offset < 0 || n <= 0 || offset.checked_add(n).is_none() {
        return;
    }
    WRITER.with_borrow_mut(|slot| {
        if let Some(w) = slot {
            w.proof.observe(offset as u64, unsafe {
                slice::from_raw_parts(bytes, n as usize)
            });
        }
    })
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_order_event(
    block: i32,
    bra: i32,
    ket: i32,
    p: *const i32,
    count: i32,
    v: f64,
) -> i32 {
    guarded(|| {
        WRITER.with_borrow_mut(|slot| {
            let w = slot.as_mut().context("missing order writer")?;
            if ket < 0 {
                if let Err(e) = w.inherit(block, bra, unsafe {
                    slice::from_raw_parts(p, count as usize)
                }) {
                    eprintln!("CI prefix order unavailable: {e:#}");
                    w.order = None;
                }
            } else {
                let mut b = [0u8; 28];
                for (k, n) in [block, bra, ket].into_iter().enumerate() {
                    b[4 * k..4 * k + 4].copy_from_slice(&n.to_le_bytes());
                }
                if ket > 0 {
                    let labels = unsafe { slice::from_raw_parts(p, 5) };
                    for j in 0..5 {
                        b[12 + j] = u8::try_from(labels[j])?;
                    }
                    if labels[4] == 0 && labels[0] == labels[2] && labels[1] == labels[3] {
                        b[17] = 1;
                        b[20..].copy_from_slice(&v.to_le_bytes());
                    }
                }
                w.push(&b);
            }
            Ok(w.order.is_some() as i32)
        })
    })
}
#[unsafe(no_mangle)]
extern "C" fn ci_order_finish() -> i32 {
    guarded(|| {
        WRITER.with_borrow_mut(|w| {
            let producer = w.take().context("missing order publication")?;
            producer.seal()?;
            optional(catalog::prepare());
            Ok(0)
        })
    })
}

#[unsafe(no_mangle)]
extern "C" fn ci_batch_commit() {
    optional(catalog::commit());
    catalog::release();
    STORE.with_borrow_mut(|s| *s = Store::default());
    if std::env::var_os("RELATOM_CI_METRICS").is_some() {
        use std::io::Write;
        let _ = std::io::stderr()
            .write_all(format!("CI_WORKSPACE {}\n", resources::report()).as_bytes());
    }
}
fn key(parts: &[&[u8]]) -> Hash {
    let mut h = Sha256::new();
    h.update(b"CI-INV01-Final-2");
    for p in parts {
        h.update((p.len() as u64).to_le_bytes());
        h.update(p);
    }
    h.finalize().into()
}
fn cache(root: &Path, prefix: &str, key: Hash, limit: u64) -> (Option<Snapshot>, Option<Sink>) {
    let path = root.join(prefix).join(format!("{}.bin", hex(&key)));
    if catalog::lookup(&path).is_some() {
        match Snapshot::open(&path, key) {
            Ok(s) => {
                eprintln!("CI verified {prefix} bytes={} {}", s.len, path.display());
                return (Some(s), None);
            }
            Err(e) => eprintln!("CI rejected {}: {e:#}", path.display()),
        }
    }
    (
        None,
        if limit == 0 {
            None
        } else {
            optional(Sink::new(&path, key, limit).inspect_err(|_| catalog::fail()))
        },
    )
}
impl Store {
    fn start(
        args: &str,
        rank: i32,
        ranks: i32,
        radix: i32,
        limit: i64,
        accuracy: f64,
        orbitals: &[u8],
        native: [i64; 2],
    ) -> Result<(Self, i32)> {
        let mut s = Store {
            rank,
            ..Default::default()
        };

        let args: Vec<_> = args.split('\n').collect();
        let [
            header,
            startup,
            scratch,
            conf,
            source,
            explicit,
            policy,
            parts,
            root,
            matrix_dir,
            fp,
        ] = args[..]
        else {
            anyhow::bail!("invalid options")
        };
        let startup = Path::new(startup);
        let scratch = startup.join(scratch);
        s.root = if root.is_empty() {
            scratch.join("ci-shared-v1")
        } else {
            startup.join(root)
        };
        let hdr = Path::new(header);
        let native = disk::same_device(&s.root, hdr, native[0].try_into().unwrap_or(u64::MAX))
            .saturating_add(disk::same_device(
                &s.root,
                startup,
                native[1].try_into().unwrap_or(u64::MAX),
            ));
        disk::configure(u64::try_from(limit)?, native);
        let len = usize::try_from(hdr.metadata()?.len())?;
        let Some(_header_space) = optional(Grant::new(len.saturating_mul(2))) else {
            ensure!(
                source != "explicit",
                "insufficient memory for explicit source"
            );
            return Ok((s, 0));
        };
        let h = std::fs::read(header)?;
        ensure!(
            h.len() >= 184 && (&h[..8] == b"RCI-SER3" || &h[..8] == b"RCI-MPI3"),
            "incomplete target header"
        );
        s.nw = i32at(&h, 80);
        let basis = &h[8..72];
        let writing = policy == "read_write" && limit > 0;
        let ready = optional(catalog::start(&s.root, rank, ranks, &h[..108], writing)).is_some();
        if !ready && writing {
            optional(catalog::start(&s.root, rank, ranks, &h[..108], false));
        }
        let limit = if ready { limit } else { 0 };
        if source != "off" {
            let roots = if source == "explicit" {
                vec![startup.join(explicit)]
            } else if conf.is_empty() {
                vec![scratch.clone(), scratch.join("mpi_tmp")]
            } else {
                vec![startup.to_owned()]
            };
            s.angular =
                angular::discover(&roots, conf, rank, ranks, basis, radix, &s.root, false)?.pop();
            if s.angular.is_none()
                && !matrix_dir.is_empty()
                && startup.join(matrix_dir).join("ci-map.bin").is_file()
            {
                s.mapped = optional(angular::Mapped::open(
                    &startup.join(matrix_dir),
                    &roots,
                    conf,
                    ranks,
                    &h,
                    radix,
                    &s.root,
                ));
            }
            ensure!(
                source != "explicit" || s.angular.is_some() || s.mapped.is_some(),
                "explicit angular source unavailable"
            );
        }
        let mut mode = if s.angular.is_some() || s.mapped.is_some() {
            1
        } else {
            0
        };
        if policy != "off" {
            let model = usize::try_from(i32at(&h, 172))?;
            ensure!(model <= 2, "invalid nuclear model");
            let grid = 176 + 8 * model;
            let points = usize::try_from(i32at(&h, grid))?;
            let physics = h
                .get(grid + 8 + 8 * points..)
                .context("short physical state")?;
            // Retain Z, actual interpolated P/Q, the full grid, all options,
            // energy parameters, accuracy, kernel/build and FP environment.
            // Omit only the run id, mass, nuclear distribution and potential.
            let layout = [rank.to_le_bytes(), ranks.to_le_bytes(), radix.to_le_bytes()].concat();
            let mut executable = std::fs::File::open(std::env::current_exe()?)?;
            let mut executable_hash = Sha256::new();
            std::io::copy(&mut executable, &mut executable_hash)?;
            let build = Hash::from(executable_hash.finalize());
            let angular_key = key(&[&h[..88], &h[108..140], &layout, fp.as_bytes(), &build]);
            let blocks = usize::try_from(i32at(&h, 84))?;
            ensure!(physics.len() > 36 + 4 * blocks, "short correction header");
            s.breit = i32at(physics, 12 + 4 * blocks) != 0;
            // This path excludes first-order calculations. Unused CSF cutoffs
            // must not make two identical orbital kernels appear different.
            let kernel = key(&[
                b"pairs-v2",
                &h[..8],
                &h[72..76],
                &h[80..92],
                &h[108..164],
                &h[grid..grid + 4],
                &physics[..12],
                &physics[12 + 4 * blocks..],
                orbitals,
                &accuracy.to_le_bytes(),
                fp.as_bytes(),
                &build,
            ]);
            let pair_key = |id: &[u8], count: i32, r: i32| {
                key(&[
                    &kernel,
                    id,
                    &count.to_le_bytes(),
                    &r.to_le_bytes(),
                    &ranks.to_le_bytes(),
                    &radix.to_le_bytes(),
                ])
            };
            s.physical = pair_key(basis, i32at(&h, 76), rank);
            // Table identity excludes CSF indices and all corrections unrelated
            // to the integral. The grid and the exact WFN bytes are indivisible.
            let end = 36 + 4 * blocks;
            ensure!(
                physics.len() > end && orbitals.len() == 8 * s.nw as usize,
                "radial identity shape"
            );
            let base = key(&[
                b"radial-v2",
                &h[156..164],
                &h[grid..grid + 4],
                &physics[..8],
                &physics[end..],
                orbitals,
                &ranks.to_le_bytes(),
                &radix.to_le_bytes(),
                &accuracy.to_le_bytes(),
                fp.as_bytes(),
                &build,
            ]);
            let frequency = &physics[16 + 4 * blocks..24 + 4 * blocks];
            for (i, k) in s.radial_keys.iter_mut().enumerate() {
                // Precomputed tables are replicated exactly; only rank zero publishes.
                // A demand table is a local ordered subset and can still grow.
                *k = key(&[
                    &base,
                    &[i as u8],
                    if (1..=6).contains(&i) { frequency } else { &[] },
                    if i <= 2 { &[] } else { &layout },
                ]);
            }
            let budget = if policy == "read_write" {
                u64::try_from(limit)? / ranks as u64
            } else {
                0
            };
            if policy == "read_write" && budget == 0 {
                eprintln!("CI no shared write budget");
            }
            let single = if parts == "all" { budget / 3 } else { budget };
            let n = usize::try_from(i32at(&h, 76))?;
            if (parts == "pairs" || parts == "all")
                && n <= metrics::buffer() / 64
                && s.pair_space.resize(32 * n + 128).is_ok()
            {
                (s.pairs, s.pair_out) = cache(
                    &s.root,
                    "pairs",
                    s.physical,
                    if s.mapped.is_none() { single } else { 0 },
                );
                if let Some(map) = s.mapped.as_ref().filter(|m| {
                    s.pairs.is_none()
                        && m.ranks == ranks
                        && m.identical_shells(s.nw)
                        && m.size as usize <= metrics::buffer() / 64
                }) {
                    for r in 0..ranks {
                        let k = pair_key(&map.source_id, map.size, r);
                        let shard = cache(&s.root, "pairs", k, 0)
                            .0
                            .and_then(|src| optional(pairs::Shard::open(src, r, map)));
                        s.shards.push(shard);
                    }
                    if s.shards.iter().any(Option::is_some) {
                        mode |= 64;
                    }
                }
                if s.pairs.is_some() {
                    mode |= 2;
                }
                if s.pair_out.is_some() {
                    mode |= 4;
                }
            }
            if parts == "angular" || parts == "all" {
                // Breit availability is part of angular coverage.
                let nb = i32at(&h, 84) as usize;
                let k = key(&[b"raw02", &angular_key, &physics[12 + 4 * nb..16 + 4 * nb]]);
                (s.raw, s.raw_out) = cache(
                    &s.root,
                    "angular",
                    k,
                    if s.pairs.is_some() || mode & 64 != 0 {
                        0
                    } else {
                        single
                    },
                );
                if s.raw.is_some() {
                    mode |= 8;
                }
                if s.raw_out.is_some() {
                    mode |= 16;
                }
            }
            s.radial = parts == "radial" || parts == "all";
            if s.radial {
                mode |= 32;
                s.budget = single / 9;
            }
        }
        eprintln!(
            "CI reuse rank={rank}/{ranks} mode={mode} root={}",
            s.root.display()
        );
        Ok((s, mode))
    }
    fn row(&mut self, block: i32, bra: i32, n: i32, prefix: i32, shells: &[i32]) -> Result<i32> {
        self.directory_space.resize(0)?;
        self.operand_space.resize(0)?;
        self.write_space.resize(0)?;
        self.row = Row {
            prefix,
            mapped: self.mapped.is_some(),
            ..Default::default()
        };
        let row = &mut self.row;
        if self.last_block != block {
            if self.breit {
                self.shell_mask = digest(&shells.iter().map(|&x| x as u8).collect::<Vec<_>>());
            }
            let mask = self.shell_mask;
            self.last_block = block;
            if let Some(src) = self.pairs.as_mut() {
                let mut expected = [0; 32];
                src.read(&mut expected)?;
                ensure!(mask == expected, "inconsistent full-shell classification");
            }
            append(&mut self.pair_out, &mask);
        }
        if let Some(src) = self.pairs.as_mut() {
            pairs::read(src, block, bra, &mut row.actions)?;
        }
        if prefix < bra {
            if let Some(a) = self.angular.as_mut() {
                a.row(block, bra, n, row)?;
            }
            if let Some(map) = self.mapped.as_mut() {
                map.current = map.map[bra as usize];
                if map.current > 0 {
                    let r = ((map.current - 1) % map.ranks) as usize;
                    if let Some(Some(shard)) = self.shards.get_mut(r) {
                        shard.load(map, self.shell_mask, &mut row.mapped_actions)?;
                    }
                    map.row(bra, row)?;
                }
            }
        }
        if let Some(src) = self.raw.as_mut() {
            let mut header = [0; 24];
            src.read(&mut header)?;
            let count = usize::try_from(i32at(&header, 12))?;
            let bytes = angular::u64at(&header, 16);
            row.mask = i32at(&header, 8);
            ensure!(
                i32at(&header, 0) == block
                    && i32at(&header, 4) == bra
                    && (1..=7).contains(&row.mask)
                    && count <= 3 * bra as usize
                    && bytes % 32 == 0
                    && bytes <= src.len,
                "invalid raw directory"
            );
            let mut at = src.tell() + 12 * count as u64;
            row.end = at.checked_add(bytes).context("raw row overflow")?;
            if prefix == bra
                || count > metrics::buffer() / 96
                || self.directory_space.resize(48 * count + 128).is_err()
            {
                row.mask = 0;
                metrics::add(1, bytes + 12 * count as u64);
            } else {
                let mut last = (0, 0);
                for _ in 0..count {
                    let mut d = [0; 12];
                    src.read(&mut d)?;
                    let (j, kind, n) = (i32at(&d, 0), i32at(&d, 4), usize::try_from(i32at(&d, 8))?);
                    ensure!(
                        (j, kind) > last
                            && (1..=bra).contains(&j)
                            && matches!(kind, 1 | 2 | 4)
                            && kind & row.mask != 0
                            && n > 0
                            && n as u64 <= (row.end - at) / 32,
                        "bad raw extent"
                    );
                    if row.mapped || row.needs(j) {
                        row.directory.push((j, kind, at, n));
                    } else {
                        metrics::add(1, 32 * n as u64);
                    }
                    last = (j, kind);
                    at += 32 * n as u64;
                }
                ensure!(at == row.end, "bad raw row length");
            }
            src.seek(row.end)?;
        }
        if self.raw_out.is_some() {
            row.mask = 4 | if row.scalar { 0 } else { 1 } | if row.ordered { 0 } else { 2 };
        }
        Ok((if row.scalar { 1 } else { 0 }) | (if row.ordered { 2 } else { 0 }))
    }
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_store_begin(
    config: *const c_char,
    rank: i32,
    ranks: i32,
    radix: i32,
    budget: i64,
    accuracy: f64,
    nw: i32,
    n: *const i32,
    kappa: *const i32,
    room: i64,
    matrix_bytes: i64,
    result_bytes: i64,
) -> i32 {
    guarded(|| {
        ensure!((1..=radix).contains(&nw), "invalid orbitals");
        let mut orbitals = Vec::new();
        for p in [n, kappa] {
            for v in unsafe { slice::from_raw_parts(p, nw as usize) } {
                orbitals.extend(v.to_le_bytes());
            }
        }
        metrics::set_room(room, rank);
        let budget = if metrics::buffer() < 1024 * 1024 {
            0
        } else {
            budget
        };
        let (s, mode) = Store::start(
            unsafe { text(config)? },
            rank,
            ranks,
            radix,
            budget,
            accuracy,
            &orbitals,
            [matrix_bytes, result_bytes],
        )?;
        STORE.with(|x| *x.borrow_mut() = s);
        Ok(mode)
    })
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_store_row(
    block: i32,
    bra: i32,
    n: i32,
    prefix: i32,
    shells: *const i32,
    out: *mut *const Action,
    count: *mut i32,
) -> i32 {
    guarded(|| {
        STORE.with_borrow_mut(|s| {
            let flags = s.row(
                block,
                bra,
                n,
                prefix,
                if s.breit {
                    unsafe { slice::from_raw_parts(shells, s.nw as usize) }
                } else {
                    &[]
                },
            )?;
            unsafe {
                *out = s.row.actions.as_ptr();
                *count = s.row.actions.len() as i32;
            }
            Ok(flags)
        })
    })
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_mapped_pair(ket: i32, out: *mut f64) -> i32 {
    STORE.with_borrow_mut(|s| {
        let Some(j) = s.mapped.as_ref().and_then(|map| map.column(ket)) else {
            return 0;
        };
        let data = &s.row.mapped_actions;
        if data.is_empty() {
            return 0;
        }
        let value = match data.binary_search_by_key(&j, |a| a.col.abs()) {
            Ok(i) if data[i].col < 0 => return 0,
            Ok(i) => data[i].v,
            Err(_) => 0.,
        };
        unsafe {
            *out = value;
        }
        s.mapped_hits += 1;
        1
    })
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_store_get(kind: i32, ket: i32, out: *mut *const Term) -> i32 {
    guarded(|| {
        STORE.with_borrow_mut(|s| {
            let row = &mut s.row;
            let col = match &s.mapped {
                Some(map) => map.column(ket),
                None => Some(ket),
            };
            if kind == 8 {
                if let Some(t) = col.and_then(|j| row.singleton.get(&j)) {
                    unsafe { *out = t };
                    return Ok(1);
                }
                return Ok(-2);
            }
            let data: &[Term] = if kind == 1 && row.scalar && col.is_some() {
                row.t
                    .get(&col.unwrap())
                    .map(slice::from_ref)
                    .unwrap_or_default()
            } else if kind == 2 && row.ordered && col.is_some() {
                row.v
                    .get(&col.unwrap())
                    .map(Vec::as_slice)
                    .unwrap_or_default()
            } else if let Some(src) = s.raw.as_mut().filter(|_| row.mask & kind != 0) {
                if row
                    .directory
                    .binary_search_by_key(&(ket, kind), |x| (x.0, x.1))
                    .ok()
                    .is_some_and(|i| row.directory[i].3 > metrics::buffer() / 64)
                {
                    return Ok(-2);
                }
                if let Ok(i) = row
                    .directory
                    .binary_search_by_key(&(ket, kind), |x| (x.0, x.1))
                {
                    let needed = row.directory[i].3 * 64 + 256;
                    if needed > s.operand_space.bytes() && s.operand_space.resize(needed).is_err() {
                        return Ok(-2);
                    }
                }
                row.load(src, kind, ket, s.nw)?;
                row.terms
                    .get(&(kind, ket))
                    .map(Vec::as_slice)
                    .unwrap_or_default()
            } else {
                return Ok(-2);
            };
            s.hits[kind as usize] += 1;
            let extra = if kind == 2 && row.ordered && col.is_some() {
                data.iter()
                    .filter(|x| x.l[4] == 0 && x.l[0] == x.l[2] && x.l[1] == x.l[3])
                    .count()
            } else {
                0
            };
            s.loaded[3] += extra as u64;
            s.loaded[kind.trailing_zeros() as usize] += (data.len() - extra) as u64;
            unsafe {
                *out = data.as_ptr();
            }
            Ok(data.len() as i32)
        })
    })
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_store_term(kind: i32, ket: i32, labels: *const i32, v: f64) {
    STORE.with_borrow_mut(|s| {
        if s.raw_out.is_none() || s.row.mask & kind == 0 {
            return;
        }
        let raw = &mut s.row.raw;
        let needed = 2 * (raw.len() + 32 + 32 * s.row.directory.len()) + 512;
        if needed > metrics::buffer() / 2
            || (needed > s.write_space.bytes()
                && s.write_space
                    .resize(needed.next_multiple_of(65536))
                    .is_err())
            || raw.len() as u64 + 36 > s.raw_out.as_ref().unwrap().remaining()
        {
            eprintln!("CI angular write cancelled: row or budget limit");
            s.raw_out = None;
            return;
        }
        if let Some(last) = s
            .row
            .directory
            .last_mut()
            .filter(|x| (x.0, x.1) == (ket, kind))
        {
            last.3 += 1;
        } else {
            s.row.directory.push((ket, kind, 0, 1));
        }
        for x in unsafe { slice::from_raw_parts(labels, 6) } {
            raw.extend(x.to_le_bytes());
        }
        raw.extend(v.to_le_bytes());
    })
}
fn append(out: &mut Option<Sink>, data: &[u8]) {
    if let Some(w) = out {
        if let Err(e) = w.put(data) {
            eprintln!("CI optional write cancelled: {e:#}");
            *out = None;
        }
    }
}
#[unsafe(no_mangle)]
extern "C" fn ci_store_pair(col: i32, v: f64) {
    STORE.with_borrow_mut(|s| {
        if s.pair_out.is_some() {
            s.row.actions.push(Action { col, v, pad: 0 });
        }
    });
}
#[unsafe(no_mangle)]
extern "C" fn ci_store_end_row(block: i32, bra: i32) {
    STORE.with_borrow_mut(|s| {
        if s.pair_out.is_some() {
            for x in [block, bra, s.row.actions.len() as i32] {
                append(&mut s.pair_out, &x.to_le_bytes());
            }
            for a in &s.row.actions {
                append(&mut s.pair_out, &a.col.to_le_bytes());
                append(&mut s.pair_out, &a.v.to_le_bytes());
            }
        }
        if s.raw_out.is_some() {
            for x in [block, bra, s.row.mask, s.row.directory.len() as i32] {
                append(&mut s.raw_out, &x.to_le_bytes());
            }
            append(&mut s.raw_out, &(s.row.raw.len() as u64).to_le_bytes());
            for &(ket, kind, _, count) in &s.row.directory {
                for v in [ket, kind, count as i32] {
                    append(&mut s.raw_out, &v.to_le_bytes());
                }
            }
            append(&mut s.raw_out, &s.row.raw);
        }
    });
}
#[unsafe(no_mangle)]
extern "C" fn ci_store_finish(publish: i32) -> i32 {
    guarded(|| {
        STORE.with_borrow_mut(|s| {
            if publish == 0 {
                if let Some(a) = s.angular.as_mut() {
                    a.check()?;
                }
                if let Some(map) = s.mapped.as_mut() {
                    map.check()?;
                }
                if let Some(p) = s.pairs.as_mut() {
                    p.done()?;
                }
                if let Some(p) = s.raw.as_mut() {
                    p.done()?;
                }
                for shard in s.shards.iter().flatten(){shard.check()?;}
                eprintln!("CI mapped invariant rank={} hits={}",s.rank,s.mapped_hits);
                for p in s.radial_in.values_mut() {
                    p.pin.check()?;
                }
                eprintln!(
                    "CI import rank={} T_calls={} V_calls={} Breit_calls={} T={} V={} Breit={} supplemental={}",
                    s.rank, s.hits[1], s.hits[2], s.hits[4], s.loaded[0], s.loaded[1], s.loaded[2],s.loaded[3]
                );
            } else {
                for w in s
                    .pair_out
                    .take()
                    .into_iter()
                    .chain(s.raw_out.take())
                    .chain(s.radial_out.drain(..))
                {
                    if w.is_empty(){ w.cancel_empty(); }else{optional(w.finish());}
                }
                optional(catalog::prepare());
                *s = Store::default();
            }
            Ok(0)
        })
    })
}
// Full tables, never sums of rank-local fragments. The caller reaches a
// collective decision on the dimensions before installing any replicated data.
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_table_size(kind: i32, n: *mut i64, d: *mut i64) -> i32 {
    guarded(|| {
        STORE.with_borrow_mut(|s| {
            let k = s.radial_keys[kind as usize];
            let (data, out) = cache(
                &s.root,
                "tables",
                k,
                if kind <= 2 && s.rank != 0 {
                    0
                } else {
                    s.budget
                },
            );
            if let Some(w) = out {
                s.radial_out.push(w);
            }
            let Some(mut src) = data else { return Ok(0) };
            let mut header = [0; 16];
            src.read(&mut header)?;
            let count = angular::u64at(&header, 0);
            let offsets = angular::u64at(&header, 8);
            let stride = if (3..=6).contains(&kind) { 16 } else { 12 };
            ensure!(
                count < i32::MAX as u64
                    && offsets <= 1024
                    && src.len == 16 + count * stride + offsets * 4,
                "bad table size"
            );
            if kind >= 3
                && (count * stride > metrics::buffer() as u64 / 12
                    || s.radial_grants[kind as usize]
                        .resize((count.max(2) * stride) as usize)
                        .is_err())
            {
                eprintln!("CI skipping local table {kind} under memory pressure");
                return Ok(0);
            }
            unsafe {
                *n = count as i64;
                *d = offsets as i64;
            }
            s.radial_in.insert(kind, src);
            Ok(1)
        })
    })
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_table_io(
    kind: i32,
    writing: i32,
    count: i64,
    offsets: i64,
    indices: *mut u8,
    values: *mut u8,
    dir: *mut u8,
) -> i32 {
    guarded(|| {
        STORE.with_borrow_mut(|s| {
            let n = usize::try_from(count)?;
            let d = usize::try_from(offsets)?;
            let width = if (3..=6).contains(&kind) { 8 } else { 4 };
            let fields = [(indices, width * n), (values, 8 * n), (dir, d * 4)];
            if writing != 0 {
                let k = s.radial_keys[kind as usize];
                if kind >= 3
                    && s.budget > 0
                    && s.radial_in
                        .get(&kind)
                        .is_some_and(|src| src.len < 16 + (width + 8) as u64 * n as u64)
                {
                    let path = s.root.join("tables").join(format!("{}.bin", hex(&k)));
                    if let Some(w) =
                        optional(Sink::new(&path, k, s.budget).inspect_err(|_| catalog::fail()))
                    {
                        s.radial_out.push(w);
                    }
                }
                if let Some(pos) = s.radial_out.iter().position(|w| w.matches(k)) {
                    let mut w = s.radial_out.remove(pos);
                    let r = (|| -> Result<()> {
                        w.put(&count.to_le_bytes())?;
                        w.put(&offsets.to_le_bytes())?;
                        for (p, len) in fields {
                            if len > 0 {
                                w.put(unsafe { slice::from_raw_parts(p, len) })?;
                            }
                        }
                        Ok(())
                    })();
                    if optional(r).is_some() {
                        s.radial_out.push(w);
                    }
                }
            } else {
                let data = s.radial_in.get_mut(&kind).context("missing table")?;
                for (p, len) in fields {
                    if len > 0 {
                        data.read(unsafe { slice::from_raw_parts_mut(p, len) })?;
                    }
                }
                data.done()?;
                data.release_buffers();
            }
            Ok(0)
        })
    })
}

#[unsafe(no_mangle)]
unsafe extern "C" fn ci_angular_identity(id: *mut u8) {
    STORE.with_borrow(|s| {
        let target = unsafe { slice::from_raw_parts_mut(id, 32) };
        if let Some(source) = &s.angular {
            target.copy_from_slice(&source.id);
        } else if let Some(mapped) = &s.mapped {
            target.copy_from_slice(&mapped.id);
        } else {
            target.fill(0);
        }
    });
}
#[unsafe(no_mangle)]
extern "C" fn ci_discard_angular() {
    STORE.with_borrow_mut(|s| {
        s.angular = None;
        s.mapped = None;
    });
}

#[unsafe(no_mangle)]
unsafe extern "C" fn ci_catalog_identity(id: *mut u8) {
    unsafe { slice::from_raw_parts_mut(id, 32) }.copy_from_slice(&catalog::identity());
}
#[unsafe(no_mangle)]
extern "C" fn ci_discard_catalog() {
    catalog::fail();
    STORE.with_borrow_mut(|s| {
        s.pairs = None;
        s.raw = None;
        s.pair_out = None;
        s.raw_out = None;
        s.shards.clear();
        s.radial = false;
        s.budget = 0;
    })
}

#[unsafe(no_mangle)]
extern "C" fn ci_cache_pressure(room: i64) {
    resources::tighten(room);
}
#[unsafe(no_mangle)]
extern "C" fn ci_release_block() {
    STORE.with_borrow_mut(|s| {
        s.row = Row::default();
        s.directory_space = Grant::default();
        s.operand_space = Grant::default();
        s.write_space = Grant::default();
        if let Some(source) = s.angular.as_mut() {
            source.release_block();
        }
        if let Some(mapped) = s.mapped.as_mut() {
            mapped.release_block();
        }
    })
}
