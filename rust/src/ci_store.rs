// One process-local session. No CI state is shared between ranks in memory.
// Every input is opened read-only; only complete, independently keyed objects
// can be published. ABI callers own the argument buffers for each call.
mod angular;
mod files;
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
    raw: Vec<u8>,
    mask: i32,
}
#[derive(Default)]
struct Store {
    root: PathBuf,
    physical: Hash,
    angular: Option<Angular>,
    mapped: Option<angular::Mapped>,
    rank: i32,
    nw: i32,
    pairs: Option<Snapshot>,
    pair_out: Option<Sink>,
    raw: Option<Snapshot>,
    raw_out: Option<Sink>,
    row: Row,
    budget: u64,
    radial: bool,
    radial_in: HashMap<i32, Snapshot>,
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
) -> i32 {
    guarded(|| {
        let src = unsafe { slice::from_raw_parts(header, 184) };
        set_budget(limit as u64);
        let writer = Producer::start(
            unsafe { text(path)? }.into(),
            Path::new(unsafe { text(root)? }),
            limit as u64 / ranks as u64,
            src,
        );
        let active = writer.order.is_some();
        WRITER.with(|s| *s.borrow_mut() = Some(writer));
        Ok(active as i32)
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
            angular::prove(&producer.path, producer.order)?;
            Ok(0)
        })
    })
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
    if path.exists() {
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
            optional(Sink::new(&path, key, limit))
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
    ) -> Result<(Self, i32)> {
        let mut s = Store {
            rank,
            ..Default::default()
        };
        set_budget(u64::try_from(limit)?);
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
        let h = std::fs::read(header)?;
        ensure!(
            h.len() >= 184 && (&h[..8] == b"RCI-SER3" || &h[..8] == b"RCI-MPI3"),
            "incomplete target header"
        );
        s.nw = i32at(&h, 80);
        let basis = &h[8..72];
        if source != "off" {
            let roots = if source == "explicit" {
                vec![startup.join(explicit)]
            } else if conf.is_empty() {
                vec![scratch.clone(), scratch.join("mpi_tmp")]
            } else {
                vec![startup.to_owned()]
            };
            s.angular = angular::discover(&roots, conf, rank, ranks, basis, radix, &s.root, false)?;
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
            s.physical = key(&[
                &h[..92],
                &h[108..164],
                &h[grid..grid + 4],
                physics,
                &layout,
                &accuracy.to_le_bytes(),
                fp.as_bytes(),
                &build,
            ]);
            let budget = if policy == "read_write" {
                u64::try_from(limit)? / ranks as u64
            } else {
                0
            };
            if policy == "read_write" && budget == 0 {
                eprintln!("CI no shared write budget");
            }
            let single = if parts == "all" { budget / 3 } else { budget };
            if parts == "pairs" || parts == "all" {
                (s.pairs, s.pair_out) = cache(&s.root, "pairs", s.physical, single);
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
                let k = key(&[&angular_key, &physics[12 + 4 * nb..16 + 4 * nb]]);
                (s.raw, s.raw_out) = cache(
                    &s.root,
                    "angular",
                    k,
                    if s.pairs.is_some() { 0 } else { single },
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
    fn row(&mut self, block: i32, bra: i32, n: i32) -> Result<i32> {
        self.row = Row::default();
        let row = &mut self.row;
        if let Some(a) = self.angular.as_mut() {
            a.row(block, bra, n, row)?;
        }
        if let Some(map) = self.mapped.as_mut() {
            map.row(bra, row)?;
        }
        if let Some(src) = self.pairs.as_mut() {
            let mut head = [0; 12];
            src.read(&mut head)?;
            let count = i32at(&head, 8);
            ensure!(
                i32at(&head, 0) == block && i32at(&head, 4) == bra && count > 0 && count <= bra,
                "invalid invariant row"
            );
            let mut last = 0;
            for _ in 0..count {
                let mut b = [0; 12];
                src.read(&mut b)?;
                let col = i32at(&b, 0);
                let v = f64::from_le_bytes(b[4..].try_into()?);
                let j = col.checked_abs().context("invalid column")?;
                ensure!(
                    j > last && j <= bra && v.is_finite() && (col < 0 || v.abs() > 1e-12),
                    "bad invariant column"
                );
                row.actions.push(Action { v, col, pad: 0 });
                last = j;
            }
            ensure!(
                row.actions.last().unwrap().col == -bra,
                "diagonal not marked for reconstruction"
            );
        }
        if let Some(src) = self.raw.as_mut() {
            let mut head = [0; 16];
            src.read(&mut head)?;
            let count = i32at(&head, 12);
            ensure!(
                i32at(&head, 0) == block
                    && i32at(&head, 4) == bra
                    && (0..=4_000_000).contains(&count),
                "bad raw row"
            );
            row.mask = i32at(&head, 8);
            ensure!((1..=7).contains(&row.mask), "invalid angular coverage");
            let mut prev = (0, 0);
            for _ in 0..count {
                let mut b = [0; 36];
                src.read(&mut b)?;
                let j = i32at(&b, 0);
                let l: [i32; 6] = std::array::from_fn(|i| i32at(&b, 4 + i * 4));
                let v = f64::from_le_bytes(b[28..].try_into()?);
                let kind = match l[5] {
                    9 => 1,
                    0 => 2,
                    -6..=-1 | 1..=6 => 4,
                    _ => anyhow::bail!("bad operator"),
                };
                ensure!(
                    (j, kind) >= prev
                        && (1..=bra).contains(&j)
                        && row.mask & kind != 0
                        && v.is_finite()
                        && v.abs() > 1e-12
                        && l[..if kind == 1 { 2 } else { 4 }]
                            .iter()
                            .all(|a| (1..=self.nw).contains(a)),
                    "invalid cached operand"
                );
                row.terms.entry((kind, j)).or_default().push(Term { l, v });
                prev = (j, kind);
            }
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
) -> i32 {
    guarded(|| {
        let (s, mode) = Store::start(
            unsafe { text(config)? },
            rank,
            ranks,
            radix,
            budget,
            accuracy,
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
    out: *mut *const Action,
    count: *mut i32,
) -> i32 {
    guarded(|| {
        STORE.with_borrow_mut(|s| {
            let flags = s.row(block, bra, n)?;
            unsafe {
                *out = s.row.actions.as_ptr();
                *count = s.row.actions.len() as i32;
            }
            Ok(flags)
        })
    })
}
#[unsafe(no_mangle)]
unsafe extern "C" fn ci_store_get(kind: i32, ket: i32, out: *mut *const Term) -> i32 {
    guarded(|| {
        STORE.with_borrow_mut(|s| {
            let row = &s.row;
            let col = match &s.mapped {
                Some(map) => map.column(ket),
                None => Some(ket),
            };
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
            } else if s.raw.is_some() && row.mask & kind != 0 {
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
        if raw.len() >= 4_000_000 * 36
            || raw.len() as u64 + 36 > s.raw_out.as_ref().unwrap().remaining()
        {
            eprintln!("CI angular write cancelled: row or budget limit");
            s.raw_out = None;
            return;
        }
        raw.extend(ket.to_le_bytes());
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
            for x in [block, bra, s.row.mask, (s.row.raw.len() / 36) as i32] {
                append(&mut s.raw_out, &x.to_le_bytes());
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
                    optional(w.finish());
                }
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
            let k = key(&[&s.physical, &kind.to_le_bytes()]);
            let (data, out) = cache(&s.root, "tables", k, s.budget);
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
                let k = key(&[&s.physical, &kind.to_le_bytes()]);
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
