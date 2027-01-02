// Decode the native position-window stream in column order. The external
// index contains direction and sequence, never a second copy of a main weight.
use super::{Grant, resources};
use super::{files::*, metrics};
use anyhow::{Context, Result, ensure};
use sha2::{Digest, Sha256};
use std::{
    collections::HashMap,
    fs::File,
    io::{Read, Seek, SeekFrom},
    path::{Path, PathBuf},
};
pub fn i32at(b: &[u8], p: usize) -> i32 {
    i32::from_le_bytes(b[p..p + 4].try_into().unwrap())
}
pub fn u64at(b: &[u8], p: usize) -> u64 {
    u64::from_le_bytes(b[p..p + 8].try_into().unwrap())
}
fn read(f: &mut File, pos: u64, n: usize) -> Result<Vec<u8>> {
    ensure!(
        n <= 256 * 1024 * 1024,
        "angular unit exceeds reader capacity"
    );
    f.seek(SeekFrom::Start(pos))?;
    let mut x = vec![0; n];
    f.read_exact(&mut x)?;
    Ok(x)
}
fn proof_path(p: &Path) -> PathBuf {
    p.with_extension("ci-proof")
}
fn proof_key(header: &[u8]) -> Hash {
    digest(&[b"ANG-CSFS-proof-v1".as_slice(), header].concat())
}
fn order_path(root: &Path, key: Hash) -> PathBuf {
    root.join("order").join(format!("{}.ci-order", hex(&key)))
}
fn order_key(header: &[u8]) -> Hash {
    digest(&[b"ci-order-v2".as_slice(), &header[..160], &header[168..]].concat())
}
use super::proof::{Builder, CHUNK};
fn prove(path: &Path, order: Option<Sink>, expected: Hash, proof: Builder) -> Result<()> {
    let mut pin = Pin::open(path)?;
    let header = read(&mut pin.file, 0, 184)?;
    ensure!(
        order_key(&header) == expected,
        "unexpected angular generation"
    );
    let mut out = Sink::new(&proof_path(path), proof_key(&header), i64::MAX as u64)?;
    let len = pin.file.metadata()?.len();
    proof.write(&mut pin, &mut out, len)?;
    pin.check()?;
    if let Some(index) = order {
        optional(index.finish());
    }
    out.finish()
}

pub struct Producer {
    pub order: Option<Sink>,
    pub proof: Builder,
    expected: Hash,
    pub path: PathBuf,
    pub parent: Option<Index>,
    offsets: Vec<u8>,
    offset_space: Grant,
    written: u64,
}
impl Producer {
    pub fn start(path: PathBuf, root: &Path, limit: u64, header: &[u8]) -> Self {
        let parent = if limit > 0 {
            File::open(&path)
                .ok()
                .and_then(|mut f| read(&mut f, 0, 184).ok())
                .and_then(|h| Index::open(root, &h).ok())
        } else {
            None
        };
        let key = order_key(header);
        let order = if limit == 0 {
            None
        } else {
            optional(
                Sink::new(&order_path(root, key), key, limit)
                    .inspect_err(|_| super::catalog::fail()),
            )
        };
        Self {
            order,
            proof: Builder::default(),
            expected: key,
            path,
            parent,
            offsets: Vec::new(),
            offset_space: Grant::default(),
            written: 0,
        }
    }
    pub fn push(&mut self, b: &[u8]) {
        if self.order.is_some() && i32at(b, 8) == 0 {
            if self.offsets.len() + 16 > metrics::buffer() / 4
                || self
                    .offset_space
                    .resize((self.offsets.len() + 16) * 2)
                    .is_err()
            {
                self.order = None;
                return;
            }
            self.offsets.extend(&b[..8]);
            self.offsets.extend(self.written.to_le_bytes());
        }
        self.written += RECORD;
        if let Some(out) = self.order.as_mut() {
            if let Err(e) = out.put(b) {
                eprintln!("CI order discarded: {e}");
                self.order = None;
            }
        }
    }
    pub fn seal(mut self) -> Result<()> {
        if let Some(out) = self.order.as_mut() {
            if optional(
                out.put(&self.offsets)
                    .and_then(|_| out.put(&(self.offsets.len() as u64).to_le_bytes())),
            )
            .is_none()
            {
                self.order = None;
            }
        }
        drop(self.parent);
        drop(self.offsets);
        drop(self.offset_space);
        prove(&self.path, self.order, self.expected, self.proof)
    }
    pub fn inherit(&mut self, block: i32, parent: i32, map: &[i32]) -> Result<()> {
        let Some(mut index) = self.parent.take() else {
            return Ok(());
        };
        let range = index.columns.partition_point(|x| x.0 < parent)
            ..index.columns.partition_point(|x| x.0 <= parent);
        for k in range {
            let (mut off, end) = index.range(k);
            while off < end {
                let mut record = index.record(off)?;
                record[..4].copy_from_slice(&block.to_le_bytes());
                if i32at(&record, 8) > 0 {
                    for x in &mut record[12..16] {
                        *x = u8::try_from(
                            *map.get((*x as usize).checked_sub(1).context("orbital zero")?)
                                .context("parent orbital")?,
                        )?;
                        ensure!(*x != 0, "missing inherited orbital");
                    }
                }
                self.push(&record);
                off += RECORD;
            }
        }
        index.src.pin.check()?;
        self.parent = Some(index);
        Ok(())
    }
}
// Fixed record: block, column, row (zero starts covered column), a,b,c,d,k,
// supplemental flag, two spare bytes and a weight only for omitted monopoles.
// Ordinary records leave the weight field zero. Record size 28.
pub const RECORD: u64 = 28;
pub struct Index {
    src: Snapshot,
    columns: Vec<(i32, i32, u64)>,
    _space: Grant,
    end: u64,
}
impl Index {
    fn open(root: &Path, header: &[u8]) -> Result<Self> {
        let key = order_key(header);
        let mut src = Snapshot::open(&order_path(root, key), key)?;
        src.seek(src.len.checked_sub(8).context("short order table")?)?;
        let mut bytes = [0; 16];
        src.read(&mut bytes[..8])?;
        let len = u64at(&bytes, 0);
        ensure!(
            len <= src.len - 8 && len % 16 == 0 && len <= metrics::buffer() as u64 / 4,
            "bad order extent"
        );
        let end = src.len - 8 - len;
        ensure!(
            end % RECORD == 0 && (len == 0) == (end == 0),
            "order length mismatch"
        );
        src.seek(end)?;
        let _space = Grant::new(len as usize)?;
        let mut columns = Vec::with_capacity((len / 16) as usize);
        let mut last = (0, 0, 0);
        for _ in 0..len / 16 {
            src.read(&mut bytes)?;
            let (b, i, off) = (i32at(&bytes, 0), i32at(&bytes, 4), u64at(&bytes, 8));
            ensure!(
                b > 0
                    && i > 0
                    && (b, i) > (last.0, last.1)
                    && off % RECORD == 0
                    && off < end
                    && if columns.is_empty() {
                        off == 0
                    } else {
                        off > last.2
                    },
                "invalid order coverage"
            );
            last = (b, i, off);
            columns.push(last);
        }
        Ok(Self {
            src,
            columns,
            end,
            _space,
        })
    }
    fn range(&self, k: usize) -> (u64, u64) {
        (
            self.columns[k].2,
            self.columns.get(k + 1).map_or(self.end, |x| x.2),
        )
    }
    fn record(&mut self, off: u64) -> Result<[u8; 28]> {
        self.src.seek(off)?;
        let mut bytes = [0; 28];
        self.src.read(&mut bytes)?;
        Ok(bytes)
    }
    fn column(
        &mut self,
        b: i32,
        i: i32,
        row: &mut Row,
        select: &Selection<'_>,
    ) -> Result<Option<Vec<[u8; 28]>>> {
        let Ok(k) = self.columns.binary_search_by_key(&(b, i), |x| (x.0, x.1)) else {
            return Ok(None);
        };
        let (mut off, end) = self.range(k);
        let mut data = Vec::new();
        let mut last = 0;
        let mut wanted = true;
        while off < end {
            let x = self.record(off)?;
            let j = i32at(&x, 8);
            ensure!(
                (i32at(&x, 0), i32at(&x, 4)) == (b, i)
                    && j >= last
                    && j <= i
                    && (data.is_empty() == (j == 0)),
                "invalid order column"
            );
            if j != last {
                wanted = select.needs(row, j);
            }
            if wanted {
                if data.len() >= metrics::buffer() / 512 || !row.charge_index(data.len() + 1) {
                    return Ok(None);
                }
                data.push(x);
            }
            last = j;
            off += RECORD;
        }
        Ok(Some(data))
    }
}

use super::{Row, Term};

// All masking is in target coordinates. The external file and its
// direction index must apply exactly the same predicate to duplicate terms.
pub struct Selection<'a> {
    pub bra: i32,
    pub matrix: &'a [i32],
    pub inverse: Option<&'a [(i32, i32)]>,
    pub partial: Option<&'a [i32]>,
}
fn target(inverse: &[(i32, i32)], old: i32) -> Option<i32> {
    inverse
        .binary_search_by_key(&old, |p| p.0)
        .ok()
        .map(|i| inverse[i].1)
}
impl Selection<'_> {
    pub fn covered(&self, j: i32) -> bool {
        if self.matrix.is_empty() {
            return false;
        }
        let old = self.matrix[j as usize - 1];
        old > 0 && old <= self.matrix[self.bra as usize - 1]
    }
    pub fn needs(&self, row: &Row, j: i32) -> bool {
        let col = match self.inverse {
            Some(rev) => match target(rev, j) {
                Some(t) if t <= self.bra => t,
                _ => return false,
            },
            None => j,
        };
        if self.covered(col) {
            return false;
        }
        if let Some(map) = self.partial {
            let old = map[col as usize];
            if old == 0 || old > map[self.bra as usize] {
                return true;
            }
        }
        row.needs(col)
    }
}

struct Checked {
    pin: Pin,
    chunks: Vec<Hash>,
    offset: u64,
    pages: std::collections::VecDeque<(u64, Vec<u8>)>,
    capacity: usize,
    _space: Grant,
    len: u64,
}
impl Checked {
    fn page(&mut self, page: u64) -> Result<&[u8]> {
        if self.pages.front().map(|p| p.0) != Some(page) {
            let item = if let Some(idx) = self.pages.iter().position(|p| p.0 == page) {
                self.pages.remove(idx).unwrap()
            } else {
                let at = page * CHUNK as u64;
                ensure!(at < self.len, "out of range page");
                if self.pages.len() >= self.capacity {
                    self.pages.pop_back();
                }
                let bytes = read(
                    &mut self.pin.file,
                    at,
                    (self.len - at).min(CHUNK as u64) as usize,
                )?;
                ensure!(
                    digest(&bytes) == self.chunks[page as usize],
                    "angular chunk digest mismatch"
                );
                metrics::add(0, bytes.len() as u64);
                metrics::add(2, 1);
                (page, bytes)
            };
            self.pages.push_front(item);
        }
        Ok(&self.pages[0].1)
    }
    fn value(&mut self, at: u64) -> Result<f64> {
        ensure!(
            at % 8 == 0 && at + 8 <= self.len,
            "invalid angular value offset"
        );
        let p = self.page(at / CHUNK as u64)?;
        Ok(f64::from_bits(u64at(p, (at % CHUNK as u64) as usize)))
    }
    fn get(&mut self, n: usize) -> Result<Vec<u8>> {
        ensure!(
            n <= 128 * 1024 * 1024 && self.offset <= self.len && n as u64 <= self.len - self.offset,
            "invalid angular extent"
        );
        let mut result = Vec::with_capacity(n);
        while result.len() < n {
            let start = (self.offset % CHUNK as u64) as usize;
            let page = self.page(self.offset / CHUNK as u64)?;
            let m = (n - result.len()).min(page.len() - start);
            result.extend_from_slice(&page[start..start + m]);
            self.offset += m as u64;
        }
        Ok(result)
    }
    fn padded(&mut self, n: usize) -> Result<Vec<u8>> {
        let mut bytes = self.get(n.next_multiple_of(8))?;
        ensure!(
            bytes[n..].iter().all(|x| *x == 0),
            "nonzero angular padding"
        );
        bytes.truncate(n);
        Ok(bytes)
    }
}
#[derive(Default)]
struct Block {
    number: i32,
    ends: Vec<usize>,
    dict: Vec<(i32, i32, usize)>,
    base: usize,
    pending: Vec<(usize, i32, i32, u64)>,
    windows: Vec<u64>,
    stop: usize,
    complete: bool,
    disabled: bool,
    directory_space: Grant,
    window_space: Grant,
    rows: Vec<i32>,
    tail: u64,
    records: u64,
    expected: u64,
}
pub struct Angular {
    pub id: Hash,
    file: Checked,
    header: Vec<u8>,
    table: Vec<u8>,
    block: Block,
    index: Option<Index>,
    radix: i32,
}
fn inspect(
    path: &Path,
    rank: i32,
    ranks: i32,
    basis: &[u8],
    radix: i32,
) -> Result<(Checked, Vec<u8>, Hash)> {
    let mut pin = Pin::open(path)?;
    let h = read(&mut pin.file, 0, 184)?;
    let len = pin.file.metadata()?.len();
    ensure!(
        &h[..8] == b"ANG-CSFS"
            && &h[8..72] == basis
            && i32at(&h, 72) == 184
            && i32at(&h, 76) == 88
            && (1..=65536).contains(&i32at(&h, 80))
            && (101..=123).contains(&i32at(&h, 84))
            && i32at(&h, 88) == rank
            && i32at(&h, 92) == ranks
            && i32at(&h, 96) == radix
            && (0..=67).contains(&i32at(&h, 100))
            && u64at(&h, 104) != 0
            && (1..=50).contains(&u64at(&h, 112))
            && u64at(&h, 152) == 184
            && len >= 208
            && u64at(&h, 160) == len - 24
            && u64at(&h, 168) == 1e-12_f64.to_bits()
            && i32at(&h, 176) == 0
            && i32at(&h, 180) == 2,
        "incompatible angular header, rules or basis"
    );
    let mut proof = Snapshot::open(&proof_path(path), proof_key(&h))?;
    let n = len.div_ceil(CHUNK as u64);
    ensure!(
        n <= 4_194_304 && proof.len == 8 + 32 * n,
        "proof length mismatch"
    );
    let _temporary = Grant::new(proof.len as usize)?;
    let _space = Grant::new(proof.len as usize + (len as usize).min(CHUNK) + 16384)?;
    let mut bytes = vec![0; proof.len as usize];
    proof.read(&mut bytes)?;
    proof.done()?;
    ensure!(u64at(&bytes, 0) == len, "wrong shard length");
    let chunks = bytes[8..]
        .chunks_exact(32)
        .map(|x| x.try_into().unwrap())
        .collect();
    let mut src = Checked {
        pin,
        chunks,
        len,
        offset: 0,
        pages: Default::default(),
        capacity: 1,
        _space,
    };
    ensure!(src.get(184)? == h, "header changed");
    src.offset = len - 24;
    let end = src.get(24)?;
    ensure!(
        u64at(&end, 0) == len && end[8..16] == h[104..112] && &end[16..] == b"ANG-DONE",
        "incomplete generation"
    );
    Ok((src, h, digest(&bytes)))
}
pub fn discover(
    roots: &[PathBuf],
    name: &str,
    rank: i32,
    ranks: i32,
    basis: &[u8],
    radix: i32,
    root: &Path,
    explicit: bool,
) -> Result<Vec<Angular>> {
    let mut sets = Vec::new();
    let mut seen = Vec::new();
    for dir in roots {
        let Ok(dir) = dir.canonicalize() else {
            continue;
        };
        if seen.contains(&dir) {
            continue;
        }
        seen.push(dir.clone());
        let candidate = (|| -> Result<_> {
            let mut local = Vec::new();
            let mut common = None;
            let mut id = Sha256::new();
            for k in 0..ranks {
                let file = if name.is_empty() {
                    dir.join(format!("mpi_{k:03}.spin-angular"))
                } else {
                    dir.join(format!("{name}.spin-angular"))
                };
                let (mut f, h, stamp) = inspect(&file, k, ranks, basis, radix)?;
                id.update(stamp);
                let mut shared = h.clone();
                shared[88..92].fill(0);
                shared[160..168].fill(0);
                f.offset = 184;
                let table = f.get(88 * u64at(&h, 112) as usize)?;
                let mut end = f.offset;
                for b in table.chunks_exact(88) {
                    ensure!(
                        u64at(b, 8) > 0
                            && u64at(b, 16) == 0
                            && u64at(b, 56) == end
                            && u64at(b, 80) <= f.len - 24,
                        "invalid angular blocks"
                    );
                    shared.extend(&b[..24]);
                    end = u64at(b, 80);
                }
                ensure!(end == f.len - 24, "angular block length mismatch");
                ensure!(
                    common.get_or_insert(shared.clone()) == &shared,
                    "mixed angular generations"
                );
                if k == rank || rank < 0 {
                    let members = if rank < 0 { ranks as usize } else { 1 };
                    let more = (metrics::buffer() / 8 / CHUNK / members)
                        .clamp(1, 16)
                        .min(f.chunks.len())
                        .saturating_sub(1)
                        .min(resources::available() / CHUNK / 3);
                    f._space.resize(f._space.bytes() + more * CHUNK)?;
                    f.capacity = 1 + more;
                    let index = Index::open(root, &h).ok();
                    local.push(Angular {
                        id: [0; 32],
                        file: f,
                        header: h,
                        table,
                        block: Block::default(),
                        index,
                        radix,
                    });
                }
            }
            Ok((local, Hash::from(id.finalize())))
        })();
        match candidate {
            Ok((angular, key)) => {
                eprintln!(
                    "CI angular candidate {} set={} index={}",
                    dir.display(),
                    hex(&key),
                    angular.iter().all(|x| x.index.is_some())
                );
                sets.push((angular, key));
            }
            Err(e) => eprintln!("CI angular miss {}: {e:#}", dir.display()),
        }
    }
    if sets.is_empty() {
        ensure!(!explicit, "explicit angular source unavailable");
        return Ok(Vec::new());
    }
    ensure!(
        sets.iter().all(|v| v.1 == sets[0].1),
        "ambiguous angular source; select one explicit root"
    );
    let (mut selected, id) = sets.remove(0);
    for item in &mut selected {
        item.id = id;
    }
    Ok(selected)
}

impl Angular {
    pub fn check(&mut self) -> Result<()> {
        self.file.pin.check()?;
        if let Some(i) = &self.index {
            i.src.pin.check()?;
        }
        Ok(())
    }
    pub fn release_block(&mut self) {
        self.block = Block::default();
        self.file.pages.clear();
    }
    fn begin(&mut self, number: i32, n: i32) -> Result<()> {
        let i = (number as usize - 1) * 88;
        let b = self.table.get(i..i + 88).context("missing angular block")?;
        let nc = u64at(b, 24) as usize;
        let ng = u64at(b, 40) as usize;
        let channels = i32at(&self.header, 100) as usize + 2;
        let rank = i32at(&self.header, 88);
        let ranks = i32at(&self.header, 92);
        ensure!(
            u64at(b, 8) == n as u64
                && nc == ((n - rank - 1) / ranks + 1) as usize
                && nc <= 16_777_216
                && ng <= 4_194_304,
            "angular dimensions"
        );
        let mut block = Block {
            number,
            tail: u64at(b, 72),
            expected: u64at(b, 48),
            ..Default::default()
        };
        let width = 1usize << (i32at(&self.header, 84) - 100);
        let nwin = u64at(b, 32).div_ceil(width as u64);
        if nwin > metrics::buffer() as u64 / 64
            || nc * 16 + ng * 32 > metrics::buffer() / 3
            || block
                .directory_space
                .resize(16 * nc + 32 * ng + 16 * nwin as usize + 8192)
                .is_err()
        {
            block.disabled = true;
            self.block = block;
            eprintln!("CI angular directory exceeds memory budget, direct block {number}");
            return Ok(());
        }
        self.file.offset = u64at(b, 56);
        let ends = self.file.padded(4 * (nc + 1))?;
        block.ends = (0..=nc).map(|j| i32at(&ends, 4 * j) as usize).collect();
        ensure!(
            block.ends[0] == 0
                && block.ends[nc] as u64 == u64at(b, 32)
                && block.ends.windows(2).all(|a| a[0] < a[1])
                && self.file.offset == u64at(b, 64),
            "invalid angular column ends"
        );
        self.file.offset = block.tail;
        let offsets = self.file.get(8 * (channels + 1))?;
        let labels = self.file.get(4 * ng)?;
        let slots = self.file.get(4 * ng)?;
        ensure!(
            self.file.offset == u64at(b, 80)
                && u64at(&offsets, 0) == 0
                && u64at(&offsets, 8 * channels) == ng as u64,
            "invalid dictionary"
        );
        block.dict = vec![(0, 0, 0); ng + 1];
        for c in 0..channels {
            let first = u64at(&offsets, c * 8) as usize;
            let last = u64at(&offsets, c * 8 + 8) as usize;
            ensure!(first <= last && last <= ng, "invalid channel");
            let mut previous = 0;
            for j in first..last {
                let slot = i32at(&slots, j * 4) as usize;
                let label = i32at(&labels, j * 4);
                ensure!(
                    slot > 0 && slot <= ng && block.dict[slot].0 == 0 && label > previous,
                    "invalid dictionary order"
                );
                block.dict[slot] = (c as i32 + 31, label, j + 1);
                previous = label;
            }
        }
        // Grow the window directory only as far as the last requested
        // column. A later reverse lookup uses the already-validated offsets.
        block.windows.push(u64at(b, 64));
        self.block = block;
        Ok(())
    }
    fn window(&mut self, start: usize, end: usize) -> Result<()> {
        let b = &mut self.block;
        let width = 1usize << (i32at(&self.header, 84) - 100);
        let wi = start / width;
        let total = *b.ends.last().context("missing column directory")?;
        let cap = i32at(&self.header, 80) as usize;
        let chunk = |m: usize| (3 * m).next_multiple_of(8) + 8 * m;
        while b.windows.len() <= wi + 1 {
            let base = (b.windows.len() - 1) * width;
            ensure!(base < total, "column outside angular block");
            let off = *b.windows.last().unwrap();
            self.file.offset = off;
            let head = self.file.get(16)?;
            let nr = usize::try_from(i32at(&head, 0))?;
            let count = usize::try_from(i32at(&head, 4))?;
            let field = i32at(&head, 12).unsigned_abs() as usize;
            ensure!(
                nr == width.min(total - base) && field <= 2 * count,
                "bad window size"
            );
            let len = 16
                + (nr * 4).next_multiple_of(8)
                + (field * 4).next_multiple_of(8)
                + count / cap * chunk(cap)
                + chunk(count % cap);
            let next = off
                .checked_add(len as u64)
                .context("window offset overflow")?;
            ensure!(next <= b.tail, "bad window end");
            b.records += count as u64;
            ensure!(b.records <= b.expected, "excess angular records");
            if base + nr == total {
                ensure!(
                    next == b.tail && b.records == b.expected,
                    "incomplete angular block"
                );
            }
            b.windows.push(next);
        }
        b.base = wi * width;
        self.file.offset = b.windows[wi];
        let h = self.file.get(16)?;
        let n = i32at(&h, 0) as usize;
        let count = i32at(&h, 4) as usize;
        let groups = i32at(&h, 8) as usize;
        let field = i32at(&h, 12);

        ensure!(
            n > 0
                && n == width.min(*b.ends.last().unwrap() - b.base)
                && groups <= count
                && count <= i32::MAX as usize
                && (groups..=groups * 2).contains(&(field.unsigned_abs() as usize)),
            "invalid or oversized window"
        );
        // Cover multiple adjacent columns on the large-window path. Use
        // conservative density to size the slice; reduce to the requested
        // column if that slice turns out to be denser than the estimate.
        let bytes = resources::available().saturating_add(b.window_space.bytes());
        let limit = (metrics::buffer() / 96)
            .min(bytes.saturating_sub(384 * 1024) / 96)
            .min(metrics::window_limit());
        let small = count <= limit && n <= limit;
        let lo = if small { 0 } else { start - b.base };
        let required = (end - b.base).min(n);
        let span = limit.min(limit.saturating_mul(n) / count.max(1) / 2).max(1);
        let mut hi = if small {
            n
        } else {
            required.max(lo + span).min(n)
        };
        if !small {
            metrics::slice();
        }
        b.rows = Vec::new();
        b.pending = Vec::new();
        if hi - lo > limit
            || b.window_space
                .resize(384 * 1024 + 8 * (hi - lo) + 32 * count.min(limit))
                .is_err()
        {
            b.complete = false;
            b.base += lo;
            b.stop = b.base + hi - lo;
            return Ok(());
        }
        b.pending = Vec::with_capacity(count.min(limit));
        let rows_at = self.file.offset;
        self.file.offset += 4 * lo as u64;
        let rows = self.file.get(4 * (hi - lo))?;
        b.rows = rows.chunks_exact(4).map(|x| i32at(x, 0)).collect();
        b.stop = b.base + hi;
        b.base += lo;
        b.complete = hi - lo <= limit;
        b.pending.clear();
        let words_at = rows_at + (n * 4).next_multiple_of(8) as u64;
        let word_count = field.unsigned_abs() as usize;
        self.file.offset = words_at + (word_count * 4).next_multiple_of(8) as u64;
        let mut cursor = 0;
        let mut words = Vec::new();
        let mut word = |file: &mut Checked| -> Result<usize> {
            ensure!(cursor < word_count, "short group directory");
            if cursor % 16384 == 0 {
                let pos = file.offset;
                file.offset = words_at + cursor as u64 * 4;
                words = file.get(4 * (word_count - cursor).min(16384))?;
                file.offset = pos;
            }
            let w = i32at(&words, (cursor % 16384) * 4) as u32;
            cursor += 1;
            Ok(w as usize)
        };
        let (mut left, mut prev, mut ng, mut last) = (0, 0, 0, 0);
        let mut group = (0, 0, 0);
        for j in (0..count).step_by(cap) {
            let len = cap.min(count - j);
            let pos = self.file.padded(len * 3)?;
            let at = self.file.offset;
            self.file.offset += len as u64 * 8;
            for k in 0..len {
                if left == 0 {
                    let w = word(&mut self.file)?;
                    let slot = if field < 0 { w } else { w & 0x1fffff };
                    group = *b.dict.get(slot).context("invalid slot")?;
                    ensure!(group.2 > prev, "invalid group order");

                    prev = group.2;
                    ng += 1;
                    last = 0;
                    left = if field < 0 || w >> 21 == 0 {
                        word(&mut self.file)?
                    } else {
                        w >> 21
                    };
                    ensure!(left > 0 && left <= count - j - k, "invalid extent");
                }
                let p = pos[k * 3] as usize
                    + (pos[k * 3 + 1] as usize) * 256
                    + (pos[k * 3 + 2] as usize) * 65536;
                ensure!(p < n && p >= last, "invalid angular position");
                if p >= lo && p < hi && b.complete {
                    if b.pending.len() >= limit && hi > required {
                        hi = required;
                        b.stop = b.base + hi - lo;
                        b.pending.retain(|x| x.0 < hi - lo);
                    }
                    if p < hi {
                        if b.pending.len() >= limit {
                            b.complete = false;
                            b.pending.clear();
                        } else {
                            b.pending
                                .push((p - lo, group.0, group.1, at + 8 * k as u64));
                        }
                    }
                }
                left -= 1;
                last = p;
            }
        }
        ensure!(
            left == 0
                && ng == groups
                && cursor == word_count
                && self.file.offset == b.windows[wi + 1],
            "inconsistent window"
        );
        // The physical offset preserves original order for equal positions
        // and equal labels without allocating another window for stable sort.
        b.pending.sort_unstable_by_key(|x| (x.0, x.3));
        Ok(())
    }
    pub fn row(
        &mut self,
        block: i32,
        i: i32,
        n: i32,
        row: &mut Row,
        select: &Selection<'_>,
    ) -> Result<()> {
        if self.block.number != block {
            self.begin(block, n)?;
        }
        if self.block.disabled {
            return Ok(());
        }
        let local = ((i - 1) / i32at(&self.header, 92)) as usize;
        let mut values: HashMap<(i32, i32, i32), std::collections::VecDeque<f64>> = HashMap::new();
        let mut previous = 0;
        let end = self.block.ends[local + 1];
        let mut loaded = 0;
        for p in self.block.ends[local]..end {
            if p < self.block.base || p >= self.block.stop {
                self.window(p, end)?;
            }
            let b = &self.block;
            if !b.complete {
                row.clear_angular();
                return Ok(());
            }
            let position = p - b.base;
            let j = b.rows[position];
            ensure!(j > previous && j <= i, "angular row order");
            previous = j;
            let first = b.pending.partition_point(|x| x.0 < position);
            let group =
                &b.pending[first..first + b.pending[first..].partition_point(|x| x.0 == position)];
            if !select.needs(row, j) {
                row.filtered += group.len() as u64;
                metrics::add(1, group.len() as u64 * 8);
                continue;
            }
            for &(_, unit, label, at) in group {
                if unit != 31 && self.index.is_none() && (j == i || group.len() != 1) {
                    metrics::add(1, 8);
                    continue;
                }
                loaded += 1;
                if loaded > metrics::buffer() / 512 || !row.charge_terms(loaded) {
                    row.clear_angular();
                    return Ok(());
                }
                let v = self.file.value(at)?;
                ensure!(v.is_finite() && v.abs() > 1e-12, "invalid angular operand");
                metrics::add(3, 1);
                if unit == 31 {
                    let (a, c) = (label / self.radix, label % self.radix);
                    ensure!(
                        j < i && a > 0 && a < c && c as u64 <= u64at(&self.header, 128),
                        "invalid T"
                    );
                    ensure!(
                        row.t
                            .insert(
                                j,
                                Term {
                                    l: [a, c, 0, 0, 0, 0],
                                    v
                                }
                            )
                            .is_none(),
                        "duplicate T"
                    );
                } else if self.index.is_some() {
                    values.entry((j, unit, label)).or_default().push_back(v);
                } else {
                    // Only a singleton, identical transition pair can be
                    // oriented without an index. CI must also prove delta q=2.
                    let r = self.radix;
                    let pair = label / (r * r);
                    let (a, c) = (pair / r, pair % r);
                    if pair == label % (r * r)
                        && a > 0
                        && c > a
                        && c as u64 <= u64at(&self.header, 128)
                    {
                        row.singleton.insert(
                            j,
                            Term {
                                l: [a, a, c, c, unit - 32, 0],
                                v,
                            },
                        );
                    }
                }
            }
        }
        ensure!(previous == i, "missing angular diagonal");
        row.scalar = true;
        let Some(index) = self.index.as_mut() else {
            return Ok(());
        };
        let Some(records) = index.column(block, i, row, select)? else {
            return Ok(());
        };
        for rec in records.into_iter().skip(1) {
            let j = i32at(&rec, 8);
            let [a, b, c, d, k] = std::array::from_fn(|i| rec[12 + i] as i32);
            ensure!(
                [a, b, c, d]
                    .iter()
                    .all(|x| *x > 0 && *x as u64 <= u64at(&self.header, 128)),
                "invalid source orbitals"
            );
            let x = a.min(c) * self.radix + a.max(c);
            let y = b.min(d) * self.radix + b.max(d);
            let label = x.min(y) * self.radix * self.radix + x.max(y);
            let v = if k == 0 && a == c && b == d {
                f64::from_bits(u64at(&rec, 20))
            } else {
                values
                    .get_mut(&(j, k + 32, label))
                    .and_then(|q| q.pop_front())
                    .context("angular direction index mismatch")?
            };
            ensure!(v.is_finite() && v.abs() > 1e-12, "invalid indexed weight");
            row.v.entry(j).or_default().push(Term {
                l: [a, b, c, d, k, 0],
                v,
            });
        }
        ensure!(
            values.values().all(|q| q.is_empty()),
            "unmatched angular payload"
        );
        row.ordered = true;
        Ok(())
    }
}

// A sealed single-J mapping produced with the same ordered core/peel tables.
// It licenses angular operands only, never the source Hamiltonian.
pub struct Mapped {
    pub map: Vec<i32>,
    inverse: Vec<(i32, i32)>,
    _space: Grant,
    orbitals: Vec<i32>,
    pub source_id: Vec<u8>,
    pub ranks: i32,
    pub size: i32,
    source: Vec<Angular>,
    pub id: Hash,
    pub current: i32,
}
impl Mapped {
    pub fn open(
        folder: &Path,
        roots: &[PathBuf],
        name: &str,
        ranks: i32,
        target: &[u8],
        radix: i32,
        root: &Path,
        want_angular: bool,
        required: bool,
    ) -> Result<Self> {
        ensure!(i32at(target, 84) == 1, "mapping requires one target block");
        let path = folder.join("ci-map.bin");
        let n = usize::try_from(i32at(target, 76))?;
        let mut f = File::open(&path)?;
        let len = usize::try_from(f.metadata()?.len())?;
        let tail = 144 + 4 * n;
        ensure!(
            (tail..=tail + 8 + 4 * radix as usize).contains(&len) && len <= metrics::buffer() / 4,
            "map size mismatch"
        );
        let _temporary = Grant::new(len)?;
        let _space = Grant::new(12 * (n + 1) + 4096)?;
        let data = read(&mut f, 0, len)?;
        let hash = digest(&data);
        ensure!(
            hex(&hash) == std::fs::read_to_string(path.with_extension("sha256"))?.trim()
                && data[8..72].iter().all(|b| b.is_ascii_hexdigit())
                && data[72..136] == target[8..72]
                && i32at(&data, 140) == n as i32,
            "wrong target map"
        );
        let nw = i32at(target, 80);
        let mut orbitals = vec![0];
        let mut ranks = ranks;
        if &data[..8] == b"CI-MAP02" {
            ensure!(len >= tail + 8, "short shell map");
            ranks = i32at(&data, tail);
            let old = i32at(&data, tail + 4);
            ensure!(
                (1..=nw).contains(&old) && len == tail + 8 + 4 * old as usize,
                "orbital count mismatch"
            );
            for x in (tail + 8..len).step_by(4) {
                let j = i32at(&data, x);
                ensure!(
                    j > *orbitals.last().unwrap() && j <= nw,
                    "orbital order mismatch"
                );
                orbitals.push(j);
            }
        } else {
            ensure!(
                &data[..8] == b"CI-MAP01" && len == tail,
                "unknown map version"
            );
            orbitals.extend(1..=nw);
        }
        let size = i32at(&data, 136);
        ensure!(
            size > 0 && (1..=size).contains(&ranks) && ranks as usize <= metrics::buffer() / 4096,
            "source map exceeds available workspace"
        );
        let mut map = Vec::with_capacity(n + 1);
        map.push(0);
        let mut inverse = Vec::with_capacity(n);
        for k in 0..n {
            let j = i32at(&data, 144 + 4 * k);
            ensure!((0..=size).contains(&j), "invalid mapped CSF");
            if j > 0 {
                inverse.push((j, k as i32 + 1));
            }
            map.push(j);
        }
        inverse.sort_unstable();
        ensure!(
            !inverse.is_empty() && inverse.windows(2).all(|w| w[0].0 != w[1].0),
            "empty or non-injective CI map"
        );
        let source = if want_angular && ranks as usize <= metrics::buffer() / (2 * CHUNK) {
            discover(roots, name, -1, ranks, &data[8..72], radix, root, required)?
        } else {
            ensure!(!required, "explicit source exceeds map budget");
            Vec::new()
        };
        let mut id = Sha256::new();
        id.update(hash);
        for a in &source {
            ensure!(
                a.table.len() == 88
                    && u64at(&a.table, 8) == size as u64
                    && u64at(&a.header, 128) + 1 == orbitals.len() as u64,
                "source shape mismatch"
            );
            id.update(a.id);
        }
        Ok(Self {
            map,
            inverse,
            _space,
            orbitals,
            source_id: data[8..72].to_vec(),
            ranks,
            size,
            source,
            current: 0,
            id: id.finalize().into(),
        })
    }
    pub fn check(&mut self) -> Result<()> {
        for source in &mut self.source {
            source.check()?;
        }
        Ok(())
    }
    pub fn release_block(&mut self) {
        for a in &mut self.source {
            a.release_block();
        }
    }
    pub fn has_angular(&self) -> bool {
        !self.source.is_empty()
    }
    pub fn target(&self, old: i32) -> Option<i32> {
        target(&self.inverse, old)
    }
    pub fn identical_shells(&self, nw: i32) -> bool {
        self.orbitals.iter().copied().eq(0..=nw)
    }
    pub fn column(&self, ket: i32) -> Option<i32> {
        let old = self.map[ket as usize];
        (old > 0 && old <= self.current).then_some(old)
    }
    pub fn row(&mut self, bra: i32, row: &mut Row, matrix: &[i32]) -> Result<()> {
        let old = self.map[bra as usize];
        self.current = old;
        if old == 0 {
            return Ok(());
        }
        let r = (old as usize - 1) % self.source.len();
        let src = &mut self.source[r];
        src.row(
            1,
            old,
            self.size,
            row,
            &Selection {
                bra,
                matrix,
                inverse: Some(&self.inverse),
                partial: None,
            },
        )?;
        for t in row
            .t
            .values_mut()
            .chain(row.v.values_mut().flatten())
            .chain(row.singleton.values_mut())
        {
            for x in &mut t.l[..4] {
                *x = *self.orbitals.get(*x as usize).context("unbound orbital")?;
            }
        }
        Ok(())
    }
}
