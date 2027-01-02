// Decode the native position-window stream in column order. The external
// index contains direction and sequence, never a second copy of a main weight.
use super::files::*;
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
    digest(&[b"ci-order-v1".as_slice(), &header[..160], &header[168..]].concat())
}
const CHUNK: usize = 1024 * 1024;
pub fn prove(path: &Path, order: Option<Sink>) -> Result<()> {
    let mut pin = Pin::open(path)?;
    let header = read(&mut pin.file, 0, 184)?;
    let mut out = Sink::new(&proof_path(path), proof_key(&header), i64::MAX as u64)?;
    let mut data = vec![0; CHUNK];
    pin.file.rewind()?;
    let len = pin.file.metadata()?.len();
    let mut left = len;
    out.put(&len.to_le_bytes())?;
    while left > 0 {
        let n = left.min(CHUNK as u64) as usize;
        pin.file.read_exact(&mut data[..n])?;
        out.put(&digest(&data[..n]))?;
        left -= n as u64;
    }
    pin.check()?;
    if let Some(index) = order {
        optional(index.finish());
    }
    out.finish()
}

pub struct Producer {
    pub order: Option<Sink>,
    pub path: PathBuf,
    pub parent: Option<Index>,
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
            optional(Sink::new(&order_path(root, key), key, limit))
        };
        Self {
            order,
            path,
            parent,
        }
    }
    pub fn push(&mut self, b: &[u8]) {
        if let Some(out) = self.order.as_mut() {
            if let Err(e) = out.put(b) {
                eprintln!("CI order discarded: {e}");
                self.order = None;
            }
        }
    }
    pub fn inherit(&mut self, block: i32, parent: i32, map: &[i32]) -> Result<()> {
        let Some(index) = self.parent.as_mut() else {
            return Ok(());
        };
        let Some(range) = index.ranges.get(&parent).copied() else {
            return Ok(());
        };
        let mut off = range.0;
        while off < range.1 {
            let mut record = index.record(off)?;
            record[..4].copy_from_slice(&block.to_le_bytes());
            if i32at(&record, 8) > 0 {
                for x in &mut record[12..16] {
                    *x = u8::try_from(
                        *map.get((*x as usize).checked_sub(1).context("orbital zero")?)
                            .context("parent orbital")?,
                    )?;
                }
            }
            if let Some(out) = self.order.as_mut() {
                out.put(&record)?;
            }
            off += RECORD;
        }
        index.src.pin.check()
    }
}
// Fixed record: block, column, row (zero starts covered column), a,b,c,d,k,
// supplemental flag, two spare bytes and a weight only for omitted monopoles.
// Ordinary records leave the weight field zero. Record size 28.
pub const RECORD: u64 = 28;
pub struct Index {
    src: Snapshot,
    ranges: HashMap<i32, (u64, u64)>,
    pos: u64,
}
impl Index {
    fn open(root: &Path, header: &[u8]) -> Result<Self> {
        let key = order_key(header);
        let src = Snapshot::open(&order_path(root, key), key)?;
        ensure!(src.len % RECORD == 0, "truncated order index");
        let mut index = Self {
            src,
            ranges: HashMap::new(),
            pos: 0,
        };
        let mut offset = 0;
        let mut prev = (0, 0, 0);
        while offset < index.src.len {
            let rec = index.record(offset)?;
            let (b, i, j) = (i32at(&rec, 0), i32at(&rec, 4), i32at(&rec, 8));
            ensure!(
                b > 0
                    && i > 0
                    && j >= 0
                    && j <= i
                    && (b, i, j) >= prev
                    && ((b, i) == (prev.0, prev.1)) == (j != 0),
                "invalid order coverage"
            );
            index.ranges.entry(b).or_insert((offset, 0)).1 = offset + RECORD;
            prev = (b, i, j);
            offset += RECORD;
        }
        Ok(index)
    }
    fn record(&mut self, off: u64) -> Result<[u8; 28]> {
        let mut data = [0; 28];
        let at = 80 + off;
        if self.src.pin.file.stream_position()? != at {
            self.src.pin.file.seek(SeekFrom::Start(at))?;
        }
        self.src.read(&mut data)?;
        Ok(data)
    }
    fn column(&mut self, b: i32, i: i32) -> Result<Option<Vec<[u8; 28]>>> {
        let mut v = Vec::new();
        while self.pos < self.src.len {
            let x = self.record(self.pos)?;
            let k = (i32at(&x, 0), i32at(&x, 4));
            if k > (b, i) {
                break;
            }
            self.pos += RECORD;
            if k == (b, i) {
                ensure!(v.len() < 4_000_000, "order column too large");
                v.push(x);
            }
        }
        Ok((!v.is_empty()).then_some(v))
    }
}

use super::{Row, Term};
struct Checked {
    pin: Pin,
    chunks: Vec<Hash>,
    offset: u64,
    page: u64,
    bytes: Vec<u8>,
    len: u64,
}
impl Checked {
    fn get(&mut self, n: usize) -> Result<Vec<u8>> {
        ensure!(
            n <= 128 * 1024 * 1024 && self.offset <= self.len && n as u64 <= self.len - self.offset,
            "invalid angular extent"
        );
        let mut v = Vec::with_capacity(n);
        while v.len() < n {
            let page = self.offset / CHUNK as u64;
            if self.page != page {
                let at = page * CHUNK as u64;
                self.bytes = read(
                    &mut self.pin.file,
                    at,
                    (self.len - at).min(CHUNK as u64) as usize,
                )?;
                ensure!(
                    digest(&self.bytes) == self.chunks[page as usize],
                    "angular chunk digest mismatch"
                );
                self.page = page;
            }
            let start = (self.offset % CHUNK as u64) as usize;
            let m = (n - v.len()).min(self.bytes.len() - start);
            v.extend(&self.bytes[start..start + m]);
            self.offset += m as u64;
        }
        Ok(v)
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
    pending: std::collections::VecDeque<(usize, i32, i32, f64)>,
    rows: Vec<i32>,
    tail: u64,
    records: u64,
    expected: u64,
    found: usize,
}
pub struct Angular {
    next: i32,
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
        page: u64::MAX,
        bytes: Vec::new(),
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
) -> Result<Option<Angular>> {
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
            let mut local = None;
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
                if k == rank {
                    let index = Index::open(root, &h).ok();
                    local = Some(Angular {
                        next: k + 1,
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
            Ok((
                local.context("missing local rank")?,
                Hash::from(id.finalize()),
            ))
        })();
        match candidate {
            Ok((angular, key)) => {
                eprintln!(
                    "CI angular candidate {} set={} index={}",
                    dir.display(),
                    hex(&key),
                    angular.index.is_some()
                );
                sets.push((angular, key));
            }
            Err(e) => eprintln!("CI angular miss {}: {e:#}", dir.display()),
        }
    }
    if sets.is_empty() {
        ensure!(!explicit, "explicit angular source unavailable");
        return Ok(None);
    }
    ensure!(
        sets.iter().all(|v| v.1 == sets[0].1),
        "ambiguous angular source; select one explicit root"
    );
    Ok(Some(sets.remove(0).0))
}

impl Angular {
    pub fn check(&mut self) -> Result<()> {
        self.file.pin.check()?;
        if let Some(i) = &self.index {
            i.src.pin.check()?;
        }
        Ok(())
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
        self.file.offset = u64at(b, 64);
        self.block = block;
        Ok(())
    }
    fn window(&mut self) -> Result<()> {
        let b = &mut self.block;
        let h = self.file.get(16)?;
        let n = i32at(&h, 0) as usize;
        let count = i32at(&h, 4) as usize;
        let groups = i32at(&h, 8) as usize;
        let field = i32at(&h, 12);
        let width = 1usize << (i32at(&self.header, 84) - 100);
        ensure!(
            n > 0
                && n == width.min(*b.ends.last().unwrap() - b.base)
                && groups <= count
                && count <= i32::MAX as usize
                && (groups..=groups * 2).contains(&(field.unsigned_abs() as usize)),
            "invalid or oversized window"
        );
        let rows = self.file.padded(n * 4)?;
        b.rows = (0..n).map(|i| i32at(&rows, i * 4)).collect();
        let words = self.file.padded(field.unsigned_abs() as usize * 4)?;
        let mut words = words
            .chunks_exact(4)
            .map(|x| u32::from_le_bytes(x.try_into().unwrap()) as usize);
        // Keep scalar coverage even when an ordered vector window would
        // exceed the bounded workspace. No V payload survives this downgrade.
        if count > 4_194_304 && self.index.is_some() {
            eprintln!("CI large angular window: retaining scalar coverage only");
            self.index = None;
        }
        let mut terms = Vec::with_capacity(if self.index.is_some() { count } else { 0 });
        let cap = i32at(&self.header, 80) as usize;
        let (mut left, mut prev, mut ng, mut last) = (0, 0, 0, 0);
        let mut group = (0, 0, 0);
        for j in (0..count).step_by(cap) {
            let len = cap.min(count - j);
            let pos = self.file.padded(len * 3)?;
            let data = self.file.get(len * 8)?;
            for k in 0..len {
                if left == 0 {
                    let w = words.next().context("short window directory")?;
                    let slot = if field < 0 { w } else { w & 0x1fffff };
                    group = *b.dict.get(slot).context("invalid slot")?;
                    ensure!(group.2 > prev && slot <= b.found + 1, "invalid group order");
                    b.found = b.found.max(slot);
                    prev = group.2;
                    ng += 1;
                    last = 0;
                    left = if field < 0 || w >> 21 == 0 {
                        words.next().context("missing extent")?
                    } else {
                        w >> 21
                    };
                    ensure!(left > 0 && left <= count - j - k, "invalid extent");
                }
                let p = pos[k * 3] as usize
                    + (pos[k * 3 + 1] as usize) * 256
                    + (pos[k * 3 + 2] as usize) * 65536;
                let v = f64::from_bits(u64at(&data, k * 8));
                ensure!(
                    p < n && p >= last && v.is_finite() && v.abs() > 1e-12,
                    "invalid angular operand"
                );
                if group.0 == 31 || self.index.is_some() {
                    terms.push((p, group.0, group.1, v));
                }
                left -= 1;
                last = p;
            }
        }
        ensure!(
            left == 0 && ng == groups && words.next().is_none() && self.file.offset <= b.tail,
            "inconsistent window"
        );
        terms.sort_by_key(|x| x.0);
        b.pending = terms.into();
        b.records += count as u64;
        Ok(())
    }
    pub fn row(&mut self, block: i32, i: i32, n: i32, row: &mut Row) -> Result<()> {
        if self.block.number != block {
            self.begin(block, n)?;
        }
        let local = ((i - 1) / i32at(&self.header, 92)) as usize;
        let mut values: HashMap<(i32, i32, i32), std::collections::VecDeque<f64>> = HashMap::new();
        let mut previous = 0;
        for p in self.block.ends[local]..self.block.ends[local + 1] {
            if p == self.block.base + self.block.rows.len() {
                self.block.base = p;
                self.window()?;
            }
            let b = &mut self.block;
            let position = p - b.base;
            let j = b.rows[position];
            ensure!(j > previous && j <= i, "angular row order");
            previous = j;
            while b.pending.front().is_some_and(|x| x.0 == position) {
                let (_, unit, label, v) = b.pending.pop_front().unwrap();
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
                }
            }
        }
        ensure!(previous == i, "missing angular diagonal");
        if local + 2 == self.block.ends.len() {
            ensure!(
                self.file.offset == self.block.tail
                    && self.block.records == self.block.expected
                    && self.block.found + 1 == self.block.dict.len(),
                "incomplete angular block"
            );
        }
        row.scalar = true;
        let Some(index) = self.index.as_mut() else {
            return Ok(());
        };
        let Some(records) = index.column(block, i)? else {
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
    map: Vec<i32>,
    size: i32,
    source: Vec<Angular>,
    pub id: Hash,
    current: i32,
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
    ) -> Result<Self> {
        ensure!(i32at(target, 84) == 1, "mapping requires one target block");
        let path = folder.join("ci-map.bin");
        let n = usize::try_from(i32at(target, 76))?;
        let mut f = File::open(&path)?;
        ensure!(
            f.metadata()?.len() == (144 + 4 * n) as u64,
            "map size mismatch"
        );
        let data = read(&mut f, 0, 144 + 4 * n)?;
        let hash = digest(&data);
        ensure!(
            hex(&hash) == std::fs::read_to_string(path.with_extension("sha256"))?.trim()
                && &data[..8] == b"CI-MAP01"
                && data[72..136] == target[8..72]
                && i32at(&data, 140) == n as i32,
            "wrong target map"
        );
        let size = i32at(&data, 136);
        ensure!(size > 0, "invalid source size");
        let mut map = vec![0];
        let mut seen = std::collections::HashSet::new();
        for k in 0..n {
            let j = i32at(&data, 144 + 4 * k);
            ensure!(
                j == 0 || (j > 0 && j <= size && seen.insert(j)),
                "non-injective CI map"
            );
            map.push(j);
        }
        let mut source = Vec::new();
        let mut id = Sha256::new();
        id.update(hash);
        for rank in 0..ranks {
            let a = discover(roots, name, rank, ranks, &data[8..72], radix, root, true)?
                .context("missing angular source")?;
            ensure!(
                a.table.len() == 88
                    && u64at(&a.table, 8) == size as u64
                    && u64at(&a.header, 128) == i32at(target, 80) as u64,
                "source shape mismatch"
            );
            if let Some(first) = source.first() {
                let first: &Angular = first;
                ensure!(first.id == a.id, "generation changed");
            }
            id.update(a.id);
            source.push(a);
        }
        Ok(Self {
            map,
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
    pub fn column(&self, ket: i32) -> Option<i32> {
        let old = self.map[ket as usize];
        (old > 0 && old <= self.current).then_some(old)
    }
    pub fn row(&mut self, bra: i32, row: &mut Row) -> Result<()> {
        let old = self.map[bra as usize];
        self.current = old;
        if old == 0 {
            return Ok(());
        }
        let r = (old as usize - 1) % self.source.len();
        let src = &mut self.source[r];
        if src.next > old {
            src.block = Block::default();
            src.next = r as i32 + 1;
            if let Some(index) = src.index.as_mut() {
                index.pos = 0;
            }
        }
        // Rewind on a reversed traversal, never transpose a CSF pair.
        while src.next < old {
            src.row(1, src.next, self.size, &mut Row::default())?;
            src.next += i32at(&src.header, 92);
        }
        src.row(1, old, self.size, row)?;
        src.next += i32at(&src.header, 92);
        Ok(())
    }
}
