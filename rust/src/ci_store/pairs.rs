// Signed entries use positive columns for invariant values, negative for
// mandatory reconstruction. Only a fully bound, directed row licenses zeros.
use super::{
    Action, Grant, Snapshot,
    mapping::{Mapped, i32at},
    metrics,
};
use anyhow::{Context, Result, ensure};

pub fn read(
    src: &mut Snapshot,
    block: i32,
    bra: i32,
    actions: &mut Vec<Action>,
    skip: bool,
) -> Result<()> {
    let mut head = [0; 12];
    src.read(&mut head)?;
    let count = i32at(&head, 8);
    ensure!(
        i32at(&head, 0) == block && i32at(&head, 4) == bra && (1..=bra).contains(&count),
        "invalid invariant row"
    );
    if skip {
        metrics::add(1, count as u64 * 12);
        return src.seek(src.tell() + count as u64 * 12);
    }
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
        actions.push(Action { v, col, pad: 0 });
        last = j;
    }
    ensure!(
        actions.last().unwrap().col == -bra,
        "diagonal not marked for reconstruction"
    );
    Ok(())
}

// Single-J objects append one offset per local bra and an end sentinel.
// The size and layout are authenticated by the object key. Do not walk
// every source row just to locate the rows owned by this target rank.
#[derive(Default)]
pub struct Directory {
    offsets: Vec<u64>,
    rows: usize,
    _space: Grant,
}
impl Directory {
    pub fn new(n: i32, rank: i32, ranks: i32) -> Result<Self> {
        ensure!(
            n >= ranks && (0..ranks).contains(&rank),
            "invalid pair layout"
        );
        let rows = ((n - 1 - rank) / ranks + 1) as usize;
        let _space = Grant::new((rows + 1) * 8)?;
        Ok(Self {
            offsets: Vec::with_capacity(rows + 1),
            rows,
            _space,
        })
    }
    pub fn record(&mut self, w: &super::Sink) {
        self.offsets.push(w.payload_size());
    }
    pub fn append(&self, w: &mut super::Sink) -> Result<()> {
        ensure!(
            self.offsets.len() == self.rows && self.offsets.first() == Some(&32),
            "incomplete pair directory"
        );
        let end = w.payload_size();
        for v in &self.offsets {
            w.put(&v.to_le_bytes())?;
        }
        w.put(&end.to_le_bytes())
    }
    pub fn load(&mut self, src: &mut Snapshot, rank: i32, ranks: i32, raw: bool) -> Result<()> {
        let end = src
            .len
            .checked_sub(8 * (self.rows + 1) as u64)
            .context("short pair directory")?;
        src.seek(end)?;
        for i in 0..=self.rows {
            let mut b = [0; 8];
            src.read(&mut b)?;
            let off = u64::from_le_bytes(b);
            ensure!(off <= end && (i != 0 || off == 32), "invalid pair offset");
            if let Some(&previous) = self.offsets.last() {
                let length = off.checked_sub(previous).context("reversed pair offsets")?;
                let bra = 1 + rank as u64 + (i - 1) as u64 * ranks as u64;
                if raw {
                    ensure!(
                        length >= 24 && length % 4 == 0,
                        "invalid angular row extent"
                    );
                } else {
                    ensure!(
                        length % 12 == 0 && (24..=12 * (bra + 1)).contains(&length),
                        "invalid pair extent"
                    );
                }
            }
            self.offsets.push(off);
        }
        ensure!(
            self.offsets.last() == Some(&end),
            "pair directory sentinel mismatch"
        );
        src.done()?;
        src.seek(0)
    }
    fn range(&self, index: usize) -> Result<(u64, u64)> {
        let p = self
            .offsets
            .get(index..index + 2)
            .context("missing source row")?;
        Ok((p[0], p[1]))
    }
    pub fn position(
        &self,
        src: &mut Snapshot,
        bra: i32,
        rank: i32,
        ranks: i32,
        skip: bool,
    ) -> Result<u64> {
        ensure!(bra > rank && (bra - 1) % ranks == rank, "wrong row owner");
        let (a, b) = self.range(((bra - 1) / ranks) as usize)?;
        if skip {
            metrics::add(1, b - a);
        }
        src.seek(if skip { b } else { a })?;
        Ok(b)
    }
    pub fn row(
        &self,
        src: &mut Snapshot,
        bra: i32,
        rank: i32,
        ranks: i32,
        actions: &mut Vec<Action>,
        skip: bool,
    ) -> Result<()> {
        let b = self.position(src, bra, rank, ranks, skip)?;
        if skip {
            return Ok(());
        }
        read(src, 1, bra, actions, false)?;
        ensure!(src.tell() == b, "pair row disagrees with directory");
        Ok(())
    }
    pub fn finish(&self, src: &mut Snapshot) -> Result<()> {
        ensure!(
            self.offsets.last() == Some(&src.tell()),
            "incomplete pair traversal"
        );
        src.seek(src.len)?;
        src.done()
    }
}

pub struct Shard {
    pub src: Snapshot,
    directory: Directory,
    shells: [u8; 32],
    rank: i32,
}
impl Shard {
    pub fn open(mut src: Snapshot, rank: i32, map: &Mapped, raw: bool) -> Result<Self> {
        let mut directory = Directory::new(map.size, rank, map.ranks)?;
        directory.load(&mut src, rank, map.ranks, raw)?;
        let mut shells = [0; 32];
        src.read(&mut shells)?;
        Ok(Self {
            src,
            directory,
            shells,
            rank,
        })
    }
    pub fn raw_row(&mut self, map: &Mapped, mask: [u8; 32]) -> Result<(u64, bool)> {
        let end =
            self.directory
                .position(&mut self.src, map.current, self.rank, map.ranks, false)?;
        Ok((end, self.shells == mask))
    }
    pub fn load(
        &mut self,
        map: &Mapped,
        bra: i32,
        mask: [u8; 32],
        actions: &mut Vec<Action>,
    ) -> Result<bool> {
        if self.shells != mask {
            return Ok(false);
        }
        self.directory.row(
            &mut self.src,
            map.current,
            self.rank,
            map.ranks,
            actions,
            false,
        )?;
        // Filter in source coordinates before sorting in target order.
        // Holes and reversals are NOT materialised as zeros. The caller
        // consults the same map before interpreting a gap in this list.
        actions.retain_mut(|a| {
            let Some(j) = map.target(a.col.abs()) else {
                return false;
            };
            if j > bra {
                return false;
            }
            a.col = j * a.col.signum();
            true
        });
        actions.sort_unstable_by_key(|x| x.col.abs());
        ensure!(
            actions.last().is_some_and(|a| a.col == -bra),
            "missing mapped diagonal"
        );
        Ok(true)
    }
    pub fn check(&self) -> Result<()> {
        self.src.pin.check()
    }
}
