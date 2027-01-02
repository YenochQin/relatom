// One-J cross-basis invariant pairs. The physical key still binds all
// corrections and the exact WFN. A negative entry always requests contraction.
use super::{
    Action, Snapshot,
    angular::{Mapped, i32at},
    metrics,
};
use anyhow::{Context, Result, ensure};
pub fn read(src: &mut Snapshot, block: i32, bra: i32, actions: &mut Vec<Action>) -> Result<()> {
    let mut head = [0; 12];
    src.read(&mut head)?;
    let count = i32at(&head, 8);
    ensure!(
        i32at(&head, 0) == block && i32at(&head, 4) == bra && (1..=bra).contains(&count),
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
        actions.push(Action { v, col, pad: 0 });
        last = j;
    }
    ensure!(
        actions.last().unwrap().col == -bra,
        "diagonal not marked for reconstruction"
    );
    Ok(())
}
pub struct Shard {
    src: Snapshot,
    offsets: Vec<u64>,
    shells: [u8; 32],
    _space: super::Grant,
}
impl Shard {
    pub fn open(mut src: Snapshot, rank: i32, map: &Mapped) -> Result<Self> {
        let rows = (map.size as usize).div_ceil(map.ranks as usize);
        let _space = super::Grant::new(8 * rows + 256)?;
        let mut offsets = Vec::with_capacity(rows);
        let mut shells = [0; 32];
        src.read(&mut shells)?;
        for bra in (rank + 1..=map.size).step_by(map.ranks as usize) {
            let at = src.tell();
            let mut head = [0; 12];
            src.read(&mut head)?;
            let n = i32at(&head, 8);
            ensure!(
                i32at(&head, 0) == 1 && i32at(&head, 4) == bra && (1..=bra).contains(&n),
                "invalid mapped row"
            );
            offsets.push(at);
            src.seek(at + 12 + 12 * n as u64)?;
        }
        src.done()?;
        Ok(Self {
            src,
            offsets,
            shells,
            _space,
        })
    }
    pub fn load(&mut self, map: &Mapped, mask: [u8; 32], actions: &mut Vec<Action>) -> Result<()> {
        if self.shells != mask {
            return Ok(());
        }
        let row = map.current;
        let at = self.offsets[((row - 1) / map.ranks) as usize];
        self.src.seek(at)?;
        let mut head = [0; 12];
        self.src.read(&mut head)?;
        if i32at(&head, 8) as usize > metrics::buffer() / 128 {
            return Ok(());
        }
        self.src.seek(at)?;
        read(&mut self.src, 1, row, actions)
    }
    pub fn check(&self) -> Result<()> {
        self.src.pin.check()
    }
}
