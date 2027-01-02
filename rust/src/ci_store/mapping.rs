//! Directed CSF mappings between independently verified CI snapshots.
use super::{Grant, Row, files::*, metrics};
use anyhow::{Result, ensure};
use std::{fs::File, io::Read, path::Path};
pub fn i32at(b: &[u8], p: usize) -> i32 {
    i32::from_le_bytes(b[p..p + 4].try_into().unwrap())
}
pub fn u64at(b: &[u8], p: usize) -> u64 {
    u64::from_le_bytes(b[p..p + 8].try_into().unwrap())
}
pub struct Selection<'a> {
    pub bra: i32,
    pub matrix: &'a [i32],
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
    pub fn needs(&self, row: &Row, col: i32) -> bool {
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
pub struct Mapped {
    pub map: Vec<i32>,
    inverse: Vec<(i32, i32)>,
    _space: Grant,
    pub source_id: Vec<u8>,
    pub ranks: i32,
    pub size: i32,
    pub id: Hash,
    pub current: i32,
}
impl Mapped {
    pub fn open(folder: &Path, ranks: i32, target: &[u8], radix: i32) -> Result<Self> {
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
        let mut data = vec![0; len];
        f.read_exact(&mut data)?;
        let hash = digest(&data);
        ensure!(
            hex(&hash) == std::fs::read_to_string(path.with_extension("sha256"))?.trim()
                && data[8..72].iter().all(|b| b.is_ascii_hexdigit())
                && data[72..136] == target[8..72]
                && i32at(&data, 140) == n as i32,
            "wrong target map"
        );
        let nw = i32at(target, 80);
        if &data[..8] == b"CI-MAP02" {
            ensure!(
                len == tail + 8 + 4 * nw as usize && i32at(&data, tail + 4) == nw,
                "orbital count mismatch"
            );
            ensure!(i32at(&data, tail) == ranks, "source layout mismatch");
            for i in 0..nw as usize {
                ensure!(
                    i32at(&data, tail + 8 + i * 4) == i as i32 + 1,
                    "orbital order mismatch"
                );
            }
        } else {
            ensure!(
                &data[..8] == b"CI-MAP01" && len == tail,
                "unknown map version"
            );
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
        Ok(Self {
            map,
            inverse,
            _space,
            source_id: data[8..72].to_vec(),
            ranks,
            size,
            current: 0,
            id: hash,
        })
    }
    pub fn target(&self, old: i32) -> Option<i32> {
        target(&self.inverse, old)
    }
    pub fn column(&self, ket: i32) -> Option<i32> {
        let old = self.map[ket as usize];
        (old > 0 && old <= self.current).then_some(old)
    }
}
