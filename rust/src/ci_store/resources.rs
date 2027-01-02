// An elastic allowance is shared by all optional CI objects in this process.
// Charge before growth and return the reservation with its owning object.
// This ledger tracks workspace grants, not allocator internals or process RSS.
use anyhow::{Result, bail};
use std::cell::Cell;
#[derive(Default, Clone, Copy)]
struct Ledger {
    ceiling: usize,
    limit: usize,
    live: usize,
    peak: usize,
    released: u64,
    refusals: u64,
}
thread_local! { static STATE:Cell<Ledger>=Cell::new(Ledger::default()); }
pub fn init(room: i64) {
    let ceiling = match room {
        -2 => 256 << 20,
        x if x > 0 => (x as usize / 8).min(256 << 20),
        _ => 0,
    };
    let limit = std::env::var("RELATOM_CI_BUFFER_BYTES")
        .map_or(ceiling, |x| x.parse::<usize>().unwrap_or(0).min(ceiling));
    STATE.set(Ledger {
        ceiling,
        limit,
        ..Default::default()
    });
}
pub fn limit() -> usize {
    STATE.get().limit
}
pub fn available() -> usize {
    let s = STATE.get();
    s.limit.saturating_sub(s.live)
}
pub fn tighten(room: i64) {
    let mut s = STATE.get();
    if room != -2 {
        s.limit = s.limit.min(s.live.saturating_add(room.max(0) as usize));
        STATE.set(s);
    }
}
pub fn report() -> serde_json::Value {
    let s = STATE.get();
    serde_json::json!({"rank":super::metrics::rank(),"ceiling":s.ceiling,"limit":s.limit,"live":s.live,"peak":s.peak,"released":s.released,"refusals":s.refusals})
}
#[derive(Default)]
pub struct Grant(usize);
impl Grant {
    pub fn new(bytes: usize) -> Result<Self> {
        let mut grant = Self::default();
        grant.resize(bytes)?;
        Ok(grant)
    }
    pub fn resize(&mut self, bytes: usize) -> Result<()> {
        let mut s = STATE.get();
        if bytes > self.0 && bytes - self.0 > s.limit.saturating_sub(s.live) {
            s.refusals += 1;
            STATE.set(s);
            bail!(
                "CI workspace budget: wanted {bytes}, live {}, limit {}",
                s.live,
                s.limit
            );
        }
        s.released = s
            .released
            .saturating_add(self.0.saturating_sub(bytes) as u64);
        s.live = s.live - self.0 + bytes;
        s.peak = s.peak.max(s.live);
        STATE.set(s);
        self.0 = bytes;
        Ok(())
    }
    pub fn bytes(&self) -> usize {
        self.0
    }
}
impl Drop for Grant {
    fn drop(&mut self) {
        if self.0 != 0 {
            let _ = self.resize(0);
        }
    }
}
