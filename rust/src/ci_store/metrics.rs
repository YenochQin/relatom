use std::{
    cell::{Cell, RefCell},
    fs,
    time::Instant,
};
thread_local! {
    static RANK:Cell<i32>=const{Cell::new(0)};
    static SPACE:Cell<(u64,u64)>=const{Cell::new((0,0))};

    static SLICE:Cell<usize>=const{Cell::new(0)};
    static WINDOW:Cell<usize>=const{Cell::new(usize::MAX)};
    static COUNTS:Cell<[u64;4]>=const{Cell::new([0;4])};
    static LAST:RefCell<Option<(Instant,i32,i32,[u64;4],u64)>>=const{RefCell::new(None)};
}
pub fn reservation(allocated: u64, free: u64) {
    SPACE.set((allocated, free));
}
pub use super::resources::limit as buffer;
pub fn rank() -> i32 {
    RANK.get()
}
pub fn set_room(room: i64, rank: i32) {
    RANK.set(rank);
    SPACE.set((0, 0));
    super::resources::init(room);
    WINDOW.set(
        std::env::var("RELATOM_CI_WINDOW_TERMS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(usize::MAX),
    );
}
pub fn slice() {
    SLICE.set(SLICE.get() + 1);
}
pub fn window_limit() -> usize {
    WINDOW.get()
}
pub fn add(field: usize, amount: u64) {
    let mut a = COUNTS.get();
    a[field] = a[field].saturating_add(amount);
    COUNTS.set(a);
}
fn sample(path: &str, key: &str) -> u64 {
    fs::read_to_string(path)
        .ok()
        .and_then(|data| {
            data.lines().find_map(|line| {
                line.strip_prefix(key)?
                    .split_whitespace()
                    .next()?
                    .parse()
                    .ok()
            })
        })
        .unwrap_or(0)
}
#[unsafe(no_mangle)]
pub extern "C" fn ci_stage(phase: i32, rank: i32) {
    RANK.set(rank);
    if std::env::var_os("RELATOM_CI_METRICS").is_none() {
        return;
    }
    let now = Instant::now();
    let mut clock = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    let cpu = if unsafe { libc::clock_gettime(libc::CLOCK_PROCESS_CPUTIME_ID, &mut clock) } == 0 {
        clock.tv_sec as u64 * 1_000_000_000 + clock.tv_nsec as u64
    } else {
        0
    };
    let io =
        ["read_bytes:", "write_bytes:", "rchar:", "wchar:"].map(|k| sample("/proc/self/io", k));
    let stats = COUNTS.replace([0; 4]);
    LAST.with_borrow_mut(|s| {
        if let Some((begin,id,r,old,initial_cpu))=s.take(){
            let stage=["end","discover","validate","restore","precompute","local","assembly","solve","save","publish","other"][id as usize];
            let delta:[u64;4]=std::array::from_fn(|i|io[i].saturating_sub(old[i]));
            let (allocated,free)=SPACE.get();
            let report=serde_json::json!({
                "rank":r,"cpu_ns":cpu.saturating_sub(initial_cpu), "stage":stage,"wall_ns":now.duration_since(begin).as_nanos() as u64,
                "rss_peak_kib":sample("/proc/self/status","VmHWM:"),"device_read":delta[0],"device_write":delta[1],
                "logical_read":delta[2],"logical_write":delta[3],"checked_bytes":stats[0],"skipped_bytes":stats[1],
                "window_slices":SLICE.replace(0),"ranges":stats[2],"decoded":stats[3],"buffer_limit":buffer(),
                "last_root_allocated":allocated,"last_disk_free":free,
                "disk_guard":super::disk::guard(),"workspace":super::resources::report()
            });
            use std::io::Write;
            let _=std::io::stderr().write_all(format!("CI_METRIC {report}\n").as_bytes());
        }
        if phase!=0{*s=Some((now,phase,rank,io,cpu))}
    });
}
