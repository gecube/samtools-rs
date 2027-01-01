//! The allocator of the large buffers (macOS). The CRAM and BGZF code passes buffers of 0.1 to a few MB between
//! threads: one fills them, another compresses them, a third frees them. macOS's malloc puts such sizes into 4 MB
//! regions of the thread that allocates and keeps the regions once they are empty, so a run that had 93 MB allocated
//! held 197. Here a freed buffer goes to one list for all threads, by size, and the next one that fits takes it, its
//! pages already there. Smaller and larger sizes stay malloc's.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::UnsafeCell;
use std::ffi::{c_int, c_void};

unsafe extern "C" {
    fn mmap(addr: *mut c_void, len: usize, prot: c_int, flags: c_int, fd: c_int, offset: i64) -> *mut c_void;
    fn munmap(addr: *mut c_void, len: usize) -> c_int;
    /// os/lock.h; OS_UNFAIR_LOCK_INIT is 0.
    fn os_unfair_lock_lock(l: *mut u32);
    fn os_unfair_lock_unlock(l: *mut u32);
}
const PROT_READ_WRITE: c_int = 1 | 2;
const MAP_PRIVATE_ANON: c_int = 0x0002 | 0x1000;

/// The sizes taken: below, malloc's magazines do well; above, it maps each block by itself and can move it without
/// copying when it grows.
const MIN: usize = 128 << 10;
const MAX: usize = 16 << 20;
/// A block starts with its list's number, and while it is free with the next one's address; the caller's bytes start
/// here, aligned to as much.
const HEAD: usize = 128;
/// Four sizes to each power of two, from MIN to the first that holds MAX bytes.
const CLASSES: usize = 4 * 7 + 2;
/// A free block this many sizes larger than asked for still does: up to twice the size.
const FIT: usize = 4;
/// The most the lists hold; past it the size that has gone unused the longest gives its blocks back.
const IDLE_MAX: usize = 32 << 20;

/// The list of the smallest blocks for `size` bytes and the head.
fn class(size: usize) -> usize {
    let size = size + HEAD;
    let k = size.ilog2();
    (k - MIN.ilog2()) as usize * 4 + (size - (1 << k)).div_ceil(1 << (k - 2))
}

/// The size of the blocks of list `c`.
fn class_size(c: usize) -> usize {
    (MIN << (c / 4)) / 4 * (4 + c % 4)
}

struct Lists {
    /// The first free block of each size.
    head: [*mut u8; CLASSES],
    idle: usize,
    /// When a block of each size was last asked for, counted in requests (0: never), and the time before.
    used: [u64; CLASSES],
    now: u64,
}

pub struct Big {
    lock: UnsafeCell<u32>,
    lists: UnsafeCell<Lists>,
}

// SAFETY: the lists are only touched with the lock held.
unsafe impl Sync for Big {}

/// The list's number in a block's head.
unsafe fn number(b: *mut u8) -> *mut usize {
    b as *mut usize
}

/// The next free block's address in a free block's head.
unsafe fn next(b: *mut u8) -> *mut *mut u8 {
    unsafe { (b as *mut *mut u8).add(1) }
}

impl Big {
    pub const fn new() -> Big {
        Big {
            lock: UnsafeCell::new(0),
            lists: UnsafeCell::new(Lists { head: [std::ptr::null_mut(); CLASSES], idle: 0, used: [0; CLASSES], now: 0 }),
        }
    }

    fn with<T>(&self, f: impl FnOnce(&mut Lists) -> T) -> T {
        // SAFETY: the lock is never moved (a static), is taken once here, and `f` neither allocates nor panics.
        unsafe {
            os_unfair_lock_lock(self.lock.get());
            let r = f(&mut *self.lists.get());
            os_unfair_lock_unlock(self.lock.get());
            r
        }
    }

    fn ours(l: &Layout) -> bool {
        (MIN..=MAX).contains(&l.size()) && l.align() <= HEAD
    }

    /// Room for `size` bytes, and whether its pages are new (zero). Null when there is no memory.
    fn get(&self, size: usize) -> (*mut u8, bool) {
        let c = class(size);
        let b = self.with(|s| {
            s.now += 1;
            s.used[c] = s.now;
            let Some(f) = (c..CLASSES.min(c + FIT + 1)).find(|&f| !s.head[f].is_null()) else { return std::ptr::null_mut() };
            let b = s.head[f];
            // SAFETY: a free block of ours.
            s.head[f] = unsafe { next(b).read() };
            s.idle -= class_size(f);
            b
        });
        if !b.is_null() {
            // SAFETY: the block is larger than its head.
            return (unsafe { b.add(HEAD) }, false);
        }
        // SAFETY: a new private mapping, its head written before anyone else has it.
        unsafe {
            let b = mmap(std::ptr::null_mut(), class_size(c), PROT_READ_WRITE, MAP_PRIVATE_ANON, -1, 0);
            if b as isize == -1 {
                return (std::ptr::null_mut(), true);
            }
            let b = b as *mut u8;
            number(b).write(c);
            (b.add(HEAD), true)
        }
    }

    /// SAFETY: `p` is from `get` and no longer used.
    unsafe fn put(&self, p: *mut u8) {
        let mut out: [*mut u8; 8] = [std::ptr::null_mut(); 8];
        self.with(|s| {
            // SAFETY: the block's head is ours; a listed block is free.
            unsafe {
                let b = p.sub(HEAD);
                let c = number(b).read();
                next(b).write(s.head[c]);
                s.head[c] = b;
                s.idle += class_size(c);
                for o in out.iter_mut() {
                    if s.idle <= IDLE_MAX {
                        break;
                    }
                    let Some(m) = (0..CLASSES).filter(|&i| !s.head[i].is_null()).min_by_key(|&i| s.used[i]) else { break };
                    *o = s.head[m];
                    s.head[m] = next(*o).read();
                    s.idle -= class_size(m);
                }
            }
        });
        for b in out.into_iter().filter(|b| !b.is_null()) {
            // SAFETY: a mapping of get's, of its list's size, in no list any more.
            unsafe { munmap(b as *mut c_void, class_size(number(b).read())) };
        }
    }

    /// The bytes the block of `p` holds.
    /// SAFETY: `p` is from `get`.
    unsafe fn room(p: *mut u8) -> usize {
        class_size(unsafe { number(p.sub(HEAD)).read() }) - HEAD
    }
}

// SAFETY: a block comes from `get` or from System by its layout alone (`ours`), and goes back the same way.
unsafe impl GlobalAlloc for Big {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        if Self::ours(&l) { self.get(l.size()).0 } else { unsafe { System.alloc(l) } }
    }

    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        if !Self::ours(&l) {
            return unsafe { System.alloc_zeroed(l) };
        }
        let (p, new) = self.get(l.size());
        if !new {
            // SAFETY: the block has room for l.size() bytes.
            unsafe { p.write_bytes(0, l.size()) };
        }
        p
    }

    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        if Self::ours(&l) { unsafe { self.put(p) } } else { unsafe { System.dealloc(p, l) } }
    }

    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        // SAFETY: the caller's, as for alloc, dealloc and the copy of what both blocks hold.
        unsafe {
            let new = Layout::from_size_align_unchecked(n, l.align());
            match (Self::ours(&l), Self::ours(&new)) {
                (false, false) => System.realloc(p, l, n),
                (true, true) if (n..=4 * n).contains(&Self::room(p)) => p,
                _ => {
                    let q = self.alloc(new);
                    if !q.is_null() {
                        std::ptr::copy_nonoverlapping(p, q, l.size().min(n));
                        self.dealloc(p, l);
                    }
                    q
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn layout(n: usize) -> Layout {
        Layout::from_size_align(n, 8).unwrap()
    }

    /// Every size taken gets the smallest block that holds it and the head.
    #[test]
    fn classes() {
        assert_eq!(class(MAX), CLASSES - 1);
        for c in 0..CLASSES {
            let sz = class_size(c);
            if c > 0 {
                assert!(class_size(c - 1) < sz && sz <= class_size(c - 1) / 4 * 5);
            }
            // what fits it exactly, and one byte more
            assert_eq!(class(sz - HEAD), c);
            assert_eq!(class(sz - HEAD + 1), c + 1);
        }
        assert!(class_size(class(MIN)) <= MIN / 4 * 5);
    }

    /// A freed block serves the next request of its size or down to half of it, zeroed when zeros are asked for, and
    /// not one it is too small or too large for.
    #[test]
    fn blocks_are_reused() {
        let a = Big::new();
        // SAFETY: each block is used within its layout and freed once, with it.
        unsafe {
            let p = a.alloc(layout(1 << 20));
            assert_eq!(p as usize % HEAD, 0);
            p.write_bytes(7, 1 << 20);
            a.dealloc(p, layout(1 << 20));
            let q = a.alloc(layout((1 << 20) - 1000));
            assert_eq!(p, q);
            a.dealloc(q, layout((1 << 20) - 1000));
            let q = a.alloc_zeroed(layout(700 << 10));
            assert_eq!(p, q);
            assert!(std::slice::from_raw_parts(q, 700 << 10).iter().all(|&x| x == 0));
            a.dealloc(q, layout(700 << 10));
            for n in [2 << 20, 200 << 10] {
                let q = a.alloc(layout(n));
                assert_ne!(p, q);
                a.dealloc(q, layout(n));
            }
            // malloc's sizes do not come from here
            for n in [MIN - 1, MAX + 1] {
                let q = a.alloc(layout(n));
                q.write_bytes(1, n);
                a.dealloc(q, layout(n));
            }
            assert_eq!(a.with(|s| s.idle), [(1 << 20), 2 << 20, 200 << 10].iter().map(|&n| class_size(class(n))).sum());
        }
    }

    /// realloc keeps the bytes through every size, malloc's and back included.
    #[test]
    fn realloc_keeps_the_bytes() {
        let a = Big::new();
        let sizes = [10, MIN - 1, MIN, MIN + 50_000, 3 << 20, MAX, MAX + 1, 30 << 20, MAX - 5, 2 << 20, 500_000, MIN, 100];
        // SAFETY: as above.
        unsafe {
            let mut n = sizes[0];
            let mut p = a.alloc(layout(n));
            (0..n).for_each(|i| p.add(i).write(i as u8 ^ 0x5a));
            for &m in &sizes[1..] {
                p = a.realloc(p, layout(n), m);
                let k = n.min(m);
                assert!(std::slice::from_raw_parts(p, k).iter().enumerate().all(|(i, &x)| x == i as u8 ^ 0x5a), "{n} to {m}");
                (k..m).for_each(|i| p.add(i).write(i as u8 ^ 0x5a));
                n = m;
            }
            a.dealloc(p, layout(n));
        }
    }

    /// The lists hold IDLE_MAX at most: the sizes not asked for lately go first.
    #[test]
    fn idle_blocks_go_back() {
        let a = Big::new();
        // SAFETY: as above.
        unsafe {
            let old: Vec<_> = (0..3).map(|_| a.alloc(layout(5 << 20))).collect();
            old.into_iter().for_each(|p| a.dealloc(p, layout(5 << 20)));
            let new: Vec<_> = (0..60).map(|_| a.alloc(layout(1 << 20))).collect();
            for p in new {
                a.dealloc(p, layout(1 << 20));
                assert!(a.with(|s| s.idle) <= IDLE_MAX);
            }
            a.with(|s| {
                assert!(s.head[class(5 << 20)].is_null());
                assert!(!s.head[class(1 << 20)].is_null());
                assert!(s.idle > IDLE_MAX - (2 << 20));
            });
        }
    }

    /// Blocks handed from thread to thread hold what was written, and no block is given out twice.
    #[test]
    fn threads_share_blocks() {
        let a = &Big::new();
        let (tx, rx) = std::sync::mpsc::sync_channel::<(usize, usize, u64)>(16);
        let rx = &std::sync::Mutex::new(rx);
        std::thread::scope(|sc| {
            for t in 0..4u64 {
                let tx = tx.clone();
                sc.spawn(move || {
                    for i in 0..400u64 {
                        let n = MIN + ((i * 7919 + t * 104_729) % 40) as usize * 30_011;
                        let tag = t << 32 | i;
                        // SAFETY: the block is this thread's until it is sent.
                        unsafe {
                            let p = a.alloc(layout(n));
                            (p as *mut u64).write(tag);
                            (p.add(n - 8) as *mut u64).write_unaligned(!tag);
                            tx.send((p as usize, n, tag)).unwrap();
                        }
                    }
                });
                sc.spawn(move || {
                    for _ in 0..400 {
                        let (p, n, tag) = rx.lock().unwrap().recv().unwrap();
                        // SAFETY: the sender's block, this thread's now.
                        unsafe {
                            let p = p as *mut u8;
                            assert_eq!((p as *mut u64).read(), tag);
                            assert_eq!((p.add(n - 8) as *mut u64).read_unaligned(), !tag);
                            a.dealloc(p, layout(n));
                        }
                    }
                });
            }
        });
        assert!(a.with(|s| s.idle) <= IDLE_MAX);
    }
}
