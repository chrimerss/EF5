//! Runs tasks on several threads, which take them in order.

use std::sync::Mutex;
use std::thread;

pub fn run<T: Send>(threads: usize, tasks: Vec<T>, work: impl Fn(T) + Sync) {
    if threads <= 1 {
        for task in tasks {
            work(task);
        }
        return;
    }
    let queue = Mutex::new(tasks.into_iter());
    let drain = || {
        loop {
            // The lock is free again before the work starts
            let task = queue.lock().unwrap().next();
            match task {
                Some(task) => work(task),
                None => break,
            }
        }
    };
    thread::scope(|scope| {
        for _ in 1..threads {
            scope.spawn(&drain);
        }
        drain();
    });
}

/// The length of each part, for about `parts` parts.
pub fn part_len(len: usize, parts: usize) -> usize {
    len.div_ceil(parts.max(1)).max(1)
}
