//! Iteration order of libstdc++'s default unordered containers for size_t.
//! The extractor greedily claims corners in this order. Each new bucket
//! goes at the front; within a bucket, newer entries come first.

const BUCKETS: &[usize] = &[
    13, 29, 59, 127, 257, 541, 1109, 2357, 5087, 10273, 20753, 42043, 85229, 172933, 351061,
    712697, 1447153, 2938679, 5967347, 12117689, 24607243, 49969847, 101473717, 206062531,
    418451333, 849749479, 1725587117, 3504151727,
];

// Batch version for maps with distinct keys, no erasures until traversal.
pub(super) fn traversal(mut keys: Vec<usize>) -> Vec<usize> {
    for &size in BUCKETS {
        let n = keys.len().min(size);
        let mut heads = vec![usize::MAX; size];
        let mut next = Vec::with_capacity(n);
        let mut buckets = Vec::new();
        for (i, &key) in keys[..n].iter().enumerate() {
            let bucket = key % size;
            if heads[bucket] == usize::MAX {
                buckets.push(bucket);
            }
            next.push(std::mem::replace(&mut heads[bucket], i));
        }
        let mut reordered = Vec::with_capacity(n);
        for bucket in buckets.into_iter().rev() {
            let mut i = heads[bucket];
            while i != usize::MAX {
                reordered.push(keys[i]);
                i = next[i];
            }
        }
        keys[..n].copy_from_slice(&reordered);
        if n == keys.len() {
            break;
        }
    }
    keys
}

// Neighbor sets are small, but undergo repeated insertions and erasures.
#[derive(Clone, Default)]
pub(super) struct Neighbors {
    pub keys: Vec<usize>,
    growth: usize,
}

impl std::ops::Deref for Neighbors {
    type Target = [usize];
    fn deref(&self) -> &Self::Target {
        &self.keys
    }
}

impl Neighbors {
    pub fn remove(&mut self, key: &usize) -> bool {
        if let Some(i) = self.iter().position(|k| k == key) {
            self.keys.remove(i);
            true
        } else {
            false
        }
    }

    pub fn insert(&mut self, key: usize) -> bool {
        if self.contains(&key) {
            return false;
        }
        if self.len() == BUCKETS[self.growth] {
            self.growth += 1;
            for k in std::mem::take(&mut self.keys) {
                self.insert(k);
            }
        }
        let size = BUCKETS[self.growth];
        let i = self
            .iter()
            .position(|k| k % size == key % size)
            .unwrap_or(0);
        self.keys.insert(i, key);
        true
    }
}
