//! Integrand abstraction shared by the scalar and batch rules.
//!
//! Every fixed-node rule is written once, as a function generic over
//! [`Integrand`], and computes $\sum_i w_i f(x_i)$ through
//! [`Integrand::accumulate`]. The public scalar rules wrap the user's
//! `Fn(F) -> F` in [`Scalar`]; the `_batch` rules wrap the user's
//! `FnMut(&mut [F])` in [`Batch`].

use std::ops::Range;

use num::Float;

/// Maximum number of nodes passed to a batch integrand in a single call.
pub const CHUNK_SIZE: usize = 2048;

/// An integrand that can be evaluated on a range of indexed nodes.
pub trait Integrand<F: Float> {
    /// Adds $\sum_{i \in \text{range}} \text{weight}(i)_k \\, f(\text{node}(i))$
    /// to `sums[k]` for every weight set `k`, accumulating in `f64`.
    fn accumulate<const W: usize>(
        &mut self,
        range: Range<usize>,
        node: impl Fn(usize) -> F,
        weight: impl Fn(usize) -> [f64; W],
        sums: &mut [f64; W],
    );

    /// Convenience wrapper: $\sum_{i < \text{total}} w_i f(x_i)$ for each weight set.
    #[inline]
    fn weighted_sums<const W: usize>(
        &mut self,
        total: usize,
        node: impl Fn(usize) -> F,
        weight: impl Fn(usize) -> [f64; W],
    ) -> [f64; W] {
        let mut sums = [0.0_f64; W];
        self.accumulate(0..total, node, weight, &mut sums);
        sums
    }
}

#[inline]
fn add_weighted<const W: usize>(sums: &mut [f64; W], w: [f64; W], fx: f64) {
    for (s, wk) in sums.iter_mut().zip(w) {
        *s += wk * fx;
    }
}

/// Adds the weighted values of one chunk to `sums`.
///
/// Never inlined: inside a large caller, the compiler may keep the running
/// totals on the stack instead of in registers, which makes this loop several
/// times slower.
#[inline(never)]
fn add_chunk<F: Float, const W: usize>(
    values: &[F],
    weight: impl Fn(usize) -> [f64; W],
    sums: &mut [f64; W],
) {
    let mut totals = *sums;
    for (j, fx) in values.iter().enumerate() {
        let fx = fx.to_f64().expect("failed to convert f(x) to f64");
        add_weighted(&mut totals, weight(j), fx);
    }
    *sums = totals;
}

/// Point-wise integrand `Fn(F) -> F`, evaluated one node at a time.
pub struct Scalar<Func>(pub Func);

impl<F, Func> Integrand<F> for Scalar<Func>
where
    F: Float,
    Func: Fn(F) -> F,
{
    #[inline]
    fn accumulate<const W: usize>(
        &mut self,
        range: Range<usize>,
        node: impl Fn(usize) -> F,
        weight: impl Fn(usize) -> [f64; W],
        sums: &mut [f64; W],
    ) {
        for i in range {
            let fx = (self.0)(node(i))
                .to_f64()
                .expect("failed to convert f(x) to f64");
            add_weighted(sums, weight(i), fx);
        }
    }
}

/// Slice integrand `FnMut(&mut [F])` that overwrites each node with its value.
///
/// Nodes are evaluated in chunks of at most [`CHUNK_SIZE`] through a scratch
/// buffer that is allocated lazily and reused across calls.
pub struct Batch<F, Func> {
    func: Func,
    buf: Vec<F>,
}

impl<F, Func> Batch<F, Func> {
    pub fn new(func: Func) -> Self {
        Batch {
            func,
            buf: Vec::new(),
        }
    }
}

/// Runs `rule` on the batch integrand `func`, using `scratch` as its buffer.
pub fn with_batch<F, Func, R>(
    func: Func,
    scratch: &mut Vec<F>,
    rule: impl FnOnce(&mut Batch<F, Func>) -> R,
) -> R {
    let mut batch = Batch {
        func,
        buf: std::mem::take(scratch),
    };
    let result = rule(&mut batch);
    *scratch = batch.buf;
    result
}

impl<F, Func> Integrand<F> for Batch<F, Func>
where
    F: Float,
    Func: FnMut(&mut [F]),
{
    fn accumulate<const W: usize>(
        &mut self,
        range: Range<usize>,
        node: impl Fn(usize) -> F,
        weight: impl Fn(usize) -> [f64; W],
        sums: &mut [f64; W],
    ) {
        let mut start = range.start;
        while start < range.end {
            let len = (range.end - start).min(CHUNK_SIZE);
            if self.buf.len() < len {
                self.buf.resize(len, F::zero());
            }
            let xs = &mut self.buf[..len];

            for (j, x) in xs.iter_mut().enumerate() {
                *x = node(start + j);
            }

            (self.func)(xs);

            add_chunk(xs, |j| weight(start + j), sums);

            start += len;
        }
    }
}

/// Converts a node or a result computed in `f64` to the caller's float type.
#[inline]
pub fn to_float<F: Float>(value: f64) -> F {
    F::from(value).expect("failed to convert f64 to float")
}

/// `n * per + 1`, panicking with a clear message instead of overflowing.
pub fn node_count(n: usize, per: usize) -> usize {
    n.checked_mul(per)
        .and_then(|m| m.checked_add(1))
        .expect("number of intervals too large: node count overflows usize")
}
