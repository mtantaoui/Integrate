# Nodes and weights

The functions in `integrate::nodes` return the nodes and weights of the Gauss rules, to build
sums that the ready-made rules do not cover. For ordinary integrals, prefer the rule objects
described in [Using Integrate inside an optimizer](../optimizer.md).

| Function | Weight function \\(w(x)\\) | Domain |
|---|---|---|
| `gauss_legendre` | \\(1\\) | \\([-1, 1]\\) |
| `gauss_hermite` | \\(e^{-x^2}\\) | \\((-\infty, \infty)\\) |
| `gauss_laguerre` | \\(e^{-x}\\) | \\([0, \infty)\\) |
| `gauss_chebyshev1` | \\(1/\sqrt{1-x^2}\\) | \\((-1, 1)\\) |
| `gauss_chebyshev2` | \\(\sqrt{1-x^2}\\) | \\([-1, 1]\\) |

Each takes the number of points \\(n\\) and returns `(nodes, weights)` such that

\\[
\int f(x)\\,w(x)\\,dx \approx \sum\_{i=1}^{n} w\_i f(x\_i),
\\]

which is exact when \\(f\\) is a polynomial of degree at most \\(2n - 1\\). The weight function is
already part of the weights: evaluate only \\(f\\).

## Example

A double integral over the unit square, \\(\int\_0^1 \int\_0^1 e^{xy}\\,dx\\,dy\\):

```rust,editable
use integrate::nodes::gauss_legendre;

let (nodes, weights) = gauss_legendre(10);

// Map the nodes from [-1, 1] to [0, 1]; the weights are scaled by 1/2.
let points: Vec<(f64, f64)> = nodes
    .iter()
    .zip(&weights)
    .map(|(x, w)| (0.5 + 0.5 * x, 0.5 * w))
    .collect();

let mut sum = 0.0;
for (x, wx) in &points {
    for (y, wy) in &points {
        sum += wx * wy * (x * y).exp();
    }
}
println!("{sum:.10}"); // 1.3179021515
```

To integrate over \\([a, b]\\) with Gauss-Legendre nodes, evaluate \\(f\\) at
\\(\frac{a+b}{2} + \frac{b-a}{2} x\_i\\) and multiply the sum by \\(\frac{b-a}{2}\\).

## Properties

- Values are computed in `f64`, and nodes are in ascending order.
- All the rules except Laguerre are exactly symmetric about 0. For odd \\(n\\), the middle node
  is exactly 0.
- \\(n = 0\\) gives two empty vectors.
- For large \\(n\\), the outermost Hermite and Laguerre weights underflow to 0.
