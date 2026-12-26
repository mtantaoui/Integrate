# Quasi-Monte Carlo

*Available from version 0.6.*

The other chapters are about functions of one variable. Nesting such rules works for two or three
variables, but the cost grows as \\(n^d\\): with 10 points per dimension, 8 dimensions already take
100 million evaluations.

Quasi-Monte Carlo methods average the function over points that are spread evenly over the whole
box:

\\[
\int\_{[0,1]^d} f(x)\\,dx \approx \frac{1}{n} \sum\_{i=1}^{n} f(x\_i).
\\]

For random points, the error falls like \\(1/\sqrt n\\). For evenly spread points and a smooth
function, it falls close to \\(1/n\\) or faster.

## Example

```rust,editable
use integrate::qmc::qmc_integrate;

// ∫₀¹ ∫₀² ∫₀³ x y² z dz dy dx = 6
let f = |p: &[f64]| p[0] * p[1].powi(2) * p[2];
let bounds = [(0.0, 1.0), (0.0, 2.0), (0.0, 3.0)];

let (n, n_randomizations, seed) = (1024, 16, 42);
let (integral, error) = qmc_integrate(f, &bounds, n, n_randomizations, seed).unwrap();
println!("{integral:.6} ± {error:.1e}");
```

The function is evaluated `n * n_randomizations` times.

- **`n`**, the number of points per randomization, must be a power of two, because Sobol points
  are balanced in blocks of that size.
- **`n_randomizations`** is best between 8 and 32. The result is computed that many times with
  independent random scramblings, and the spread gives the standard error. The true error is
  usually below two or three standard errors.
- **`seed`** makes the result reproducible.

## Accuracy

Relative error for \\(\int\_{[0,1]^6} e^{-(x\_1 + \dots + x\_6)} \cos(3 x\_1 x\_2)\\,dx\\), as the
root mean square over 60 runs, with 16 randomizations:

| Evaluations | Random points | `qmc_integrate` | Ratio |
|---|---|---|---|
| 1,024 | 3.6e-2 | 5.6e-3 | 6 |
| 8,192 | 1.2e-2 | 5.2e-4 | 22 |
| 65,536 | 4.7e-3 | 5.0e-5 | 93 |

## Which method to use

| Variables | Method |
|---|---|
| 1 | a Gauss rule |
| 2 or 3, smooth function | nested Gauss rules; see [Nodes and weights](gauss_quadrature/nodes.md) |
| 4 or more, or a function with jumps or kinks | `qmc_integrate` |

## Using the points directly

`Sobol` and `Halton` generate the points themselves, for example as the starting population of an
optimizer:

```rust,editable
use integrate::qmc::Sobol;

// 64 candidates with 3 parameters, one after the other
let mut population = vec![0.0; 64 * 3];
Sobol::scrambled(3, 42).unwrap().fill(&mut population);

// Scale the parameters from (0, 1) to their ranges.
let ranges = [(-5.0, 5.0), (0.0, 1.0), (10.0, 20.0)];
for candidate in population.chunks_exact_mut(3) {
    for (x, (low, high)) in candidate.iter_mut().zip(ranges) {
        *x = low + (high - low) * *x;
    }
}
println!("{:?}", &population[..3]);
```

- **Prefer `Sobol::scrambled` and `Halton::shifted`** to the plain sequences from `new`. The plain
  ones start at the origin, and give no way to estimate an error.
- **Take a power of two of Sobol points,** from the start of the sequence. Halton points have no
  preferred number.
- **Above about 10 dimensions, use Sobol.** The coordinates of Halton points become strongly
  correlated.
- The points for a given seed are the same on every platform, and will not change in a compatible
  release.

## Inside an optimizer

Keep the seed fixed during an optimization. The objective is then a smooth function of its
parameters if the integrand is, as with the fixed rules in
[Using Integrate inside an optimizer](optimizer.md). A new seed for each evaluation adds noise.

## Limitations

The limits must be finite. For an infinite domain, substitute the variables first. The method gains
the most when the function is smooth; with jumps it is still usually better than random points, but
by less. If the function returns NaN at any point, the result is NaN.

## References

\\[
[1]: \text{Joe S., Kuo F. Y., Constructing Sobol sequences with better two-dimensional
projections, SIAM J. Sci. Comput. 30, 2008.}
\\]

\\[
[2]: \text{Burley B., Practical Hash-based Owen Scrambling, J. Comput. Graph. Tech. 9, 2020.}
\\]
