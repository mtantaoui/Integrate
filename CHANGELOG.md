# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.6.0] - 2026-12-26

### Added
- `adaptive_quadrature::TanhSinh`: tanh-sinh rule for integrands that are singular at a limit. `integrate_with_distances` stays accurate when the limit is not 0
- `adaptive_quadrature::adaptive_gauss_kronrod` and `batch::adaptive_gauss_kronrod_batch`: port of QUADPACK's adaptive methods QAGS and QAGI, which also handle singularities at the limits and infinite intervals
- `qmc::qmc_integrate`: integral over a box in up to 1024 dimensions, by quasi-Monte Carlo, with an error estimate
- `qmc` module: `Sobol` (up to 1024 dimensions, plain or with Owen scrambling) and `Halton` (plain or with a random shift) sequences. The points for a given seed are part of the public interface
- `IntegrateError::InvalidDimension`

## [0.5.2] - 2026-12-26

### Fixed
- `_batch` rules and `integrate_batch` could be up to 3 times slower than they should be when inlined into a large function, because the compiler kept the running total on the stack. Results are unchanged

## [0.5.1] - 2026-12-25

### Added
- `IntegrateError::InvalidLimits`

### Fixed
- `adaptive_simpson_method` could run forever, using more and more memory, with an infinite upper limit, with limits near the largest float, or with a tiny `min_h` and an integrand that is undefined at a point, such as `sin(t)/t` with `t = x - 0.5` on `[0, 1]`. It now returns `ToleranceNotReached` when a subinterval cannot be halved any further, and `InvalidLimits` for infinite or NaN limits
- `adaptive_simpson_method` returned `ToleranceNotReached` for `a == b` and `a > b`. It now returns 0 and the negated integral

## [0.5.0] - 2026-12-25

### Added
- `rules` module: `GaussLegendre`, `GaussKronrod`, `GaussHermite`, `GaussLaguerre`, `GaussChebyshev1` and `GaussChebyshev2` compute their nodes once and can be reused for many integrals. Invalid limits give NaN instead of a panic, and `integrate_batch` does not allocate once its buffer has grown
- `GaussHermite::expect_normal` and `expect_normal_batch`: expected value of a function of a normal variable
- `integrate_vec` on the Gauss rule objects: several integrals on the same nodes in one pass, e.g. the gradient of an integral with respect to its parameters
- `sampled` module: `trapezoid`, `trapezoid_xy`, `simpson` and `cumulative_trapezoid` integrate existing samples, such as a simulated trajectory
- `nodes` module: public generators for the nodes and weights of the Gauss-Legendre, Gauss-Hermite, Gauss-Laguerre and Gauss-Chebyshev rules, in ascending order
- `IntegrateError`, a public `#[non_exhaustive]` error type implementing `std::error::Error`

### Changed
- **Breaking:** `gauss_kronrod_rule` and `gauss_kronrod_rule_batch` take a `KronrodPoints` size instead of `n`, and return `(integral, error)` directly instead of a `Result`: replace `gauss_kronrod_rule(f, a, b, 7).unwrap()` with `gauss_kronrod_rule(f, a, b, KronrodPoints::G7K15)`. The nodes come from the QUADPACK tables, for 15, 21, 31, 41, 51 and 61 points; other sizes are no longer available
- **Breaking:** `adaptive_simpson_method` returns `IntegrateError::ToleranceNotReached` instead of `AdaptiveSimpsonError`, which could not be named outside the crate
- **Breaking:** every rule now takes an `F -> F` integrand and returns `F`. The Newton-Cotes, Romberg, Gauss-Legendre and Gauss-Kronrod rules and their `_batch` forms used to return `f64`, and the scalar forms accepted `F1 -> F2`. `f64` code is unaffected unless it names the generic parameters; `f32` integrands now give an `f32` result; for mixed types, cast in the closure: `|x: f64| g(x as f32)`
- The Gauss rules no longer require `Sync` integrands, nor `Debug`, `Sync`, `Send`, `AddAssign` or `Sum` on the float type
- `adaptive_simpson_method` no longer requires the integrand to be `Copy` or `Sync`, so closures can own captured data
- Gauss-Legendre and Gauss-Chebyshev rules now visit their nodes in ascending order, and the nodes are exactly symmetric about 0; results may differ in the last bits. For odd `n` the middle node is now exactly the midpoint (it was off by ~6e-17), so an integrand undefined there, such as `sin(x)/x` on `[-1, 1]`, returns NaN
- `f32` Gauss-Laguerre, Gauss-Hermite and Gauss-Chebyshev rules now use `f64` weights (more accurate)
- `itertools` is now a dev-dependency only

### Removed
- **Breaking:** `GaussKronrodError`, since the Gauss-Kronrod rules can no longer fail

## [0.4.1] - 2026-11-02

### Changed
- Gauss-Hermite and Gauss-Laguerre nodes and weights are now computed by Newton's method on the polynomial recurrence (with deflation and Sturm-count checks) instead of eigenvalue bisection: accurate to machine precision (previously ~1e-7) and 3–20× faster
- `gauss_hermite_rule` and `gauss_hermite_rule_batch` no longer require `F: ToBigInt`

### Fixed
- `gauss_hermite_rule` panicked for `n > 170` (factorial overflow in the BigInt fallback); Hermite and Laguerre rules now work for any `n` without overflow

## [0.4.0] - 2026-10-31

### Added
- `batch` module: `_batch` variants of every fixed-node rule (rectangle, trapezoidal, Simpson, Newton 3/8, Romberg, Gauss-Legendre/Laguerre/Hermite/Chebyshev, Gauss-Kronrod) take an integrand that evaluates a whole slice of nodes in place (e.g. with SIMD libraries such as `simdly`)
- `romberg::MAX_ROMBERG_COLUMNS` constant

### Changed
- Raise MSRV from 1.74 to 1.89 (required by the `simdly` dev-dependency used in tests and benchmarks)
- Every fixed-node rule is now implemented once and shared by its scalar and `_batch` variants; scalar results may differ from 0.3.x in the last bits (summation order)
- Gauss-Laguerre, Gauss-Hermite and Gauss-Chebyshev rules now accumulate in `f64` for every float type (more accurate for `f32`)
- `romberg_method` panics if `n_columns` exceeds `MAX_ROMBERG_COLUMNS` (32) instead of overflowing
- Scalar Newton-Cotes and Gauss-Legendre rules are 2–9% faster

### Fixed
- Simpson, Newton 3/8 and trapezoidal rules panic with a clear message instead of overflowing when the node count exceeds `usize::MAX`

## [0.3.1] - 2026-05-10

### Fixed
- Clippy warnings in tests

## [0.3.0] - 2026-05-10

### Added
- Gauss-Kronrod quadrature rule (`gauss_kronrod_rule`) returning the integral and an error estimate
- Benchmarks for all integration methods, tracked with CodSpeed
- Validation of finite integration limits for the Gauss rules, with `# Panics` doc sections

### Changed
- Expanded mdBook pages for Newton-Cotes, adaptive Simpson, Romberg and Gauss quadrature

### Removed
- Python bindings and the Python API book page

### Fixed
- LaTeX rendering in the Gauss quadrature book pages

## [0.2.0] - 2026-03-20

### Added
- Full rustdoc for all 11 public integration functions
- mdBook documentation with getting started guide and Python API chapter
- Python bindings via PyO3 + Maturin (`integrate_py` package)
- CI: multi-platform test matrix, lint, docs, and Pages deploy

### Changed
- Remove Rayon parallelism dependency (sequential iterators perform better for typical workloads)
- Rewrite Romberg integration: iterative rolling-buffer algorithm, O(2^n) function evaluations
- Raise MSRV from 1.63 to 1.74

### Fixed
- Newton's 3/8 rule: corrected factor and last-term evaluation bugs
- Simpson's rule: last term now correctly evaluates f(b)
- LaTeX rendering in KaTeX and MathJax (escaped chars, multi-line formulas)
- Wrong sign in Gauss-Hermite weight function documentation
- Wrong integration limits in Gauss-Chebyshev documentation

[Unreleased]: https://github.com/mtantaoui/Integrate/compare/v0.6.0...HEAD
[0.6.0]: https://github.com/mtantaoui/Integrate/compare/v0.5.2...v0.6.0
[0.5.2]: https://github.com/mtantaoui/Integrate/compare/v0.5.1...v0.5.2
[0.5.1]: https://github.com/mtantaoui/Integrate/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/mtantaoui/Integrate/compare/v0.4.1...v0.5.0
[0.4.1]: https://github.com/mtantaoui/Integrate/compare/v0.4.0...v0.4.1
[0.4.0]: https://github.com/mtantaoui/Integrate/compare/v0.3.1...v0.4.0
[0.3.1]: https://github.com/mtantaoui/Integrate/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/mtantaoui/Integrate/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/mtantaoui/Integrate/compare/v0.1.9...v0.2.0
