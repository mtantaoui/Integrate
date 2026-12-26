# Adaptive Methods

Adaptive methods are used to estimate the integral of a function on a closed and
bounded interval. The basic idea is to take smaller subintervals in regions where the
function changes significantly and larger subintervals in regions where the function
doesn't change significantly. What is significant depends on the quadrature technique
involved, for Simpson's rule, if the function is nearly cubic (or quadratic, or linear, or
constant) then the function doesn't change significantly from being cubic and a large
interval can be used.

Three methods are available:

- [Adaptive Gauss-Kronrod](adaptive_quadrature/adaptive_gauss_kronrod.md) is accurate, and handles
  singularities at the limits and infinite intervals. Use it by default.
- [Tanh-Sinh](adaptive_quadrature/tanh_sinh.md) is for singularities at a limit. It is the most accurate
  method for them.
- [Adaptive Simpson](adaptive_quadrature/adaptive_simpson.md) is a simple method for low accuracy.
