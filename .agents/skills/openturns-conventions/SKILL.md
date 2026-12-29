---
name: openturns-conventions
description: 'OpenTURNS source and contribution conventions: Python code formatting, C/C++ style, code rules, commit message style, ChangeLog entries for user visible release notes. Read before writing or editing in lib/ or python/ code, comments, or commit messages.'
---

# OpenTURNS coding and contribution conventions

## When to use
- Before editing C/C++ code under `lib/`
- Before editing Python code under `python/`

# General
- Avoid unicode characters in source, commit messages
- Use `<Classname|Area>: <Short task overview>` as commit title template if possible
- Commit message body can end with a `Closes #<issue number>` line if it must reference a GH issue
- Deprecated methods docstrings entries are removed in favor of the new method
- Deprecated classes Sphinx API entries are removed in favor of the new class
- Never break the public API without asking first
- Any new type or exotic construction vs the current codebase must be justified with maximum details: dimensional/mathematical analysis, verification evidence

## C++
- C++ code must follow rules in `python/doc/developer_guide/coding_rules.rst`
- C++ tests are not necessary for APIs that can be tested in Python
- Keep strict compiler warnings enabled as they will be turned into errors on the CI with `-Werror`,
  for example with GCC (see also CMakePresets.json):
  * CMAKE_C_FLAGS: "-Wall -Wextra -Wpedantic -Wshadow"
  * CMAKE_CXX_FLAGS: "-Wall -Wextra -Wpedantic -Wshadow -Wsuggest-override"
- Use const keyword wherever possible
- Use assignment operator for simple types initialization (bool, int, double) but copy constructor for class types initialization.
- Use explicit keyword for class constructors that reduce to a single argument (with or without optional arguments), except when inheriting TypedInterfaceObject.
- Initialize simple types class attributes from header files (with assignment operator)
- Any new `ResourceMap` entry must have its counterpart in `openturns.conf.in`.
- Contiguous `Scalar` storage of a `Point`/`Collection<Scalar>` is passed as `x.data()`, never `&a[0]`
- Avoid hard-coded numerical values: prefer constants from `SpecFunc` (like `SpecFunc::Precision`) or `ResourceMap` entries.
- Enforce const correctness for local variables, methods, etc
- For variable initialization: complex types must use copy-construction but simple types (Scalar, UnsignedInteger, Bool, ...) must use operator=
- Prefer prefix increment (`++i`) rather than postfix increment for loop counters, iterators, etc
- Integer to float type promotion uses the `1.0 * x` idiom, never `static_cast<Scalar>` but `static_cast` stays mandatory for narrowing conversions.
- Validate floating point input values with negated form to handle nan/inf values
  ie use `if (!(epsilon > 0.0)) throw Invalid...` instead of `if (epsilon <= 0.0) throw Invalid...`
- Explicitly use `std::` prefix for math operators (`std::sqrt`, etc)
- Use `std::hypot` for Euclidean norms/distances to avoid overflow/underflow, never `std::sqrt(x*x + y*y + ...)`; accumulate N-dim norms with iterative 2-arg `std::hypot`
- Use std::copy if possible to copy continuous data instead of copying item by item with a for-loop
- For branches touching HMAT paths like GaussianProcessFitter/GaussianProcess make sure to configure with `-DUSE_HMAT=ON` as the CI coverage job will
- In hot per-point paths (PDF/logPDF/evaluation loops) hoist transcendentals out of inner loops, stay in log-domain with max
  factoring, cache factor tables at `update()` time, prefer vectorized  `Sample` evaluations, avoid per-evaluation heap allocations
- Keep `RandomGenerator` RNG draws sequential (out of `TBB` regions) for reproducibility.
- Never use `l` (lowercase L) as a variable name. Fix occurrences when encountered.
- While variable and method names use camelCase (`computeLogPDF`), static methods/functions/variables use PascalCase (`GetClassName`).
- No gradient with respect to non-continuous parameters: integer, bool and string parameters throw `NotYetImplemented` instead of finite differences or analytical forms.
- Every new significant/complex algorithm must cite its scientific references in the C++ comments at the relevant place (function or class
  header), with the same level of description as a `python/doc/bibliography.rst` entry: author, title, journal/book,
  volume, pages, year, plus what the reference covers relative to the code. Write the full citation text in the comment, not a bare key.
- Do not re-implement special functions/constants that may already exist in SpecFunc.hxx, or DistFunc.hxx for distribution-related special functions.

### Numerical stability and double precision
- Watch for catastrophic cancellation: never subtract nearly equal `Scalar`
  values when the difference carries the result. Reformulate algebraically
  instead, for example rationalize root differences
  (`sqrt(x+1)-sqrt(x) -> 1/(sqrt(x+1)+sqrt(x))`), use the stable quadratic
  roots `q = -0.5*(b + copysign(sqrt(discriminant), b))` (`q/a` and `c/q`),
  and rewrite `1-cos(x)` for small `x` as `2*sin(x/2)^2`. Handle `c == 0`
  (roots `0` and `-b/a` for `a != 0`) before forming `c/q`, so a zero `q`
  cannot produce `0/0`.
- Use stable complementary forms in the tails and for narrow intervals
  (`erf`/`erfc`, CDF/survival, `log1p`, `expm1`) rather than subtracting
  rounded CDF values. Cancel shared log-density or normalization factors before
  summing large offset terms, and keep quantile inversion within the requested
  interval endpoints.
- Use precision-preserving `<cmath>` primitives: `std::expm1` instead of
  `std::exp(x)-1`, `std::log1p` instead of `std::log(1+x)`, and `std::fma` for
  critical products/residuals where it avoids double rounding. Use
  `std::ldexp`/`std::frexp` (or `std::scalbn`) for exact power-of-two scaling.
- Avoid overflow and underflow in intermediate products: scale by the largest
  magnitude before squaring when `std::hypot` does not apply, and interleave
  multiplications and divisions instead of forming full numerator and
  denominator products. Choose the ordering from the operand scales so that
  intermediate results stay finite and nonzero (`(a/d)*(b/e)` is not safe when
  `a/d` overflows to `inf` and `b/e` underflows to `0`), or scale by powers of
  two with `std::frexp`/`std::ldexp`. For complex division use Smith's
  algorithm (`r = d/c` if `abs(c) >= abs(d)`, else `r = c/d`), not
  `c*c + d*d`.
- Work in log space for tiny probabilities and weights: use
  `SpecFunc::LogSumExp` for log-domain sums of nonnegative quantities (or a
  max-shifted log-sum-exp), and keep a common log/binary scale
  (`frexp`/`ldexp` or a scaled mantissa/exponent pair) through accumulation,
  zero-mass checks, moment normalization and effective-sample-size ratios. Never
  let a single `std::exp(logWeight)` underflow discard a positive contribution.
- For long sums over `Point`/`Sample`/`Collection` where magnitudes vary or
  cancellation is plausible, use compensated (Kahan/Neumaier) or pairwise
  summation rather than a naive `+=` loop; for TBB reductions use a
  deterministic reduction order or a compensated join: `SpecFunc::LogSumExp`
  on the logs of nonnegative terms (each binary join rounds, so a fixed
  reduction tree is needed for bitwise reproducibility), or a documented
  compensated join for ordinary or signed sums. Never compute a variance as
  `sum(x*x)/N - mean*mean`: use a centered two-pass sum or Welford's
  recurrence, and center shifted data before moments, fits or polynomial
  evaluations.
- Evaluate monomial polynomials with Horner's scheme and orthogonal series
  (Chebyshev, Legendre, Hermite) with Clenshaw's recurrence; do not call
  `std::pow(x, k)` term by term or convert orthogonal expansions to monomial
  coefficients. Split special-function implementations into argument regimes
  (Taylor/minimax near zero, rational/Pade or continued fractions in the
  intermediate range, asymptotic expansions in the tails), and use Cody-Waite
  range reduction for arguments modulo `pi` or `ln(2)`. Prefer existing
  `SpecFunc`/`DistFunc` building blocks before adding a new numerical routine.
- In linear algebra, do not invert a matrix explicitly: use the existing
  factorization/solve routine (LU, Cholesky, QR). Do not form normal equations
  `A^T*A` for least-squares problems; use QR or SVD to avoid squaring the
  condition number. Prefer Householder reflections or Givens rotations to
  classical Gram-Schmidt.
- In iterative convergence checks, combine relative and absolute tolerances
  (`abs(a-b) <= rtol*max(abs(a), abs(b)) + atol`) instead of a fixed absolute
  threshold; take tolerances from `ResourceMap` or `SpecFunc::Precision` (and
  respect the existing negated comparison validation pattern for NaN/inf).
  Preserve signed-zero behavior at branch cuts (`atan2`, `sqrt`, `log`) and
  NaN propagation; use `std::fmax`/`std::fmin` only when suppressing NaN is
  intended.
- Add a focused regression test for every numerical fix (adjacent doubles,
  tiny intervals, deep tails, large/small scales, near-zero arguments) and
  compare against an analytic limit or independent high-precision reference,
  not only self-consistency.

### Class skeleton and copy semantics
A concrete class has four members that the library or the compiler will call,
and a new class that omits one of them is incomplete even if it compiles:

- the destructor (virtual through `PersistentObject`);
- the copy constructor, which copies **every** member; a `shared_ptr` member is
  shared after the copy, so say so in the header comment;
- `clone()`, covariant:
  ```cpp
  MyClass * MyClass::clone() const
  {
    return new MyClass(*this);
  }
  ```
  Never `return this` (two owners of one object, double free), never
  `return new Base(*this)` (slicing: the copy silently loses the derived
  behaviour);
- `operator ==` paired with the protected `equals()` when the class has state,
  keeping `using <DirectBase>::operator ==;` where `<DirectBase>` is the class
  this one actually derives from, as `using ArchimedeanCopula::operator ==;` in
  `ClaytonCopula.hxx`. There is no `Base` alias in the library: writing
  `using Base::operator ==;` does not compile.

## Python
- Add Python testcases for numeric issues
- Python files are linted with specific flake8 flags, see `utils/lint.sh`
- Tests use `ott.assert_almost_equal` for floating-point numeric assertions
- Tests use `with ott.assert_raises(...)` for exception checks
- New classes must be attached to the `python/src/experimental_module.i` SWIG module
- Avoid any SWIG warning as they will be turned into errors on the CI with `-DCMAKE_SWIG_FLAGS="-Werror"`
- New classes land in the experimental module first: `%include` in `python/src/experimental_module.i`, docstring in `python/src/<Class>_doc.i`,
  manual entry as `experimental.<Class>`, Python access via `openturns.experimental`, ChangeLog entry tagged `(openturns.experimental)`.
- Always prefer f-strings over old-style string formatting with `%`

### The Python surface is not the C++ surface
`python/src/OTtypes.i` applies library-wide `%ignore` rules before any class
`.i` is parsed. A method declared in the header can therefore be absent from
Python, and a testcase written from the header will fail at the first call:

| C++ member | Python |
|---|---|
| `clone() const` | **not exposed**; use `copy.copy(obj)`, `copy.deepcopy(obj)` or `MyClass(obj)` |
| `save`/`load(Advocate&)` | not exposed; use `pickle` |
| public methods | exposed, unless the class `.i` applies its own `%ignore`: `Point.i` hides the public `Point::at` and `Point::getCollection` |
| protected methods | not exposed, even if declared |

Before using a method from Python, check `hasattr(obj, "name")` or read the
generated wrapper `.py`. `%copyctor` in the class `.i` is what makes
`copy.deepcopy` work: it calls `type(self)(self)`. For the full registration
list of a new class, read `openturns-new-class`.

## ChangeLog
- ChangeLog contains one-liners, no free-prose.
- For new classes, limit changes to a one-line entry in `New classes` section
  (alphabetically-ordered entries only for Python-exposed classes), with the mention of `openturns.experimental` module
- Add ChangeLog and TODO files entries for public API deprecations
