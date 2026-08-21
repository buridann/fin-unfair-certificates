# Interval-safety audit of recovered verifier sources

## Executive finding

The recovered archive should not yet be described as uniformly "outward-rounded". The C++/Boost medium verifiers use an explicit directed-rounding interval policy. Several Python/mpmath verifiers, however, mix interval objects with ordinary binary floats in ways that require repair before publication-grade certification.

## Specific issues found

### Recovered `c1b_lib.py` / C1b-C1c Python workflow

- `lo(I)`, `hi(I)`, `_ends(I)` convert interval endpoints with `float(I.a)` / `float(I.b)`. Nearest binary conversion may move a lower endpoint upward or an upper endpoint downward by an ulp.
- `abs_upper` and `abs_lower` then use `math.hypot` on those floats; an intended rigorous magnitude upper bound can therefore be slightly too small.
- `symrect` casts its radius to float.
- series/tail formulas use `math.exp` after interval-derived magnitude bounds.
- some exact rational coefficients are written as ordinary floating expressions such as `2.0/k`, `1-2.0/k`, and `E/k` before they enter interval expressions.
- `psi_expm1` and its differentiated version initialize factorial accumulators as `1.0`, introducing binary-float coefficients into a rigorous power-series enclosure.

Floats used only for a Krawczyk *preconditioner* or for logging are harmless in principle: the approximate inverse may be computed numerically as long as the validating inclusion is subsequently performed with outward intervals. The audit problem is the use of floats in the actual enclosing bounds.

### C2/C3/C4 Python workflows

All three historical scripts define endpoint helpers using `float(interval.a/b)`. These values are used not merely for printing but in interval intersections, extrema, and threshold tests. The formulas have comfortable numerical margins, so this looks readily repairable, but the stored code is not an ideal final certificate.

### Newer Python medium wrappers

`medium_kappa_gt6_scalar_verify.py`, `medium_buffer_6_85_extract_verify.py`, and `medium_packet_gt85_profile_verify.py` likewise use endpoint-to-float conversions. The principal `medium_buffer_6_85_full_verify.cpp` is a Boost directed-rounding verifier; its Python extractor should nevertheless be made exact/one-sided before archival use.

## Recommended repair

For mpmath interval code, extract endpoints as arbitrary-precision `mp.mpf` values from the interval representation rather than via Python `float`; keep exact integer/rational coefficients inside the interval context; replace ordinary `math` transcendental evaluation in enclosing bounds by arbitrary-precision operations with an explicit outward allowance or, preferably, direct interval evaluation. Keep ordinary double calculations only for non-validating seeds/preconditioners and clearly label them.

After patching, rerun C1b-local, C1c-tail, C2, C3, C4, and the Python medium scalar/extraction modules and freeze their complete stdout/CSV outputs and hashes. The expensive C1c global cover should then be run from the same patched library.
