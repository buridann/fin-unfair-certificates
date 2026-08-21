# C1c GitHub recertification repair note

The historical Python verifier is preserved in the reconstructed v2 archive.
The executable `c1c/c1c_verify.py` and `c1c/c1c_interval.py` are the repaired,
portable recertification sources used by GitHub Actions.

The repair makes the following proof-relevant changes:

1. interval endpoints are extracted exactly from mpmath's binary endpoint tuples;
2. complex magnitude upper and lower bounds are evaluated by interval arithmetic;
3. transcendental tail bounds use interval exponentiation and integer factorials;
4. pi and rational coefficients remain inside the interval context;
5. centered-form displacement intervals are formed by interval subtraction;
6. the J=100 boundary and root-neighborhood decimal data are converted outward;
7. all paths are repository-relative, and every run records source hashes;
8. the finite initial cover is partitioned deterministically among shards, with a
   machine-checked exact-union manifest.

Ordinary binary floating point remains only in geometric subdivision coordinates
and in the numerical inverse used as a Krawczyk preconditioner. The validating
Krawczyk expression treats every resulting binary number as an exact point
interval; it does not assume that the numerical inverse encloses an exact inverse.

No target degree is certified merely by this source repair. Certification requires
the merged Actions ledger to contain every shard and to report `fails=0, queue=0`.
