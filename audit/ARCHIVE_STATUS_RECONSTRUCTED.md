# Finite unfair-trinomial v2: reconstructed certificate archive

This directory repairs the *packaging* error in `fin_unfair_split_v2_bundle.zip`.
The earlier ZIP was incorrectly described as complete; it contained only the paper/supplement sources and PDFs.
This reconstructed archive collects the certificate material that actually survived in the working archive.
It does **not** assert that every stored historical script is publication-grade or independently reproducible.
See `audit/INTERVAL_SAFETY_AUDIT.md` and `audit/MISSING_OR_PENDING.md`.

## Status by module

- **C1a (bounded J):** exact modular-GCD source recovered. A clean output ledger was not frozen in the old archive. The historical script also checks irrelevant very-small-J indices unless invoked/modified carefully. A theorem-aligned rerun should be frozen before submission.
- **C1b (local continuous roots / Krawczyk + lattice):** historical 204-row ledger recovered. Its original driver depended on a missing `/tmp/c1ivlib.py`. A later root-box auditor plus `c1b_lib.py` survives and was rerun over all 204 boxes in this session: 136/136 for k=7..21 and 68/68 for k=23..29. Those reruns confirm the geometry, but the surviving Python interval helper still needs the float-safety repair described in the audit before publication-grade recertification.
- **C1c cheap tail:** source and frozen outputs for k=25,27,29 recovered. Historical source imports a missing `c1b_admissible_verify_v4.py`; a path/dependency-fixed *working* copy is included, but it is not yet a recertified replacement.
- **C1c global main cover:** historical source recovered. The k=23 clean control row was recorded in the research session but its output file was not frozen. k=25,27,29 are still pending full `fails=0, queue=0` completion. No archive should claim otherwise.
- **C2/C3/C4:** historical sources, notes, and aggregate CSV ledgers recovered from `small_k_uft_v1_archive.zip`. The stored Python implementations use ordinary-float endpoint extraction in some interval-bound paths; they require patch + rerun before being labeled end-to-end outward-rounded certificates.
- **Medium compact / spectral-Poisson / seam / first-harmonic:** C++ Boost interval sources and outputs recovered. These use directed-rounding interval policies and are the strongest part of the current computational archive.
- **Medium kappa>6 / buffer 6<kappa<=8.5 / packet kappa>8.5:** newer sources and outputs recovered. The main buffer verifier is Boost/C++; some Python scalar/extraction wrappers use endpoint-to-float conversions and should receive the same audit/repair treatment.

## C1c aliases

The v2 supplement said `c1c_main_prefirst.py` and `c1c_tail_extended.py` were already archival aliases. That statement was false at the time: the files had not been created.
They are created in this reconstructed archive as byte-for-byte copies of the historical `c1b_*` files. Their SHA256 values therefore match the historical sources. This repairs the naming omission, not the historical record.

Two additional files, `c1c_main_pathfixed_WORKING.py` and `c1c_tail_pathfixed_WORKING.py`, remove absolute-path and missing-tail-dependency problems. They deliberately retain the old interval arithmetic and are marked WORKING, not CERTIFIED.

## Proof status

This reconstruction does not change the conservative mathematical status:
- k=25,27,29 still await a frozen C1c global completeness run ending with `fails=0, queue=0`.
- the low Python interval modules need a clean outward-rounding repair/rerun for a publication archive.
- no new mathematical counterexample or failed cell was found in this audit.
