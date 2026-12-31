# Changelog

All notable changes to `root-lattices` are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the crate
follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.3] - 2026-12-30

### Fixed (unsoundness, disclosed)
- **Membership and the parity correction ran through an f64 running sum.**
  An f64 sum of integers at or above 2^53 drops the low bit, which
  accepted points a full unit from the lattice — one billion times the
  documented 1e-9 tolerance — and `quantize` emitted CVP certificates
  with `dist2 = 0` for points that were not lattice points at all
  (repro: `D(2).contains([2^53, 1])` was true; the certified point was
  not in D2; `verify` returned true). The decisions now run on the exact
  i128 sum of the rounded coordinates; ambiguous inputs (|x| >= 2^53 for
  A_n zero-sum, |x| beyond i128 anywhere) fail closed.
- **`CvpCertificate::verify` gains a scale guard**: at coordinate
  magnitudes >= 2^53 an f64 cannot express +-1 steps, root-neighbor adds
  collapse onto the point itself, and local optimality is not decidable
  from f64 data; such certificates now verify=false (fail closed) rather
  than pretending. Certificates below the guard are unaffected.

### Changed (behaviour, disclosed)
- `A(1).contains([1+5e-10, -1+5e-10])` flips false -> true: the f64
  running sum landed just over the gate where the exact intended
  integers sum to zero. Pinned by test; the tolerance band is unchanged.
- README/rustdoc "the true nearest point" claims are now stated for
  inputs below the scale guard; `quantize` may still return a point at
  or above it (a genuine lattice member) but its certificate will not
  verify, by design.

### Added
- `tests/p253_cert_soundness.rs` (8 tests): the exact-decision cases,
  forged-certificate rejection, fail-closed boundary, and the
  moderate-scale regression pin.

## [0.1.1] - 2026-12-30

### Fixed
- **ob-05 F7 — the crate no longer promises "exact" membership it cannot
  deliver.** The crates.io description and the crate-level rustdoc summary
  said "Exact root lattices A_n, D_n, E8", while membership
  (`Lattice::contains`) and certificate verification
  (`CvpCertificate::verify`) run in `f64` with an absolute tolerance of
  `1e-9`. Both now state plainly that the coordinates are `f64` and that
  the checks carry a `1e-9` tolerance; the README's "Limitations" section
  says the same thing, so README, rustdoc and the registry description
  agree.
- **ob-05 F7 — the tolerance is documented where it is applied.**
  `Lattice::contains` now states that a coordinate within `1e-9` of an
  integer (or half-integer, for the E8 coset) is *treated* as that
  integer, so a point up to `1e-9` away from the lattice is reported as
  contained (e.g. `D(4).contains(&[1.0 + 5e-10, 2.0, 3.0, 4.0])` is
  `true` although that point is not in D4 exactly), and that the answer
  near the boundary depends on the tolerance.
  `CvpCertificate::verify` now states that membership, the squared-distance
  agreement, the covering-radius bound and the local-optimality margins are
  all compared with the same `1e-9` tolerance.

### Added
- **ob-05 F7 — additive exact membership API.**
  `Lattice::contains_exact(&[i128])` decides membership of integer points
  in exact integer arithmetic with no tolerance: for `A_n` the coordinates
  must sum to zero, for `D_n` and for the integer points of `E8` they must
  sum to an even number.
  `Lattice::contains_exact_half(&[i128])` decides membership of the
  half-integer coset of E8 (the point tested is `m_i + 1/2`); it is
  `false` for `A_n` and `D_n`, which have no half-integer points.
  Both are new functions — no existing signature changed.

### Tests
- `tests/ob05_findings.rs`: named regression tests for the finding —
  `ob05_f7_contains_accepts_points_within_the_1e_9_tolerance`,
  `ob05_f7_exact_membership_disagrees_with_the_f64_path` and
  `ob05_f7_certificate_verify_uses_1e_9_tolerances`. They pin the
  documented behaviour (a point `1 + 5e-10` from D4 is accepted by the
  f64 path and rejected by exact arithmetic, a point `1 + 1e-6` is rejected
  by both) and cross-check the f64 and exact paths on a fixed, exhaustive
  set of lattice points. All cases are deterministic.

### Compatibility
- **No public API break.** `contains`, `verify`, `quantize`, `roots`
  and the `Lattice` methods keep their signatures and their numbers; the
  only additions are the two `contains_exact*` functions.
- The crate source is now `cargo fmt`-clean and
  `cargo clippy --all-targets -- -D warnings`-clean (published 0.1.0 was
  not). Those changes are formatting/lint-only, with no semantic effect.

## [0.1.0]

Initial release.
