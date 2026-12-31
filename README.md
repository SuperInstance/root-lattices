# root-lattices

Nearest-point quantization in root lattices A_n, D_n, E8 with **checkable
CVP certificates**, zero dependencies, MIT.

## Why root lattices
They are the most symmetric lattices in low dimensions; E8 is provably the
densest sphere packing in 8-D (Viazovska 2016) and the classic vector
quantizer. Nearest-point algorithms here are exact combinatorial procedures
(rounding + parity correction, Conway & Sloane), not generic floating-point
basis machinery — below the 2^53 scale guard the lattice point returned is
the true nearest point, so they can carry certificates. Membership is
decided by exact integer (i128) arithmetic over the rounded coordinates;
the *checks* around them run in f64 with a 1e-9 tolerance, and any
coordinate at or above 2^53 makes a certificate fail closed rather than
claim a distance an f64 cannot express; see [Precision](#precision).

## Measured (examples/demo.rs, 100k random points each, certificate verified every time)
| lattice | covering radius | worst observed | mean dist^2 | kissing number |
|---|---|---|---|---|
| A2 | 0.8165 | 0.8148 | 0.2764 | 6 |
| D4 | 1.0000 | 0.9665 | 0.4342 | 24 |
| E8 | 1.0000 | 0.9422 | 0.5736 | 240 |

Tests also verify exact agreement with brute-force CVP in A2/D3/D4, and the
E8 deep hole (1,0,...,0) at distance exactly 1.

## Usage
```rust
use root_lattices::*;
let cert = quantize(Lattice::E8, &[0.3, -1.2, 0.7, 0.0, 2.1, -0.4, 0.9, 0.1]);
assert!(cert.verify(&[0.3, -1.2, 0.7, 0.0, 2.1, -0.4, 0.9, 0.1]));
println!("quantization error^2 = {}", cert.dist2);
```

## Certificate semantics
`verify` independently re-checks lattice membership, distance arithmetic,
distance <= covering radius, and local optimality against all root
neighbors. For A_n, distance is measured from the projection onto the
sum-zero hyperplane (the lattice lives there; the normal component is not
quantization error). Note: the A_n covering radius here is sqrt(n/(n+1))
(simplex deep hole, roots of norm sqrt(2)) — the often-quoted
sqrt(n(n+2)/(12(n+1))) belongs to a different normalization; our test suite
caught exactly that confusion during development.

## Precision
Everything in this crate is f64, and the checks around the (exact)
nearest-point procedure use an absolute tolerance of 1e-9:

- `Lattice::contains` treats a coordinate as an integer — or, for the E8
  coset, a half-integer — when it lies within 1e-9 of one. A point up to
  1e-9 away from the lattice is therefore reported as contained:
  `D(4).contains(&[1.0 + 5e-10, 2.0, 3.0, 4.0])` is `true`, although that
  point is not in D4 exactly. Near the boundary the answer depends on the
  tolerance.
- `CvpCertificate::verify` compares the stored squared distance, the
  covering radius and the local-optimality margins with the same 1e-9
  tolerance.

For a tolerance-free membership decision use `Lattice::contains_exact`
(integer points) and `Lattice::contains_exact_half` (points of the form
`m + 1/2`); both are exact integer arithmetic, with no tolerance.

## Limitations
- Only A_n / D_n / E8 (no E6/E7, no Leech, no arbitrary bases — for those
  see `lll-certified` for reduction; generic CVP is NP-hard and this crate
  does not pretend otherwise).
- f64 coordinates with a 1e-9 tolerance in the membership and certificate
  checks; the lattice points themselves are integers/half-integers, and
  `contains_exact` / `contains_exact_half` decide membership exactly.

## What goes with this
`lll-certified` (reduce a general basis first), `gaussian-eisenstein`
(A2 = Eisenstein integers), `certified-spectral-gap`, `entropy-estimators`
(quantization + rate-distortion bookkeeping).

## Help improve this crate
Issues and PRs welcome — especially counterexamples: a certificate that
verifies but shouldn't, or a case that should certify and doesn't, is the
most valuable bug report possible here. If you use this in production,
a note saying so (and what for) helps prioritize.
