# root-lattices

Nearest-point quantization in root lattices A_n, D_n, E8 with **checkable
CVP certificates**, zero dependencies, MIT.

## Why root lattices
They are the most symmetric lattices in low dimensions; E8 is provably the
densest sphere packing in 8-D (Viazovska 2016) and the classic vector
quantizer. Nearest-point algorithms here are exact combinatorial procedures
(rounding + parity correction, Conway & Sloane), not generic floating-point
basis machinery — so they can carry certificates.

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

## Limitations
- Only A_n / D_n / E8 (no E6/E7, no Leech, no arbitrary bases — for those
  see `lll-certified` for reduction; generic CVP is NP-hard and this crate
  does not pretend otherwise).
- f64 coordinates; lattice points themselves are integers/half-integers.

## What goes with this
`lll-certified` (reduce a general basis first), `gaussian-eisenstein`
(A2 = Eisenstein integers), `certified-spectral-gap`, `entropy-estimators`
(quantization + rate-distortion bookkeeping).

## Help improve this crate
Issues and PRs welcome — especially counterexamples: a certificate that
verifies but shouldn't, or a case that should certify and doesn't, is the
most valuable bug report possible here. If you use this in production,
a note saying so (and what for) helps prioritize.
