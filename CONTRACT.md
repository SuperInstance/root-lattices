# Contract — root-lattices

quantize returns nearest point for A_n/D_n/E8 (brute-force-verified small dims); certificate verify() re-checks membership, distance, covering radius, root-neighbor optimality independently. A_n distance measured from hyperplane projection. Non-goals: arbitrary bases, E6/E7/Leech.

Zero dependencies. MIT. MSRV: stable Rust, edition 2021.

Numeric model: f64 coordinates; membership (contains) and certificate checks (verify) use an absolute tolerance of 1e-9. contains_exact (integer points) and contains_exact_half (points of the form m + 1/2) are exact integer predicates with no tolerance.
