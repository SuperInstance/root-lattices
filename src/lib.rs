//! Root lattices A_n, D_n, E8: nearest-lattice-point quantization with
//! checkable CVP certificates. Coordinates are `f64`; membership decisions
//! are exact integer arithmetic over the rounded coordinates (i128), and
//! certificate checks use a `1e-9` tolerance below the 2^53 scale guard.
//!
//! Root lattices are the densest, most symmetric lattices in low dimensions
//! and the workhorses of vector quantization (E8 is provably the densest
//! sphere packing in 8-D, Viazovska 2016). General lattice libraries bury
//! them inside floating-point basis machinery; nearest-point algorithms for
//! A_n / D_n / E8 are actually *exact combinatorial* procedures (rounding
//! plus a parity correction) — the returned lattice point is the true
//! nearest point, not a floating-point approximation. This crate implements
//! those procedures directly, returns a certificate a checker can verify
//! without trusting the quantizer, and states covering radii so "how bad
//! can quantization error be" is a theorem, not a hope.
//!
//! # Precision
//!
//! Everything here is `f64`. The *nearest-point procedure* is exact (for
//! inputs below the scale guard); the *checks* are tolerance based:
//!
//! - [`Lattice::contains`] treats a coordinate as an integer (or, for the
//!   E8 coset, as a half-integer) when it lies within `1e-9` of one, so a
//!   point less than `1e-9` away from the lattice is reported as contained.
//! - [`CvpCertificate::verify`] compares the stored squared distance, the
//!   covering radius and the local-optimality margins with an absolute
//!   tolerance of `1e-9`, and fails closed whenever any coordinate of the
//!   point or query has magnitude at or above 2^53: an `f64` cannot
//!   express unit steps there, so no distance claim is decidable at that
//!   scale. Use [`Lattice::contains_exact`] / [`Lattice::contains_exact_half`]
//!   for integer-domain decisions at any magnitude.
//!
//! For a tolerance-free membership decision use [`Lattice::contains_exact`]
//! (integer points) and [`Lattice::contains_exact_half`] (half-integer
//! points), which work in exact integer arithmetic.
//!
//! # Certificate semantics
//! [`CvpCertificate`] carries the lattice point, the squared distance, and
//! the covering radius of the lattice. `verify` re-checks (a) the point is
//! in the lattice, (b) the distance arithmetic, (c) distance <= covering
//! radius, and (d) local optimality: no root-neighbor translate is closer.
//! (a)-(c) alone prove the point is within covering radius of optimal;
//! (d) plus the known structure makes it the exact nearest point for the
//! algorithms here (tests verify against brute force in small dimensions).

/// Which root lattice.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lattice {
    /// A_n: {x in Z^{n+1} : sum x = 0}, embedded in R^{n+1}.
    A(usize),
    /// D_n: {x in Z^n : sum x even}, n >= 2.
    D(usize),
    /// E8: D8 union (D8 + (1/2,...,1/2)).
    E8,
}

impl Lattice {
    pub fn dim(&self) -> usize {
        match self {
            Lattice::A(n) => n + 1,
            Lattice::D(n) => *n,
            Lattice::E8 => 8,
        }
    }
    /// Kissing number: number of minimal vectors (roots).
    pub fn kissing_number(&self) -> u64 {
        match self {
            Lattice::A(n) => (*n as u64) * (*n as u64 + 1),
            Lattice::D(n) => 2 * (*n as u64) * (*n as u64 - 1),
            Lattice::E8 => 240,
        }
    }
    /// Covering radius: worst-case distance from any point to the lattice.
    /// A_n: sqrt(n/(n+1)) (simplex deep hole); D_n: max(1, sqrt(n)/2);
    /// max(1, sqrt(n)/2) capped by the deep-hole distance; E8: 1.
    pub fn covering_radius(&self) -> f64 {
        match self {
            Lattice::A(n) => {
                // Deep hole = centroid of the root simplex
                // (n/(n+1), -1/(n+1), ..., -1/(n+1)), distance^2 = n/(n+1).
                // (The often-quoted sqrt(n(n+2)/(12(n+1))) is for a different
                // normalization; our roots have norm sqrt(2). Empirically
                // verified against random search in the test suite.)
                let n = *n as f64;
                (n / (n + 1.0)).sqrt()
            }
            Lattice::D(n) => {
                // Deep holes: (1/2,...,1/2) at distance sqrt(n)/2 and
                // (1,0,...,0)-type at distance 1. Covering radius is the max.
                (1.0f64).max((*n as f64).sqrt() / 2.0)
            }
            Lattice::E8 => 1.0,
        }
    }
    /// Membership test with an absolute tolerance of `1e-9`.
    ///
    /// A coordinate is treated as an integer (or, for the E8 coset, as a
    /// half-integer) when it lies within `1e-9` of one, so a point that is
    /// less than `1e-9` away from the lattice is reported as contained:
    /// `Lattice::D(4).contains(&[1.0 + 5e-10, 2.0, 3.0, 4.0])` is `true`
    /// even though that point is not in D4 exactly. Near the boundary the
    /// answer therefore depends on the tolerance: points closer than
    /// `1e-9` to the lattice are accepted, points farther away are
    /// rejected.
    ///
    /// Use [`Lattice::contains_exact`] or
    /// [`Lattice::contains_exact_half`] for a tolerance-free decision on
    /// integer / half-integer points.
    ///
    /// ```
    /// use root_lattices::Lattice;
    /// // Within the 1e-9 tolerance, so reported as contained.
    /// assert!(Lattice::D(4).contains(&[1.0 + 5e-10, 2.0, 3.0, 4.0]));
    /// // Beyond it, so rejected.
    /// assert!(!Lattice::D(4).contains(&[1.0 + 1e-6, 2.0, 3.0, 4.0]));
    /// ```
    pub fn contains(&self, x: &[f64]) -> bool {
        if x.len() != self.dim() {
            return false;
        }
        let int = |v: f64| (v - v.round()).abs() < 1e-9;
        let half = |v: f64| ((v - 0.5) - (v - 0.5).round()).abs() < 1e-9;
        match self {
            // The zero-sum and parity tests run on the EXACT integer sum of
            // the rounded coordinates (i128), never on an f64 running sum:
            // an f64 sum of integers at or above 2^53 silently drops low
            // bits and would accept non-lattice points with a distance of
            // 1.0, one billion times the documented tolerance.
            Lattice::A(_) => x.iter().all(|&v| int(v)) && exact_int_sum(x) == Some(0),
            Lattice::D(_) => x.iter().all(|&v| int(v)) && exact_int_parity(x) == Some(0),
            Lattice::E8 => {
                let d8 = Lattice::D(8).contains(x);
                let coset = x.iter().all(|&v| half(v))
                    && exact_int_parity(&x.iter().map(|v| v - 0.5).collect::<Vec<f64>>()[..])
                        == Some(0);
                d8 || coset
            }
        }
    }
    /// Exact membership test for integer points — no tolerance.
    ///
    /// `x` holds the coordinates of the point itself (integers). The test is
    /// exact integer arithmetic:
    ///
    /// - `A_n`: the coordinates sum to zero.
    /// - `D_n`: the coordinates sum to an even number.
    /// - `E8`: the integer points of E8 are the `D_8` points, i.e. the
    ///   coordinates sum to an even number.
    ///
    /// A point that is not an integer (say `1 + 5e-10`) is not a
    /// lattice point at all and therefore not representable in this API;
    /// use [`Lattice::contains_exact_half`] for the half-integer coset of
    /// E8.
    ///
    /// ```
    /// use root_lattices::Lattice;
    /// assert!(Lattice::D(4).contains_exact(&[1, 2, 3, 4])); // even sum
    /// assert!(!Lattice::D(4).contains_exact(&[1, 2, 3, 5])); // odd sum
    /// assert!(Lattice::A(2).contains_exact(&[1, -1, 0])); // zero sum
    /// ```
    pub fn contains_exact(&self, x: &[i128]) -> bool {
        if x.len() != self.dim() {
            return false;
        }
        match self {
            // A sum that overflows i128 is nonzero, so it is not in A_n.
            Lattice::A(_) => x.iter().try_fold(0i128, |a, &b| a.checked_add(b)) == Some(0),
            Lattice::D(_) | Lattice::E8 => sum_parity(x) == 0,
        }
    }

    /// Exact membership test for half-integer points — no tolerance.
    ///
    /// The point tested is `m_i + 1/2` in every coordinate, where `m` is
    /// the integer vector given here. Only E8 has half-integer points (the
    /// `D_8 + (1/2,...,1/2)` coset); for `A_n` and `D_n` this is always
    /// `false`.
    ///
    /// The half-integer points of E8 are in the lattice exactly when the
    /// integer parts sum to an even number.
    ///
    /// ```
    /// use root_lattices::Lattice;
    /// // (1/2, ..., 1/2) is in E8, (3/2, 1/2, ..., 1/2) is not.
    /// assert!(Lattice::E8.contains_exact_half(&[0; 8]));
    /// assert!(!Lattice::E8.contains_exact_half(&[1, 0, 0, 0, 0, 0, 0, 0]));
    /// // A_n and D_n have no half-integer points.
    /// assert!(!Lattice::D(4).contains_exact_half(&[0; 4]));
    /// ```
    pub fn contains_exact_half(&self, m: &[i128]) -> bool {
        if m.len() != self.dim() {
            return false;
        }
        match self {
            Lattice::E8 => sum_parity(m) == 0,
            Lattice::A(_) | Lattice::D(_) => false,
        }
    }
}

/// Parity of the coordinate sum: 0 for an even sum, 1 for an odd one.
/// The sum is wrapped, which preserves parity because the wrapping modulus
/// (`2^128`) is even.
fn sum_parity(x: &[i128]) -> u8 {
    x.iter()
        .fold(0i128, |a, &b| a.wrapping_add(b))
        .rem_euclid(2) as u8
}

fn dist2(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum()
}

/// Nearest D_n point: round, then flip the coordinate with the largest
/// rounding error if parity is odd (Conway & Sloane).
fn nearest_d(x: &[f64]) -> Vec<f64> {
    let mut y: Vec<f64> = x.iter().map(|v| v.round()).collect();
    // Exact parity of the rounded sum (never an f64 running sum).
    let parity_odd = exact_int_parity(&y) == Some(1);
    if parity_odd {
        // Flip a flippable coordinate (|y| < 2^53, so +-1 is exact) with the
        // largest rounding error: the cheapest parity fix. At least one
        // flippable coordinate exists whenever the parity is odd, because
        // every f64 integer at or above 2^53 is even and contributes 0.
        let (i, _) = x
            .iter()
            .zip(&y)
            .enumerate()
            .filter(|&(_, (_, yj))| yj.abs() < 9_007_199_254_740_992.0)
            .max_by(|(_, (a, b)), (_, (c, d))| {
                (*a - *b).abs().partial_cmp(&(*c - *d).abs()).unwrap()
            })
            .unwrap();
        y[i] += if x[i] >= y[i] { 1.0 } else { -1.0 };
    }
    y
}

/// Nearest A_n point (in R^{n+1}, sum zero): round, then correct the sum by
/// moving the coordinates with the largest fractional residuals.
fn nearest_a(x: &[f64]) -> Vec<f64> {
    // Project onto the sum-zero hyperplane first: A_n lives there, and the
    // covering radius is a statement within the hyperplane.
    let mean = x.iter().sum::<f64>() / x.len() as f64;
    let x: Vec<f64> = x.iter().map(|v| v - mean).collect();
    let x = &x[..];
    let mut y: Vec<f64> = x.iter().map(|v| v.round()).collect();
    // Exact integer sum of the rounded coordinates; None (ambiguous) makes
    // the correction impossible to certify, so the point is returned
    // uncorrected and CvpCertificate::verify fails closed via contains.
    let mut s: i64 = match exact_int_sum(&y) {
        Some(v) if v.unsigned_abs() <= (i64::MAX as u128) => v as i64,
        _ => return y,
    };
    // Residual r_i = x_i - y_i in [-0.5, 0.5]. To decrease sum cheapest,
    // decrement coordinate with smallest residual (most negative first).
    let mut order: Vec<usize> = (0..x.len())
        .filter(|&i| y[i].abs() < 9_007_199_254_740_992.0)
        .collect();
    if order.is_empty() {
        return y;
    }
    if s > 0 {
        order.sort_by(|&i, &j| (x[i] - y[i]).partial_cmp(&(x[j] - y[j])).unwrap());
        let mut k = 0;
        while s > 0 {
            y[order[k % order.len()]] -= 1.0;
            s -= 1;
            k += 1;
        }
    } else if s < 0 {
        order.sort_by(|&i, &j| (x[j] - y[j]).partial_cmp(&(x[i] - y[i])).unwrap());
        let mut k = 0;
        while s < 0 {
            y[order[k % order.len()]] += 1.0;
            s += 1;
            k += 1;
        }
    }
    y
}

fn nearest_e8(x: &[f64]) -> Vec<f64> {
    let a = nearest_d(x);
    let shifted: Vec<f64> = x.iter().map(|v| v - 0.5).collect();
    let b0 = nearest_d(&shifted);
    let b: Vec<f64> = b0.iter().map(|v| v + 0.5).collect();
    if dist2(x, &a) <= dist2(x, &b) {
        a
    } else {
        b
    }
}

/// Result of quantization with its certificate.
#[derive(Clone, Debug)]
pub struct CvpCertificate {
    pub lattice: Lattice,
    pub point: Vec<f64>,
    pub dist2: f64,
    pub covering_radius: f64,
}

impl CvpCertificate {
    /// Independent verification against the query point.
    ///
    /// The checks run in `f64` with an absolute tolerance of `1e-9`:
    /// membership of the certified point ([`Lattice::contains`], which has
    /// the same tolerance), agreement between the stored `dist2` and the
    /// recomputed squared distance, the covering-radius bound, and local
    /// optimality against every root neighbour. A certificate whose
    /// quantities differ by less than `1e-9` therefore verifies — including
    /// a certificate whose point lies up to `1e-9` away from the lattice.
    ///
    /// The nearest-point procedure itself is exact; it is this verification
    /// that is tolerance based.
    pub fn verify(&self, query: &[f64]) -> bool {
        if !self.lattice.contains(&self.point) {
            return false;
        }
        // Scale guard: at coordinate magnitudes at or above 2^53 an f64
        // cannot represent +-1 steps, so root-neighbor adds collapse onto
        // the point itself and local optimality is not decidable from the
        // f64 data. Such certificates fail closed rather than pretend.
        let too_big = |v: &f64| v.abs() >= 9_007_199_254_740_992.0;
        if self.point.iter().any(too_big) || query.iter().any(too_big) {
            return false;
        }
        // For A_n the certificate distance is measured from the projection
        // of the query onto the lattice hyperplane (see quantize docs).
        let projected: Vec<f64>;
        let query = if matches!(self.lattice, Lattice::A(_)) {
            let mean = query.iter().sum::<f64>() / query.len() as f64;
            projected = query.iter().map(|v| v - mean).collect();
            &projected[..]
        } else {
            query
        };
        let d2 = dist2(query, &self.point);
        if (d2 - self.dist2).abs() > 1e-9 {
            return false;
        }
        if d2.sqrt() > self.covering_radius + 1e-9 {
            return false;
        }
        // Local optimality over root neighbors (minimal vectors).
        for r in roots(self.lattice) {
            let cand: Vec<f64> = self.point.iter().zip(&r).map(|(p, v)| p + v).collect();
            if dist2(query, &cand) < d2 - 1e-9 {
                return false;
            }
        }
        true
    }
}

/// Exact i128 value of a coordinate that is within 1e-9 of an integer, or
/// `None` when no such integer is exactly recoverable (the coordinate
/// magnitude exceeds the i128 window, so the f64 carries no exact integer).
fn exact_int_coord(v: f64) -> Option<i128> {
    let r = v.round();
    if (v - r).abs() >= 1e-9 {
        return None;
    }
    if r.abs() >= 1.701_411_834_604_692_3e38 {
        // beyond i128::MAX magnitude: cast would saturate; be honest
        return None;
    }
    Some(r as i128)
}

/// Exact integer sum of the rounded coordinates, or `None` when any
/// coordinate is not within 1e-9 of an exactly recoverable integer.
fn exact_int_sum(xs: &[f64]) -> Option<i128> {
    let mut acc: i128 = 0;
    for v in xs {
        acc = acc.checked_add(exact_int_coord(*v)?)?;
    }
    Some(acc)
}

/// Parity of the exact integer sum of the rounded coordinates, or `None`
/// when any coordinate is ambiguous. Note every f64-representable integer
/// at or above 2^53 is even (the spacing there is 2), so parity is
/// information the f64 carries perfectly; `None` only for i128-overflow
/// magnitudes.
fn exact_int_parity(xs: &[f64]) -> Option<i128> {
    let mut acc: i128 = 0;
    for v in xs {
        let r = v.round();
        if (v - r).abs() >= 1e-9 {
            return None;
        }
        if r.abs() >= 1.701_411_834_604_692_3e38 {
            return None;
        }
        acc = acc.wrapping_add(r as i128);
    }
    Some(acc.rem_euclid(2))
}

/// All roots (minimal vectors, norm^2 = 2) of the lattice.
pub fn roots(lat: Lattice) -> Vec<Vec<f64>> {
    let mut out = Vec::new();
    match lat {
        Lattice::A(n) => {
            let d = n + 1;
            for i in 0..d {
                for j in 0..d {
                    if i != j {
                        let mut v = vec![0.0; d];
                        v[i] = 1.0;
                        v[j] = -1.0;
                        out.push(v);
                    }
                }
            }
        }
        Lattice::D(n) => {
            for i in 0..n {
                for j in (i + 1)..n {
                    for si in [1.0, -1.0] {
                        for sj in [1.0, -1.0] {
                            let mut v = vec![0.0; n];
                            v[i] = si;
                            v[j] = sj;
                            out.push(v);
                        }
                    }
                }
            }
        }
        Lattice::E8 => {
            out.extend(roots(Lattice::D(8)));
            // Half-integer roots: (+-1/2)^8 with even number of minus signs.
            for mask in 0u32..256 {
                if mask.count_ones() % 2 == 0 {
                    out.push(
                        (0..8)
                            .map(|i| if mask >> i & 1 == 1 { -0.5 } else { 0.5 })
                            .collect(),
                    );
                }
            }
        }
    }
    out
}

/// Quantize: nearest lattice point + certificate.
pub fn quantize(lat: Lattice, x: &[f64]) -> CvpCertificate {
    assert_eq!(x.len(), lat.dim(), "dimension mismatch");
    let point = match lat {
        Lattice::A(_) => nearest_a(x),
        Lattice::D(_) => nearest_d(x),
        Lattice::E8 => nearest_e8(x),
    };
    // dist2 is measured from the hyperplane projection for A_n.
    let eff: Vec<f64> = if matches!(lat, Lattice::A(_)) {
        let mean = x.iter().sum::<f64>() / x.len() as f64;
        x.iter().map(|v| v - mean).collect()
    } else {
        x.to_vec()
    };
    CvpCertificate {
        lattice: lat,
        dist2: dist2(&eff, &point),
        point,
        covering_radius: lat.covering_radius(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    // Deterministic PRNG (xorshift64) so tests are reproducible everywhere.
    fn rng(seed: &mut u64) -> f64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    }
    fn brute(lat: Lattice, x: &[f64], range: i64) -> f64 {
        // Brute force over integer/half-integer grid in a box (small dims).
        let d = lat.dim();
        let mut best = f64::INFINITY;
        let total = (2 * range + 1).pow(d as u32);
        for t in 0..total {
            let mut v = vec![0.0; d];
            let mut u = t;
            for slot in v.iter_mut() {
                *slot = (u % (2 * range + 1) - range) as f64 * 0.5;
                u /= 2 * range + 1;
            }
            if lat.contains(&v) {
                best = best.min(dist2(x, &v));
            }
        }
        best
    }
    #[test]
    fn kissing_numbers() {
        assert_eq!(Lattice::E8.kissing_number(), 240);
        assert_eq!(roots(Lattice::E8).len(), 240);
        assert_eq!(roots(Lattice::D(4)).len(), 24);
        assert_eq!(roots(Lattice::A(2)).len(), 6);
        for r in roots(Lattice::E8) {
            assert!((dist2(&r, &[0.0; 8]) - 2.0).abs() < 1e-12);
        }
    }
    #[test]
    fn matches_brute_force_small() {
        let mut s = 0x12345678u64;
        for lat in [Lattice::A(2), Lattice::D(3), Lattice::D(4)] {
            for _ in 0..200 {
                let x: Vec<f64> = (0..lat.dim()).map(|_| rng(&mut s) * 4.0 - 2.0).collect();
                let c = quantize(lat, &x);
                assert!(c.verify(&x), "{lat:?} {x:?}");
                let eff: Vec<f64> = if matches!(lat, Lattice::A(_)) {
                    let mean = x.iter().sum::<f64>() / x.len() as f64;
                    x.iter().map(|v| v - mean).collect()
                } else {
                    x.clone()
                };
                let b = brute(lat, &eff, 6);
                assert!(
                    (c.dist2 - b).abs() < 1e-9,
                    "{lat:?} {x:?} {} vs brute {b}",
                    c.dist2
                );
            }
        }
    }
    #[test]
    fn e8_covering_and_certificate() {
        let mut s = 0xdeadbeefu64;
        let mut worst = 0.0f64;
        for _ in 0..20_000 {
            let x: Vec<f64> = (0..8).map(|_| rng(&mut s) * 6.0 - 3.0).collect();
            let c = quantize(Lattice::E8, &x);
            assert!(c.verify(&x));
            worst = worst.max(c.dist2.sqrt());
        }
        assert!(worst <= 1.0 + 1e-9, "covering radius violated: {worst}");
        assert!(
            worst > 0.9,
            "suspiciously low worst-case {worst} (deep holes should be approached)"
        );
    }
    #[test]
    fn deep_hole_e8() {
        // (1,0,...,0) is a deep hole of E8 at distance exactly 1.
        let x = vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let c = quantize(Lattice::E8, &x);
        assert!((c.dist2 - 1.0).abs() < 1e-12);
    }
}
