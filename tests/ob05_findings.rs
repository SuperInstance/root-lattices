//! Regression tests for ob-05 F7 — `root-lattices` 0.1.0 was advertised
//! as "Exact root lattices ..." while membership and certificate checks run
//! in `f64` with a `1e-9` tolerance.
//!
//! All cases are deterministic: fixed points, no RNG.

use root_lattices::{quantize, CvpCertificate, Lattice};

/// Exact membership oracle for a rational point, in integer arithmetic only.
///
/// A root-lattice point has integral doubled coordinates, so `2p` is
/// integral exactly when the point can be a lattice point at all; the
/// integer part of a half-integer point is then `(2p - 1) / 2`.
fn exact_contains(lat: Lattice, p: &[(i128, i128)]) -> bool {
    let mut doubled = Vec::with_capacity(p.len());
    for &(num, den) in p {
        assert!(den != 0, "denominator must not be zero");
        let twice = num.checked_mul(2).expect("numerator too large");
        if twice % den != 0 {
            // Not on the half-integer grid, hence not a root-lattice point.
            return false;
        }
        doubled.push(twice / den);
    }
    if doubled.iter().all(|&v| v % 2 == 0) {
        let ints: Vec<i128> = doubled.iter().map(|&v| v / 2).collect();
        lat.contains_exact(&ints)
    } else if doubled.iter().all(|&v| v % 2 != 0) {
        let halves: Vec<i128> = doubled.iter().map(|&v| (v - 1) / 2).collect();
        lat.contains_exact_half(&halves)
    } else {
        // Root lattices have all-integer or all-half-integer points only.
        false
    }
}

/// All coordinate vectors over `values` in `dim` dimensions.
fn grid(values: &[i64], dim: usize) -> Vec<Vec<i64>> {
    let mut out = vec![Vec::new()];
    for _ in 0..dim {
        let mut next = Vec::new();
        for prefix in &out {
            for &v in values {
                let mut p = prefix.clone();
                p.push(v);
                next.push(p);
            }
        }
        out = next;
    }
    out
}

/// The f64 path accepts a point that is within the 1e-9 tolerance of the
/// lattice: the builder measured `D(4).contains(&[1.0 + 5e-10, 2, 3, 4])`
/// as `true` although that point is not in D4.
#[test]
fn ob05_f7_contains_accepts_points_within_the_1e_9_tolerance() {
    let near = 1.0 + 5e-10;
    assert!(
        Lattice::D(4).contains(&[near, 2.0, 3.0, 4.0]),
        "the f64 path must accept a point within 1e-9 of D4"
    );
    // The same point, exactly: 1 + 5e-10 = 2000000001 / 2000000000.
    assert!(!exact_contains(
        Lattice::D(4),
        &[(2000000001, 2000000000), (2, 1), (3, 1), (4, 1)]
    ));
    // A genuine lattice point is accepted by both paths.
    assert!(Lattice::D(4).contains(&[1.0, 2.0, 3.0, 4.0]));
    assert!(exact_contains(
        Lattice::D(4),
        &[(1, 1), (2, 1), (3, 1), (4, 1)]
    ));
}

/// Beyond the tolerance the f64 path rejects, and so does exact arithmetic:
/// the tolerance is the only thing that separates the two.
#[test]
fn ob05_f7_contains_rejects_points_beyond_the_tolerance() {
    // 1 + 1e-6 is far outside the 1e-9 band.
    assert!(!Lattice::D(4).contains(&[1.0 + 1e-6, 2.0, 3.0, 4.0]));
    assert!(!exact_contains(
        Lattice::D(4),
        &[(1000001, 1000000), (2, 1), (3, 1), (4, 1)]
    ));
    // Not an integer at all.
    assert!(!Lattice::D(4).contains(&[1.5, 2.0, 3.0, 4.0]));
    assert!(!exact_contains(
        Lattice::D(4),
        &[(3, 2), (2, 1), (3, 1), (4, 1)]
    ));
    // Integers, but the sum is odd, so the point is outside D4.
    assert!(!Lattice::D(4).contains(&[1.0, 2.0, 3.0, 5.0]));
    assert!(!exact_contains(
        Lattice::D(4),
        &[(1, 1), (2, 1), (3, 1), (5, 1)]
    ));
}

/// On lattice-exact points the f64 predicate and the exact predicates agree;
/// they differ exactly where the 1e-9 tolerance bites.
#[test]
fn ob05_f7_exact_membership_disagrees_with_the_f64_path() {
    // A_n: integer points in {-1,0,1}^3.
    for p in grid(&[-1, 0, 1], 3) {
        let f: Vec<f64> = p.iter().map(|&v| v as f64).collect();
        let exact = exact_contains(
            Lattice::A(2),
            &p.iter().map(|&v| (v as i128, 1)).collect::<Vec<_>>(),
        );
        assert_eq!(Lattice::A(2).contains(&f), exact, "A2 point {p:?}");
    }
    // D_n: integer points in {-1,0,1}^3.
    for p in grid(&[-1, 0, 1], 3) {
        let f: Vec<f64> = p.iter().map(|&v| v as f64).collect();
        let exact = exact_contains(
            Lattice::D(3),
            &p.iter().map(|&v| (v as i128, 1)).collect::<Vec<_>>(),
        );
        assert_eq!(Lattice::D(3).contains(&f), exact, "D3 point {p:?}");
    }
    // E8: integer points in {-1,0,1}^8.
    for p in grid(&[-1, 0, 1], 8) {
        let f: Vec<f64> = p.iter().map(|&v| v as f64).collect();
        let exact = exact_contains(
            Lattice::E8,
            &p.iter().map(|&v| (v as i128, 1)).collect::<Vec<_>>(),
        );
        assert_eq!(Lattice::E8.contains(&f), exact, "E8 integer point {p:?}");
    }
    // E8: half-integer points of the coset, m in {0,1}^8, i.e. m + 1/2.
    for m in grid(&[0, 1], 8) {
        let f: Vec<f64> = m.iter().map(|&v| v as f64 + 0.5).collect();
        let exact = exact_contains(
            Lattice::E8,
            &m.iter()
                .map(|&v| (2 * v as i128 + 1, 2))
                .collect::<Vec<_>>(),
        );
        assert_eq!(Lattice::E8.contains(&f), exact, "E8 half point {m:?}");
    }
    // The builder's spot checks: (1/2)^8 is in E8, (3/2, 1/2, ..., 1/2) is not.
    assert!(Lattice::E8.contains(&[0.5; 8]));
    assert!(Lattice::E8.contains_exact_half(&[0; 8]));
    assert!(!Lattice::E8.contains(&[1.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5]));
    assert!(!Lattice::E8.contains_exact_half(&[1, 0, 0, 0, 0, 0, 0, 0]));
}

/// Certificate verification carries the same 1e-9 tolerances: a squared
/// distance off by less than that still verifies, and a certified point up
/// to 1e-9 away from the lattice is accepted as a lattice point.
#[test]
fn ob05_f7_certificate_verify_uses_1e_9_tolerances() {
    let query = [0.1, 0.2, 0.3, 0.4];
    let cert = quantize(Lattice::D(4), &query);
    assert!(cert.verify(&query));

    // A squared distance off by less than the tolerance still verifies ...
    let mut nudged = cert.clone();
    nudged.dist2 += 1e-10;
    assert!(nudged.verify(&query));
    // ... and one off by more does not.
    let mut off = cert.clone();
    off.dist2 += 1e-8;
    assert!(!off.verify(&query));

    // A certificate whose point is 5e-10 away from a lattice point verifies,
    // because the membership check has the same tolerance.
    let near = [1.0 + 5e-10, 2.0, 3.0, 4.0];
    let near_cert = CvpCertificate {
        lattice: Lattice::D(4),
        point: near.to_vec(),
        dist2: 0.0,
        covering_radius: Lattice::D(4).covering_radius(),
    };
    assert!(near_cert.verify(&near));
    // ... but that point is not in D4 exactly.
    assert!(!exact_contains(
        Lattice::D(4),
        &[(2000000001, 2000000000), (2, 1), (3, 1), (4, 1)]
    ));
}
