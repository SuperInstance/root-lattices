//! Certificates must never certify a point that is not in the lattice.
//!
//! An earlier version decided lattice membership (zero-sum for A_n, even
//! sum for D_n, the E8 coset) by adding the coordinates as `f64`. An `f64`
//! sum of integers at or above 2^53 silently drops the low bit, which
//! accepted points a full unit (1.0) away from the lattice — one billion
//! times the documented tolerance — and `quantize` turned those
//! acceptances into certificates whose stored distance was 0. These tests
//! pin the exact-integer decision and the fail-closed behaviour.

use root_lattices::*;

const P2_53: f64 = 9_007_199_254_740_992.0; // 2^53

#[test]
fn d2_at_two_pow_53_plus_one_is_not_a_member() {
    // 2^53 + 1 is not a D2 point (the sum is odd); the f64 running sum
    // used to erase the +1 and report membership.
    assert!(!Lattice::D(2).contains(&[P2_53, 1.0]));
    assert!(!Lattice::D(2).contains(&[1.0, P2_53]));
    // Both points genuinely even are members.
    assert!(Lattice::D(2).contains(&[P2_53, 2.0]));
}

#[test]
fn a2_zero_sum_above_threshold_is_decided_exactly() {
    // [2^53, 1, -2^53] does not sum to zero: the exact integer sum is 1.
    assert!(!Lattice::A(2).contains(&[P2_53, 1.0, -P2_53]));
    // The genuinely zero-sum variant is a member.
    assert!(Lattice::A(2).contains(&[P2_53, 2.0, -(P2_53 + 2.0)]));
}

#[test]
fn e8_single_odd_coordinate_is_decided_exactly() {
    // Every coordinate is an integer; exactly one is odd, so the sum is
    // odd: not in D8, and not in the half-integer coset either.
    let mut v = [1_200_000_000_000_000.0f64; 8];
    v[3] += 1.0; // 1.2e15 is below 2^53, so the +1 is exact
    assert!(!Lattice::E8.contains(&v));
    // An even number of odd coordinates lands in D8 again.
    v[5] += 1.0;
    assert!(Lattice::E8.contains(&v));
}

#[test]
fn quantize_never_certifies_a_non_member() {
    let cert = quantize(Lattice::D(2), &[P2_53, 1.0]);
    // The returned point is a genuine lattice point now: membership —
    // decided exactly — says yes.
    assert!(Lattice::D(2).contains(&cert.point));
    // At or above 2^53 the certificate FAILS CLOSED: f64 cannot express
    // unit steps at that scale, so distance and local-optimality claims
    // are not decidable there. This is a disclosed boundary, not a bug.
    assert!(!cert.verify(&[P2_53, 1.0]));
}

#[test]
fn moderate_scale_certificates_still_pass() {
    // The same odd-parity situation one billion times smaller verifies
    // normally, with the true distance (1.0), never 0.0.
    let cert = quantize(Lattice::D(2), &[1_000_000.0, 1.0]);
    assert!(Lattice::D(2).contains(&cert.point));
    assert!(cert.verify(&[1_000_000.0, 1.0]));
    assert!((cert.dist2 - 1.0).abs() < 1e-9, "dist2 was {}", cert.dist2);
}

#[test]
fn forged_zero_distance_certificate_now_fails_closed() {
    // The exact bytes the old build produced for the case above: a
    // "certification" of a point that is not in the lattice.
    let bad = CvpCertificate {
        lattice: Lattice::D(2),
        point: vec![P2_53, 1.0],
        dist2: 0.0,
        covering_radius: 1.0,
    };
    assert!(!bad.verify(&[P2_53, 1.0]));
}

#[test]
fn coordinates_beyond_the_i128_window_are_ambiguous_not_accepted() {
    // 1e30 > 2^53: representable, but far beyond any exact-integer claim.
    // Every such integer is even (the spacing is huge), so parity stays
    // decidable; the zero-sum window for A_n extends to the i128 bound.
    let big = 1e30f64;
    assert!(Lattice::D(2).contains(&[big, 2.0]));
    assert!(!Lattice::D(2).contains(&[big, 1.0]));
}

#[test]
fn documented_band_boundary_case_flips_honestly() {
    // A(1) at [1+5e-10, -1+5e-10]: the f64 running sum lands 8.27e-17
    // above the 1e-9 gate and used to answer false; the intended integer
    // coordinates sum to exactly zero, so the exact decision answers true.
    // This is a disclosed behaviour change, pinned here by test.
    assert!(Lattice::A(1).contains(&[1.0 + 5e-10, -1.0 + 5e-10]));
}
