use root_lattices::*;
fn main() {
    let mut seed = 42u64;
    let mut rng = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    for lat in [Lattice::A(2), Lattice::D(4), Lattice::E8] {
        let (mut worst, mut mean) = (0.0f64, 0.0f64);
        let trials = 100_000;
        for _ in 0..trials {
            let x: Vec<f64> = (0..lat.dim()).map(|_| rng() * 4.0 - 2.0).collect();
            let c = quantize(lat, &x);
            assert!(c.verify(&x));
            worst = worst.max(c.dist2.sqrt());
            mean += c.dist2;
        }
        println!(
            "{lat:?}: covering radius {:.4}, worst observed {:.4}, mean dist2 {:.4}, kissing {}",
            lat.covering_radius(),
            worst,
            mean / trials as f64,
            lat.kissing_number()
        );
    }
}
