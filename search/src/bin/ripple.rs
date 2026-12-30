//! ripple <corners> <degrees>..: the curve of ANGLES.md, built from its formula with no search: h = c(1 + eps F), F a ripple of period 180/q degrees.
//! Two tests: the conditions W and T at 40,000 angles, and the fit of a polygon of that many corners by the search's own fitter.
use cover::*; use std::f64::consts::PI;
fn step(x: f64) -> f64 { let x = x.clamp(0.0, 1.0); x * x * x * (10.0 - 15.0 * x + 6.0 * x * x) }
/// F at u, period 2: high on [1, 2]; on (0, 1) down to LOW > 0 before e, then to -1, and back.
const LOW: f64 = 0.01;
fn ripple(u: f64, high: f64, e: f64, w: f64, w0: f64) -> f64 { let u = u.rem_euclid(2.0); if u >= 1.0 { return high; } let u = u.min(1.0 - u);
    high - (high - LOW) * step(u / w0) - (1.0 + LOW) * step((u - e) / w) }
fn main() { let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect(); let n = a[0] as usize; for &deg in &a[1..] {
    let f = deg.to_radians(); let c = 0.5 / PI; let (x, y) = (1.0 / PI, (0.25 - 1.0 / PI / PI).sqrt()); let least = f.cos() / (1.0 + f.sin()); let mut best = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for q in (1..60).step_by(2).map(|q| q as f64) { let z = q * deg / 90.0; let e = (z - 2.0 * ((z - 1.0) / 2.0).round() - 1.0).abs() + 1e-6; if 2.0 * e >= 1.0 - least { continue; }
        for i in 1..=24 { let w = (0.5 - e) * i as f64 / 24.0; for w0 in if e < 0.03 { vec![0.03, 0.1, 0.2] } else { vec![e / 2.0, e] } { for j in 1..20 { let high = least + (1.0 - least) * (j * j) as f64 / 600.0; let e = e.max(w0);
            if e + w > 0.5 || w0 > e { continue; } let m = (0..400).map(|t| ripple((t as f64 + 0.5) / 200.0, high, e, w, w0)).sum::<f64>() / 400.0;
            let k = 1.0 + 5.7736 * ((high - LOW) / w0 / w0).max((1.0 + LOW) / w / w) * (q * 2.0 / PI).powi(2); // F >= -1, and |step''| <= 10/sqrt 3: so h + h'' > 0
            let eps = 0.9 / k; if m * eps < best.0 { best = (m * eps, q, high, e, w, w0, eps); } } } } }
    let (m, q, high, e, w, w0, eps) = best; if q == 0.0 { println!("{deg}: no such ripple"); continue; }
    let g = |t: f64| ripple(t * q * 2.0 / PI, high, e, w, w0); let slack = (0..40000).map(|i| { let t = PI * i as f64 / 40000.0; g(t).max(f.cos() * g(t) + f.sin() * g(t + PI / 2.0) + g(t + f).min(g(t - f))) }).fold(9.0, f64::min);
    let k: Vec<P> = (0..n).map(|i| { let (t0, t1) = (2.0 * PI * i as f64 / n as f64, 2.0 * PI * (i + 1) as f64 / n as f64); let (h0, h1) = (c * (1.0 + eps * g(t0)), c * (1.0 + eps * g(t1))); let s = (t1 - t0).sin(); [(h0 * t1.sin() - h1 * t0.sin()) / s, (h1 * t0.cos() - h0 * t1.cos()) / s] }).collect();
    let d = x * f.cos() + y * f.sin() - c * (1.0 + f.cos() + f.sin()); let (s, t) = (d / f.cos(), d / f.sin()); let sh = Shape::of_points(&[[0.0, 0.0], [x, 0.0], [x, y - t], [x - s, y], [0.0, y]]);
    println!("{deg}: ripple q {q}, size {eps:.1e}, length 1 - {:.2e}, corners kept {} of {n}, least excess of W or T {slack:.1e}, fitted scale {:.8} (circle {:.8}, segment {:.6})", -m, hull(&k).len(), scale(&sh, &unit(&k), 900), scale(&sh, &regular(n), 60), scale(&sh, &segment(), 180)); } }
