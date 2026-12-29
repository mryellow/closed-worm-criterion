//! Fits, escaping curves, least hulls and shapes for convex covers of closed curves of length 1. Floating point: evidence, not proof.
pub mod pattern;
use std::f64::consts::PI;
pub type P = [f64; 2];

pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 { self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15); let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB); z ^ (z >> 31) }
    pub fn f(&mut self) -> f64 { (self.next() >> 11) as f64 / (1u64 << 53) as f64 }
    pub fn gauss(&mut self) -> f64 { (-2.0 * (1.0 - self.f()).ln()).sqrt() * (2.0 * PI * self.f()).cos() }
}

// ---------- plane geometry ----------
pub fn sub(a: P, b: P) -> P { [a[0] - b[0], a[1] - b[1]] }
pub fn dot(a: P, b: P) -> f64 { a[0] * b[0] + a[1] * b[1] }
pub fn cross(a: P, b: P) -> f64 { a[0] * b[1] - a[1] * b[0] }
pub fn norm(a: P) -> f64 { a[0].hypot(a[1]) }
pub fn length(k: &[P]) -> f64 { (0..k.len()).map(|i| norm(sub(k[(i + 1) % k.len()], k[i]))).sum() }
pub fn area(k: &[P]) -> f64 { (0..k.len()).map(|i| cross(k[i], k[(i + 1) % k.len()])).sum::<f64>() / 2.0 }
/// Indices of the hull's corners, anticlockwise.
pub fn hull(p: &[P]) -> Vec<usize> {
    let mut o: Vec<usize> = (0..p.len()).collect(); o.sort_unstable_by(|&a, &b| p[a].partial_cmp(&p[b]).unwrap());
    let mut h: Vec<usize> = vec![];
    for pass in 0..2 { let base = h.len();
        let mut go = |i: usize| { while h.len() >= base + 2 && cross(sub(p[h[h.len() - 1]], p[h[h.len() - 2]]), sub(p[i], p[h[h.len() - 2]])) <= 0.0 { h.pop(); } h.push(i); };
        if pass == 0 { o.iter().for_each(|&i| go(i)) } else { o.iter().rev().for_each(|&i| go(i)) }
        h.pop(); }
    h
}
/// The curve with the mean of its corners at 0 and length 1.
pub fn unit(k: &[P]) -> Vec<P> {
    let (n, l) = (k.len() as f64, length(k)); let m = [k.iter().map(|v| v[0]).sum::<f64>() / n, k.iter().map(|v| v[1]).sum::<f64>() / n];
    k.iter().map(|v| [(v[0] - m[0]) / l, (v[1] - m[1]) / l]).collect()
}
pub fn segment() -> Vec<P> { vec![[-0.25, 0.0], [0.25, 0.0]] }
pub fn rect(w: f64) -> Vec<P> { let (a, b) = (0.25 - w / 2.0, w / 2.0); vec![[-a, -b], [a, -b], [a, b], [-a, b]] }
pub fn regular(n: usize) -> Vec<P> { unit(&(0..n).map(|i| { let a = 2.0 * PI * i as f64 / n as f64; [a.cos(), a.sin()] }).collect::<Vec<_>>()) }
pub fn random_curve(m: usize, g: &mut Rng) -> Vec<P> {
    let (asp, off) = (g.f().max(0.02), g.f()); let mut a: Vec<f64> = (0..m).map(|i| 2.0 * PI * (i as f64 + off + 0.7 * (g.f() - 0.5)) / m as f64).collect();
    a.sort_by(|x, y| x.partial_cmp(y).unwrap()); unit(&a.iter().map(|t| { let r = 1.0 + 0.3 * g.gauss().clamp(-2.0, 2.0); [r * t.cos(), asp * r * t.sin()] }).collect::<Vec<_>>())
}

// ---------- a convex shape as half planes n(phi).x <= c, by growing phi ----------
#[derive(Clone, Debug)]
pub struct Shape { pub phi: Vec<f64>, pub c: Vec<f64>, pub n: Vec<P> }
impl Shape {
    pub fn new(mut e: Vec<(f64, f64)>) -> Self {
        for x in e.iter_mut() { x.0 = x.0.rem_euclid(2.0 * PI); } e.sort_by(|a, b| a.partial_cmp(b).unwrap());
        Shape { n: e.iter().map(|x| [x.0.cos(), x.0.sin()]).collect(), phi: e.iter().map(|x| x.0).collect(), c: e.iter().map(|x| x.1).collect() }
    }
    /// From points; the origin moves to the mean of the hull's corners. Edges shorter than 1e-7 are dropped.
    pub fn of_points(p: &[P]) -> Self {
        let h: Vec<P> = hull(p).iter().map(|&i| p[i]).collect(); let mut v: Vec<P> = vec![];
        for q in h { if v.last().map_or(true, |&l| norm(sub(q, l)) > 1e-7) { v.push(q); } } if v.len() > 1 && norm(sub(v[0], v[v.len() - 1])) <= 1e-7 { v.pop(); }
        let n = v.len() as f64; let m = [v.iter().map(|q| q[0]).sum::<f64>() / n, v.iter().map(|q| q[1]).sum::<f64>() / n];
        Shape::new((0..v.len()).map(|i| { let (a, b) = (sub(v[i], m), sub(v[(i + 1) % v.len()], m)); let d = sub(b, a); let l = norm(d); let u = [d[1] / l, -d[0] / l]; (u[1].atan2(u[0]), dot(u, a)) }).collect())
    }
    /// Corners, each with the half plane whose edge starts there. Redundant half planes have none.
    pub fn corners(&self) -> Vec<(P, usize)> {
        let mut poly: Vec<(P, usize)> = [[-9.0, -9.0], [9.0, -9.0], [9.0, 9.0], [-9.0, 9.0]].iter().map(|&p| (p, usize::MAX)).collect();
        for j in 0..self.n.len() { let mut out = vec![]; let l = poly.len();
            for i in 0..l { let ((a, e), (b, _)) = (poly[i], poly[(i + 1) % l]); let (x, y) = (dot(self.n[j], a) - self.c[j], dot(self.n[j], b) - self.c[j]);
                if x <= 0.0 { out.push((a, e)); }
                if (x <= 0.0) != (y <= 0.0) { let t = x / (x - y); let q = [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]; out.push((q, if x <= 0.0 { j } else { e })); } }
            poly = out; }
        poly
    }
    pub fn points(&self) -> Vec<P> { self.corners().iter().map(|c| c.0).collect() }
    pub fn area(&self) -> f64 { area(&self.points()) }
    /// Slopes of the area in (phi, c) of each half plane.
    pub fn area_slopes(&self) -> Vec<P> {
        let v = self.corners(); let mut g = vec![[0.0; 2]; self.n.len()];
        for i in 0..v.len() { let (a, j) = v[i]; if j == usize::MAX { continue; } let b = v[(i + 1) % v.len()].0; let t = [-self.n[j][1], self.n[j][0]]; let (u, w) = (dot(t, a), dot(t, b));
            g[j][0] -= (w * w - u * u) / 2.0; g[j][1] += w - u; }
        g
    }
}

// ---------- the largest copy of a curve in a shape ----------
/// At one angle: scale, shift, the edges that hold it with their weights and the curve's corners on them, and the slope in the angle.
#[derive(Clone, Debug, Default)]
pub struct Fit { pub lam: f64, pub t: P, pub e: [usize; 3], pub mu: [f64; 3], pub v: [usize; 3], pub slope: f64, pub th: f64, pub flip: bool }
pub fn place(k: &[P], th: f64, flip: bool) -> Vec<P> { let (s, c) = th.sin_cos(); k.iter().map(|v| { let y = if flip { -v[1] } else { v[1] }; [c * v[0] - s * y, s * v[0] + c * y] }).collect() }
fn start(s: &Shape) -> [usize; 3] { let j = (1..s.phi.len()).find(|&j| s.phi[j] - s.phi[0] >= PI).unwrap_or(s.phi.len() - 1); [0, (j - 1).max(1), j.max(2)] }
fn supports(s: &Shape, w: &[P]) -> Vec<(f64, usize)> { s.n.iter().map(|&n| { let mut b = (f64::MIN, 0); for (i, &v) in w.iter().enumerate() { let d = dot(n, v); if d > b.0 { b = (d, i); } } b }).collect() }
/// Every positive relation between two or three normals bounds the scale; the least such bound is the scale. Slow, and used as the check and the fallback.
pub fn fit_direct(s: &Shape, a: &[(f64, usize)]) -> (f64, [usize; 3], [f64; 3]) {
    let m = s.n.len(); let mut best = (f64::MAX, [0, 1, 2], [0.0; 3]);
    for i in 0..m { for j in i + 1..m { for k in j + 1..m { let u = [cross(s.n[j], s.n[k]), cross(s.n[k], s.n[i]), cross(s.n[i], s.n[j])];
        if u.iter().any(|&x| x < -1e-13) { continue; } let u = u.map(|x| x.max(0.0)); let d = u[0] * a[i].0 + u[1] * a[j].0 + u[2] * a[k].0; if d <= 1e-15 { continue; }
        let l = (u[0] * s.c[i] + u[1] * s.c[j] + u[2] * s.c[k]) / d; if l < best.0 { best = (l, [i, j, k], u.map(|x| x / d)); } } } }
    best
}
pub fn fit_at(s: &Shape, k: &[P], th: f64, flip: bool, basis: &mut [usize; 3]) -> Fit {
    let w = place(k, th, flip); let a = supports(s, &w); let mut b = *basis; let mut done = None;
    for _ in 0..60 {
        let r = b.map(|j| [a[j].0, s.n[j][0], s.n[j][1]]); let co = |i: usize, j: usize| [r[i][1] * r[j][2] - r[i][2] * r[j][1], r[i][2] * r[j][0] - r[i][0] * r[j][2], r[i][0] * r[j][1] - r[i][1] * r[j][0]];
        let cf = [co(1, 2), co(2, 0), co(0, 1)]; let det: f64 = (0..3).map(|x| r[0][x] * cf[0][x]).sum(); if det.abs() < 1e-14 { break; }
        let x: [f64; 3] = std::array::from_fn(|q| (0..3).map(|i| cf[i][q] * s.c[b[i]]).sum::<f64>() / det); let mu: [f64; 3] = std::array::from_fn(|i| cf[i][0] / det);
        if mu.iter().any(|&m| m < -1e-9) { break; }
        let (mut q, mut worst) = (usize::MAX, 1e-13); for j in 0..s.n.len() { let v = x[0] * a[j].0 + s.n[j][0] * x[1] + s.n[j][1] * x[2] - s.c[j]; if v > worst { worst = v; q = j; } }
        if q == usize::MAX { done = Some((x, mu)); break; }
        let rq = [a[q].0, s.n[q][0], s.n[q][1]]; let (mut out, mut ratio) = (9, f64::MAX);
        for i in 0..3 { let wi = (0..3).map(|y| rq[y] * cf[i][y]).sum::<f64>() / det; if wi > 1e-12 { let z = mu[i].max(0.0) / wi; if z < ratio { ratio = z; out = i; } } }
        if out == 9 { break; } b[out] = q;
    }
    let (lam, t, mu) = match done { Some((x, mu)) => { *basis = b; (x[0], [x[1], x[2]], mu.map(|m| m.max(0.0))) }
        None => { let (l, e, mu) = fit_direct(s, &a); b = e; let (mut t, mut dm) = ([0.0; 2], 0.0); // shift from the best conditioned pair
            for (i, j) in [(0, 1), (1, 2), (0, 2)] { let d = cross(s.n[e[i]], s.n[e[j]]); if d.abs() > dm { dm = d.abs(); let (p, q) = (s.c[e[i]] - l * a[e[i]].0, s.c[e[j]] - l * a[e[j]].0); t = [(p * s.n[e[j]][1] - q * s.n[e[i]][1]) / d, (q * s.n[e[i]][0] - p * s.n[e[j]][0]) / d]; } }
            (l, t, mu) } };
    let v = b.map(|j| a[j].1); let slope = -lam * (0..3).map(|i| mu[i] * cross(w[v[i]], s.n[b[i]])).sum::<f64>();
    Fit { lam, t, e: b, mu, v, slope, th, flip }
}
/// A local best angle: one fit, or two that meet there, with weights that cancel the slope in the angle.
#[derive(Clone, Debug)]
pub struct Peak { pub lam: f64, pub parts: Vec<(f64, Fit)> }
/// Whether curves may be flipped: yes, unless NOFLIP is set.
pub fn flips() -> &'static [bool] { static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new(); if *F.get_or_init(|| std::env::var("NOFLIP").is_ok()) { &[false] } else { &[false, true] } }
/// Local best angles whose scale is within `window` of the best. For fixed contacts 1/scale is a sine wave in the angle, and 1/scale is the greatest
/// of these waves. So the waves through two angles bound it from below between them, and an interval is left only when that bound rules it out.
pub fn peaks(s: &Shape, k: &[P], grid: usize, window: f64) -> Vec<Peak> {
    let mut out: Vec<Peak> = vec![]; let step = 2.0 * PI / grid as f64; let mut best = 0.0f64; let mut todo: Vec<(Fit, Fit)> = vec![]; let mut b = start(s);
    for &flip in flips() { let row: Vec<Fit> = (0..=grid).map(|i| fit_at(s, k, step * i as f64, flip, &mut b)).collect();
        for w in row.windows(2) { best = best.max(w[0].lam); todo.push((w[0].clone(), w[1].clone())); } }
    while let Some((l, r)) = todo.pop() {
        let wave = |f: &Fit| (1.0 / f.lam, -f.slope / (f.lam * f.lam)); let ((g, dg), (h, dh)) = (wave(&l), wave(&r)); let d = r.th - l.th; let (sd, cd) = d.sin_cos();
        let (p, q) = (g - (h * cd - dh * sd), dg - (h * sd + dh * cd)); // left wave less right wave, as p cos + q sin of the distance from l
        let x = (-p / q).atan(); let x = if x < 0.0 { x + PI } else { x }; let inside = q != 0.0 && x > 0.0 && x < d;
        let low = if inside { (g * x.cos() + dg * x.sin()).min(g).min(h) } else { g.min(h) }; if low > 0.0 && 1.0 / low < best - window { continue; }
        if inside && d > 1e-10 { let m = fit_at(s, k, l.th + x, l.flip, &mut b); best = best.max(m.lam); let gm = 1.0 / m.lam;
            if gm - (g * x.cos() + dg * x.sin()) > 1e-13 { if x > 1e-11 && d - x > 1e-11 { todo.push((l, m.clone())); todo.push((m, r)); continue; } }
            else if !(gm <= g + 1e-15 && gm <= h + 1e-15) { continue; } // the waves meet on a slope: the best is at an end, seen from the next interval
            sides(s, k, m.th, m.flip, &mut b, &mut out); }
        else if l.slope <= 0.0 { sides(s, k, l.th, l.flip, &mut b, &mut out); } else if r.slope >= 0.0 { sides(s, k, r.th, r.flip, &mut b, &mut out); } }
    best = out.iter().fold(best, |m, p| m.max(p.lam)); out.retain(|p| p.lam >= best - window - 1e-9); out.sort_by(|a, b| b.lam.partial_cmp(&a.lam).unwrap()); out
}
/// Adds the peak at an angle, from the fits just beside it, if the scale falls away on both sides.
fn sides(s: &Shape, k: &[P], th: f64, flip: bool, b: &mut [usize; 3], out: &mut Vec<Peak>) {
    if out.iter().any(|p| p.parts[0].1.flip == flip && (p.parts[0].1.th - th).abs() < 1e-7) { return; }
    let (l, r) = (fit_at(s, k, th - 1e-9, flip, b), fit_at(s, k, th + 1e-9, flip, b)); if l.slope < -1e-6 || r.slope > 1e-6 { return; }
    let g = l.slope - r.slope; let w = if g > 1e-9 { (-r.slope / g).clamp(0.0, 1.0) } else { 0.5 }; let m = fit_at(s, k, th, flip, b).lam; out.push(Peak { lam: m, parts: vec![(w, l), (1.0 - w, r)] });
}
pub fn scale(s: &Shape, k: &[P], grid: usize) -> f64 { peaks(s, k, grid, 1e-9).first().map_or(f64::MAX, |p| p.lam) }

// ---------- lowering the greatest of several functions ----------
/// The step -rho * (weighted slopes), with weights that solve min over d of max(f_k + g_k.d) + |d|^2 / (2 rho). Also the drop it promises.
pub fn minmax_step(f: &[f64], g: &[Vec<f64>], rho: f64) -> (Vec<f64>, f64, Vec<f64>) {
    let n = f.len(); let top = f.iter().cloned().fold(f64::MIN, f64::max); let q: Vec<Vec<f64>> = (0..n).map(|i| (0..n).map(|j| rho * g[i].iter().zip(&g[j]).map(|(a, b)| a * b).sum::<f64>()).collect()).collect();
    let mut w = vec![0.0; n]; w[f.iter().position(|&x| x == top).unwrap()] = 1.0; let mut r: Vec<f64> = (0..n).map(|i| (0..n).map(|j| q[i][j] * w[j]).sum::<f64>() - f[i]).collect();
    for _ in 0..4000 { let (mut lo, mut hi) = (0, usize::MAX); for i in 0..n { if r[i] < r[lo] { lo = i; } if w[i] > 0.0 && (hi == usize::MAX || r[i] > r[hi]) { hi = i; } }
        if hi == usize::MAX || r[hi] - r[lo] < 1e-14 { break; } let cur = q[lo][lo] + q[hi][hi] - 2.0 * q[lo][hi]; let d = if cur > 1e-300 { ((r[hi] - r[lo]) / cur).min(w[hi]) } else { w[hi] };
        w[lo] += d; w[hi] -= d; if w[hi] < 1e-15 { w[hi] = 0.0; } for i in 0..n { r[i] += d * (q[i][lo] - q[i][hi]); } }
    let d: Vec<f64> = (0..g[0].len()).map(|x| -rho * (0..n).map(|i| w[i] * g[i][x]).sum::<f64>()).collect();
    let model = (0..n).map(|i| f[i] + g[i].iter().zip(&d).map(|(a, b)| a * b).sum::<f64>()).fold(f64::MIN, f64::max); (d, top - model, w)
}

// ---------- the curve that fits worst ----------
/// Scale times length, and its slopes in the curve's corners, for each near-best peak.
pub fn curve_slopes(s: &Shape, k: &[P], grid: usize, window: f64) -> (Vec<f64>, Vec<Vec<f64>>) {
    let l = length(k); let n = k.len(); let mut dl = vec![0.0; 2 * n];
    for i in 0..n { let j = (i + 1) % n; let d = sub(k[j], k[i]); let r = norm(d).max(1e-12); for x in 0..2 { dl[2 * i + x] -= d[x] / r; dl[2 * j + x] += d[x] / r; } }
    let ps = peaks(s, k, grid, window); let mut g = vec![];
    for p in &ps { let mut v: Vec<f64> = dl.iter().map(|x| x * p.lam).collect();
        for (w, f) in &p.parts { let (sn, cs) = f.th.sin_cos(); for i in 0..3 { let n = s.n[f.e[i]]; let y = -sn * n[0] + cs * n[1]; let back = [cs * n[0] + sn * n[1], if f.flip { -y } else { y }]; // the normal in the curve's own frame
            for x in 0..2 { v[2 * f.v[i] + x] -= l * w * f.lam * f.mu[i] * back[x]; } } }
        g.push(v); }
    (ps.iter().map(|p| p.lam * l).collect(), g)
}
/// Lowers the scale of a curve of length 1 by moving its corners.
pub fn worsen(s: &Shape, k: &[P], iters: usize, grid: usize) -> (f64, Vec<P>) {
    let mut k = unit(k); let mut rho = 0.02; let (mut f, mut g) = curve_slopes(s, &k, grid, 0.04); if f.is_empty() { return (f64::MAX, k); }
    for _ in 0..iters { let (d, drop, _) = minmax_step(&f, &g, rho); if drop < 1e-11 || rho < 1e-12 { break; }
        let c = unit(&k.iter().enumerate().map(|(i, v)| [v[0] + d[2 * i], v[1] + d[2 * i + 1]]).collect::<Vec<_>>()); let (nf, ng) = curve_slopes(s, &c, grid, 0.04);
        if !nf.is_empty() && nf[0].is_finite() && f[0] - nf[0] > 0.1 * drop { if f[0] - nf[0] > 0.6 * drop { rho *= 2.5; } k = c; f = nf; g = ng; } else { rho *= 0.35; } }
    (f[0], k)
}
/// Corners that do nothing are removed.
pub fn tidy(k: &[P]) -> Vec<P> { let h: Vec<P> = hull(k).iter().map(|&i| k[i]).collect(); let mut v = h.clone(); let mut i = 0;
    while v.len() > 2 && i < v.len() { let n = v.len(); let (a, b, c) = (v[(i + n - 1) % n], v[i], v[(i + 1) % n]); if norm(sub(b, a)) + norm(sub(c, b)) - norm(sub(c, a)) < 1e-9 { v.remove(i); i = 0; } else { i += 1; } } unit(&v) }
/// The worst curves found from given and random starts, worst first, without near-equal scales of like length.
pub fn escape(s: &Shape, warm: &[Vec<P>], fresh: usize, iters: usize, grid: usize, threads: usize, seed: u64) -> Vec<(f64, Vec<P>)> {
    let next = std::sync::atomic::AtomicUsize::new(0); let all = std::sync::Mutex::new(vec![]); let total = warm.len() + fresh;
    std::thread::scope(|sc| for _ in 0..threads { sc.spawn(|| loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i >= total { break; }
        let mut g = Rng(seed.wrapping_mul(7919).wrapping_add(i as u64 * 104729)); let k = if i < warm.len() { warm[i].clone() } else { random_curve(3 + (g.next() % 8) as usize, &mut g) };
        let (l, k) = worsen(s, &k, iters, grid); all.lock().unwrap().push((l, tidy(&k))); }); });
    let mut v = all.into_inner().unwrap(); v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap()); v
}

// ---------- the least hull of given curves ----------
/// Three numbers for each curve after the first: shift and a quarter of the angle.
pub struct Set { pub k: Vec<Vec<P>> }
const TURN: f64 = 4.0;
impl Set {
    pub fn dim(&self) -> usize { 3 * (self.k.len() - 1) }
    pub fn points(&self, x: &[f64], flips: u64) -> Vec<(P, usize, P)> { let mut o = vec![]; for (b, k) in self.k.iter().enumerate() { let y = if b == 0 { [0.0; 3] } else { [x[3 * b - 3], x[3 * b - 2], x[3 * b - 1]] };
        for v in place(k, TURN * y[2], flips >> b & 1 == 1) { o.push(([v[0] + y[0], v[1] + y[1]], b, v)); } } o }
    pub fn eval(&self, x: &[f64], flips: u64, g: &mut [f64]) -> f64 { let q = self.points(x, flips); let p: Vec<P> = q.iter().map(|a| a.0).collect(); let h = hull(&p); g.iter_mut().for_each(|v| *v = 0.0); let n = h.len(); let mut s = 0.0;
        for i in 0..n { let (a, c, b) = (p[h[(i + n - 1) % n]], p[h[i]], p[h[(i + 1) % n]]); s += cross(c, b); let body = q[h[i]].1; if body == 0 { continue; } let d = [(b[1] - a[1]) / 2.0, (a[0] - b[0]) / 2.0]; let v = q[h[i]].2; let j = 3 * body - 3;
            g[j] += d[0]; g[j + 1] += d[1]; g[j + 2] += TURN * cross(v, d); }
        s / 2.0 }
    /// Quasi-Newton descent with a weak Wolfe line search, which also works at the kinks where minima lie.
    pub fn descend(&self, x: &mut Vec<f64>, flips: u64, rounds: usize) -> f64 { let n = self.dim(); let mut g = vec![0.0; n]; let mut f = self.eval(x, flips, &mut g);
        for _ in 0..rounds { let f0 = f; let mut h = vec![0.0; n * n]; for i in 0..n { h[i * n + i] = 0.05; } let mut first = true;
            for _ in 0..60 * n.min(20) { let d: Vec<f64> = (0..n).map(|i| -(0..n).map(|j| h[i * n + j] * g[j]).sum::<f64>()).collect(); let sl: f64 = d.iter().zip(&g).map(|(a, b)| a * b).sum(); if !(sl < -1e-18) { break; }
                let (mut lo, mut hi, mut t) = (0.0, f64::MAX, 1.0); let mut y = x.clone(); let mut ng = vec![0.0; n]; let mut ok = false; let mut nf = f;
                for _ in 0..40 { for i in 0..n { y[i] = x[i] + t * d[i]; } nf = self.eval(&y, flips, &mut ng); let ns: f64 = d.iter().zip(&ng).map(|(a, b)| a * b).sum();
                    if !(nf <= f + 1e-4 * t * sl) { hi = t; } else if ns < 0.9 * sl { lo = t; } else { ok = true; break; } t = if hi < f64::MAX { (lo + hi) / 2.0 } else { 2.0 * lo }; }
                if !ok { if nf < f { *x = y; f = nf; g = ng; } break; }
                let s: Vec<f64> = (0..n).map(|i| y[i] - x[i]).collect(); let u: Vec<f64> = (0..n).map(|i| ng[i] - g[i]).collect(); let su: f64 = s.iter().zip(&u).map(|(a, b)| a * b).sum();
                if su > 1e-300 { if first { let uu: f64 = u.iter().map(|a| a * a).sum(); for i in 0..n { h[i * n + i] = su / uu; } first = false; }
                    let hu: Vec<f64> = (0..n).map(|i| (0..n).map(|j| h[i * n + j] * u[j]).sum()).collect(); let uhu: f64 = u.iter().zip(&hu).map(|(a, b)| a * b).sum();
                    for i in 0..n { for j in 0..n { h[i * n + j] += (1.0 + uhu / su) * s[i] * s[j] / su - (hu[i] * s[j] + s[i] * hu[j]) / su; } } }
                *x = y; f = nf; g = ng; }
            if f0 - f < 1e-12 { break; } }
        f }
    /// Least hulls from given starts (each also shaken) and random ones, least first.
    pub fn least(&self, warm: &[(Vec<f64>, u64)], fresh: usize, threads: usize, seed: u64) -> Vec<(f64, Vec<f64>, u64)> {
        let next = std::sync::atomic::AtomicUsize::new(0); let all = std::sync::Mutex::new(vec![]); let shaken = if warm.is_empty() { 0 } else { fresh / 2 };
        std::thread::scope(|sc| for _ in 0..threads { sc.spawn(|| loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if i >= warm.len() + fresh { break; }
            let mut g = Rng(seed.wrapping_mul(6007).wrapping_add(i as u64 * 15485863)); let (mut x, fl) = if i < warm.len() { warm[i].clone() } else if i < warm.len() + shaken { let (mut x, mut fl) = warm[i % warm.len()].clone();
                    let size = 0.1 * g.f() * g.f(); for v in x.iter_mut() { *v += size * g.gauss(); } if g.f() < 0.5 { let b = 1 + g.next() as usize % (self.k.len() - 1); for j in 0..2 { x[3 * b - 3 + j] = 0.1 * (g.f() - 0.5); } x[3 * b - 1] = 2.0 * PI * g.f() / TURN; fl ^= (g.next() & 1) << b; } (x, fl) }
                else { ((0..self.dim()).map(|i| if i % 3 == 2 { 2.0 * PI * g.f() / TURN } else { 0.16 * (g.f() - 0.5) }).collect(), g.next()) };
            let f = self.descend(&mut x, fl, 3); all.lock().unwrap().push((f, x, fl)); }); });
        let mut v = all.into_inner().unwrap(); v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap()); v }
    pub fn hull_points(&self, x: &[f64], flips: u64) -> Vec<P> { let p: Vec<P> = self.points(x, flips).iter().map(|a| a.0).collect(); hull(&p).iter().map(|&i| p[i]).collect() }
    /// Curves with a corner within 1e-6 of the hull's edge.
    pub fn touching(&self, x: &[f64], flips: u64) -> Vec<usize> { let h = self.hull_points(x, flips); let mut t = vec![];
        for (p, b, _) in self.points(x, flips) { if t.last() != Some(&b) && (0..h.len()).any(|i| { let (a, c) = (h[i], h[(i + 1) % h.len()]); cross(sub(c, a), sub(p, a)) / norm(sub(c, a)) < 1e-6 }) { t.push(b); } } t }
}

// ---------- shapes ----------
/// Area over scale squared for each curve at its best angle, and its slopes in (phi, c).
pub fn shape_slopes(s: &Shape, ks: &[Vec<P>], grid: usize) -> (Vec<f64>, Vec<Vec<f64>>) {
    let a = s.area(); let da = s.area_slopes(); let (mut f, mut g) = (vec![], vec![]);
    for k in ks { let ps = peaks(s, k, grid, 1e-9); let Some(p) = ps.first() else { continue }; let l = p.lam; let mut v: Vec<f64> = da.iter().flat_map(|d| [d[0] / (l * l), d[1] / (l * l)]).collect(); let z = -2.0 * a / (l * l * l);
        for (w, q) in &p.parts { let pts = place(k, q.th, q.flip); for i in 0..3 { let e = q.e[i]; let n = s.n[e]; let c = pts[q.v[i]]; let c = [l * c[0] + q.t[0], l * c[1] + q.t[1]]; let u = -n[1] * c[0] + n[0] * c[1]; v[2 * e] -= z * w * q.mu[i] * u; v[2 * e + 1] += z * w * q.mu[i]; } }
        f.push(a / (l * l)); g.push(v); }
    (f, g)
}
/// Lowers the greatest of |S|/scale^2 over a list of curves. Shapes stay polygons with the same number of half planes.
pub fn improve(s: &Shape, ks: &[Vec<P>], iters: usize, grid: usize, rho0: f64) -> (f64, Shape) {
    let top = |f: &[f64]| f.iter().cloned().fold(f64::MIN, f64::max); let mut s = s.clone(); let mut rho = rho0; let (mut f, mut g) = shape_slopes(&s, ks, grid);
    for _ in 0..iters { let (d, drop, _) = minmax_step(&f, &g, rho); if drop < 1e-12 || rho < 1e-13 { break; }
        let c = Shape { phi: s.phi.iter().enumerate().map(|(j, p)| p + d[2 * j]).collect(), c: s.c.iter().enumerate().map(|(j, p)| p + d[2 * j + 1]).collect(), n: vec![] }; let c = Shape::new(c.phi.iter().cloned().zip(c.c.iter().cloned()).collect());
        if c.c.iter().any(|&x| x <= 0.0) || c.corners().iter().any(|q| q.1 == usize::MAX) || c.corners().len() < 3 { rho *= 0.3; continue; }
        let (nf, ng) = shape_slopes(&c, ks, grid); if top(&f) - top(&nf) > 0.1 * drop { if top(&f) - top(&nf) > 0.6 * drop { rho *= 2.5; } s = c; f = nf; g = ng; } else { rho *= 0.35; } }
    (top(&f), s)
}
