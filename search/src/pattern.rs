//! A proof that a polygon S is a cover, with no curve in it.
//!
//! At one angle a curve K has no copy in S exactly when some positive relation sum mu_j n_j = 0 between two or three of S's normals has
//! sum mu_j h_K(n_j) > sum mu_j c_j =: C. Take such a failure at each of some angles, with weights w_i >= 0. The turned normals with lengths w_i mu_j
//! are the edges of a convex polygon P, and the sum of the left sides is 2V(K, P), which is at most (circumradius of P) * (length of K). So every K
//! that fails in this pattern has length at least sum w_i C_i / R(P). A tree that branches on which relation fails covers every K.
use crate::*;
#[derive(Clone, Debug)] pub struct Rel { pub e: Vec<usize>, pub mu: Vec<f64>, pub c: f64 }
#[derive(Clone, Debug)] pub struct Fail { pub th: f64, pub flip: bool, pub rel: usize }
/// Minimal positive relations between the normals, with weights that add to 1.
pub fn relations(s: &Shape) -> Vec<Rel> { let m = s.n.len(); let mut o = vec![]; let mut add = |e: Vec<usize>, u: Vec<f64>| { let t: f64 = u.iter().sum(); let mu: Vec<f64> = u.iter().map(|x| x / t).collect(); let c = e.iter().zip(&mu).map(|(&j, x)| x * s.c[j]).sum(); o.push(Rel { e, mu, c }); };
    for i in 0..m { for j in i + 1..m { if cross(s.n[i], s.n[j]).abs() < 1e-12 && dot(s.n[i], s.n[j]) < 0.0 { add(vec![i, j], vec![1.0, 1.0]); }
        for k in j + 1..m { let u = vec![cross(s.n[j], s.n[k]), cross(s.n[k], s.n[i]), cross(s.n[i], s.n[j])]; if u.iter().all(|&x| x > 1e-12) { add(vec![i, j, k], u); } } } } o }
/// The best weights for a pattern, or the first found that force the length `enough`: the least length it forces, the weights, and a curve of about that length which fails in this pattern.
pub fn least_length(s: &Shape, rels: &[Rel], pat: &[Fail], enough: f64) -> (f64, Vec<f64>, Vec<P>) {
    let n = pat.len(); let d = n + 2; let mut at: Vec<(f64, usize, P)> = vec![]; // edges of P: direction of the normal, owner, edge for weight 1
    for (i, f) in pat.iter().enumerate() { let r = &rels[f.rel]; for (&j, &m) in r.e.iter().zip(&r.mu) { let a = s.phi[j] - f.th; let a = (if f.flip { -a } else { a }).rem_euclid(2.0 * PI); at.push((a, i, [-m * a.sin(), m * a.cos()])); } }
    at.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap()); let q = at.len(); let mut rows = vec![0.0; 2 * q * d]; let mut run = vec![[0.0; 2]; n]; // corner i of P less its centre, as a linear map of (w, z)
    for i in 0..q { let (_, o, e) = at[i]; run[o] = [run[o][0] + e[0], run[o][1] + e[1]]; for j in 0..n { rows[2 * i * d + j] = run[j][0]; rows[(2 * i + 1) * d + j] = run[j][1]; } rows[2 * i * d + n] = -1.0; rows[(2 * i + 1) * d + n + 1] = -1.0; }
    let corner = |y: &[f64], i: usize| -> P { let f = |r: usize| (0..d).map(|j| rows[r * d + j] * y[j]).sum::<f64>(); [f(2 * i), f(2 * i + 1)] };
    let gain = |y: &[f64]| (0..n).map(|i| y[i] * rels[pat[i].rel].c).sum::<f64>();
    let phi = |y: &[f64], tau: f64| -> f64 { if y[..n].iter().any(|&w| w <= 0.0) { return f64::MIN; } let mut v = gain(y) / tau + y[..n].iter().map(|w| w.ln()).sum::<f64>(); for i in 0..q { let c = corner(y, i); let g = 1.0 - dot(c, c); if g <= 0.0 { return f64::MIN; } v += g.ln(); } v };
    let mut y = vec![0.4 / n as f64; d]; y[n] = 0.0; y[n + 1] = 0.0; let mut tau = 0.1;
    loop { for _ in 0..60 { let mut g = vec![0.0; d]; let mut h = vec![0.0; d * d]; for i in 0..n { g[i] = rels[pat[i].rel].c / tau + 1.0 / y[i]; h[i * d + i] = 1.0 / (y[i] * y[i]); }
            for i in 0..q { let c = corner(&y, i); let k = 1.0 / (1.0 - dot(c, c)); let (a, b) = (&rows[2 * i * d..(2 * i + 1) * d], &rows[(2 * i + 1) * d..(2 * i + 2) * d]); let u: Vec<f64> = (0..d).map(|j| c[0] * a[j] + c[1] * b[j]).collect();
                for j in 0..d { g[j] -= 2.0 * k * u[j]; for l in 0..=j { h[j * d + l] += 2.0 * k * (a[j] * a[l] + b[j] * b[l]) + 4.0 * k * k * u[j] * u[l]; } } }
            let mut l = h; for j in 0..d { for k in 0..=j { let mut v = l[j * d + k]; for m in 0..k { v -= l[j * d + m] * l[k * d + m]; } l[j * d + k] = if j == k { v.max(1e-300).sqrt() } else { v / l[k * d + k] }; } } // Cholesky
            let mut x = g.clone(); for j in 0..d { for k in 0..j { x[j] -= l[j * d + k] * x[k]; } x[j] /= l[j * d + j]; } for j in (0..d).rev() { for k in j + 1..d { x[j] -= l[k * d + j] * x[k]; } x[j] /= l[j * d + j]; }
            let dec: f64 = x.iter().zip(&g).map(|(a, b)| a * b).sum(); if dec < 1e-9 { break; } let f0 = phi(&y, tau); let mut t = 1.0; let mut ok = false;
            for _ in 0..40 { let c: Vec<f64> = y.iter().zip(&x).map(|(a, b)| a + t * b).collect(); if phi(&c, tau) > f0 + 0.1 * t * dec { y = c; ok = true; break; } t *= 0.5; } if !ok { break; } }
        if tau * (2 * q + n) as f64 <= 2e-5 { break; }
        let r = (0..q).map(|i| norm(corner(&y, i))).fold(0.0, f64::max); if gain(&y) / r >= enough { break; } tau *= 0.12; }
    let mut r = 0.0f64; let mut ed: Vec<(f64, f64)> = vec![]; for i in 0..q { let c = corner(&y, i); r = r.max(norm(c)); let k = 2.0 * tau / (1.0 - dot(c, c)); ed.push((c[1].atan2(c[0]), k * norm(c))); }
    ed.sort_by(|a, b| a.partial_cmp(b).unwrap()); let mut p = [0.0; 2]; let k: Vec<P> = ed.iter().map(|&(a, l)| { p = [p[0] - l * a.sin(), p[1] + l * a.cos()]; p }).collect(); (gain(&y) / r, y[..n].to_vec(), k)
}
pub enum End { Closed { leaves: usize, nodes: usize, depth: usize, least: f64 }, Escape(f64, f64, Vec<P>), Out(usize, usize) }
/// Tries to show that every closed curve with no copy in S is longer than `goal`.
pub fn prove(s: &Shape, goal: f64, secs: f64, threads: usize, keep: Option<&std::sync::Mutex<Vec<(Vec<Fail>, Vec<f64>)>>>) -> End {
    let rels = relations(s); let t0 = std::time::Instant::now(); type Node = (Vec<Fail>, f64, Vec<P>);
    let solve = |pat: Vec<Fail>| -> (Node, Vec<f64>) { let (v, w, k) = least_length(s, &rels, &pat, goal); ((pat, v, k), w) };
    let first: Vec<Node> = (0..rels.len()).map(|r| solve(vec![Fail { th: 0.0, flip: false, rel: r }]).0).collect(); // a turn or flip of the curve brings its first failure to angle 0
    let st = std::sync::Mutex::new((first, 0usize, (0usize, 0usize, 0usize, f64::MAX), None)); // open, busy, counts, escape
    std::thread::scope(|sc| for _ in 0..threads { sc.spawn(|| loop {
        let (pat, v, k) = { let mut g = st.lock().unwrap(); if g.3.is_some() || t0.elapsed().as_secs_f64() > secs { break; } match g.0.pop() { Some(p) => { g.1 += 1; p } None if g.1 == 0 => break, None => { drop(g); std::thread::sleep(std::time::Duration::from_micros(200)); continue; } } };
        let (mut open, mut done, mut esc) = (vec![], vec![], None);
        if v >= goal { done.push((pat.clone(), v, vec![])); } // only a first node can come here closed
        else { let u = unit(&tidy(&k)); let len = length(&k); let ps = peaks(s, &u, 60, 0.12); // the curve fits at this length when its best scale at length 1 is at least that
            if ps[0].lam < len && len < goal { esc = Some((ps[0].lam, len, u)); }
            else { let mut score = f64::MAX; for p in ps.iter().filter(|p| p.lam >= len).take(TRY) { let f = &p.parts[0].1; let (mut o, mut d, mut sc) = (vec![], vec![], 0.0);
                    for r in 0..rels.len() { let mut q = pat.clone(); q.push(Fail { th: f.th, flip: f.flip, rel: r }); let (n, w) = solve(q); if n.1 >= goal { d.push((n.0, n.1, w)); } else { sc += ((goal - n.1) * 60.0).exp(); o.push(n); } if sc >= score { break; } }
                    if sc < score { score = sc; open = o; done = d; if score == 0.0 { break; } } } } }
        let mut g = st.lock().unwrap(); g.1 -= 1; g.2.1 += 1; for d in &done { g.2.0 += 1; g.2.2 = g.2.2.max(d.0.len()); g.2.3 = g.2.3.min(d.1); } open.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap()); g.0.extend(open); if esc.is_some() { g.3 = esc; } drop(g);
        if let Some(m) = keep { m.lock().unwrap().extend(done.into_iter().map(|d| (d.0, d.2))); } }); });
    let g = st.into_inner().unwrap(); if let Some((l, z, k)) = g.3 { return End::Escape(l, z, k); } if !g.0.is_empty() || g.1 > 0 { return End::Out(g.2.0, g.0.len()); } End::Closed { leaves: g.2.0, nodes: g.2.1, depth: g.2.2, least: g.2.3 }
}
/// Angles tried at each branch.
const TRY: usize = 6;
