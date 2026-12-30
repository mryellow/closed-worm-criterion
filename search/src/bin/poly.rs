//! poly <starts> <seed> x y x y ..: least scale found on a polygon, from the starts of slope.rs, thin rectangles and random curves
use cover::*; use std::f64::consts::PI;
fn main(){ let a:Vec<f64>=std::env::args().skip(1).map(|x|x.parse().unwrap()).collect(); let sh=Shape::of_points(&a[2..].chunks(2).map(|v|[v[0],v[1]]).collect::<Vec<_>>()); let n=a[0] as usize; let mut v=vec![];
 let mut r=(9.0,0.0); for i in 0..250 { let w=0.25*i as f64/250.0; let l=scale(&sh,&rect(w),720); if l<r.0 {r=(l,w);} }
 for i in 0..n { let mut g=Rng(a[1] as u64*1000003+i as u64*7919); let m=16+(g.next()%33) as usize; let (e,k,p)=(0.12*g.f()*g.f(),2+g.next()%7,6.3*g.f()); let st=g.f()*0.7;
  let c=match i%4 {0=>random_curve(m,&mut g),1=>{let w=0.02+0.12*g.f(); let q=rect(w); q.iter().map(|v|[v[0]+0.01*g.gauss(),v[1]+0.01*g.gauss()]).collect()},_=>(0..m).map(|j|{let t=2.0*PI*j as f64/m as f64; let r=1.0+e*(k as f64*t+p).cos(); [r*t.cos(),r*t.sin()*(1.0-if i%4==2 {0.0} else {st})]}).collect::<Vec<_>>()};
  let c=unit(&tidy(&c)); let (l,w)=worsen(&sh,&c,60,60); v.push((l.min(scale(&sh,&w,360)),w.len())); }
 v.sort_by(|a,b|a.partial_cmp(b).unwrap()); println!("area {:.6} least scale {:.6} ({} corners), 5th {:.6}; worst rectangle {:.6} (width {:.3}); segment {:.6}; circle {:.6}",sh.area(),v[0].0,v[0].1,v[4.min(n-1)].0,r.0,r.1,scale(&sh,&segment(),720),scale(&sh,&regular(720),60)); }
