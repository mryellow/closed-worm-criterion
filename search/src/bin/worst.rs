//! worst <degrees> <starts> <seed> <threads>: the curve that fits worst, made central, with its corners. The cut touches the circle.
use cover::*; use std::f64::consts::PI;
fn main(){ let a:Vec<f64>=std::env::args().skip(1).map(|x|x.parse().unwrap()).collect(); let f=a[0].to_radians(); let r=0.5/PI; let (x,y)=(1.0/PI,(0.25-1.0/PI/PI).sqrt());
 let d=x*f.cos()+y*f.sin()-r*(1.0+f.cos()+f.sin()); let (s,t)=(d/f.cos(),d/f.sin()); let sh=Shape::of_points(&[[0.0,0.0],[x,0.0],[x,y-t],[x-s,y],[0.0,y]]);
 println!("angle {} legs {:.6} {:.6} area {:.6}",a[0],s,t,sh.area());
 let next=std::sync::atomic::AtomicUsize::new(0); let all=std::sync::Mutex::new(vec![]);
 std::thread::scope(|q| for _ in 0..a[3] as usize { q.spawn(||loop{ let i=next.fetch_add(1,std::sync::atomic::Ordering::Relaxed); if i>=a[1] as usize {break;} let mut g=Rng(a[2] as u64*1000003+i as u64*7919);
  let m=4+2*(g.next()%16) as usize; let c=if i%2==0 { random_curve(m,&mut g) } else { let (e,k,p)=(0.15*g.f(),2+g.next()%7,6.3*g.f()); let st=g.f()*0.7; unit(&(0..m).map(|j|{let t=2.0*PI*(j as f64+0.5)/m as f64; let r=1.0+e*(k as f64*t+p).cos(); [r*t.cos(),r*t.sin()*(1.0-st)]}).collect::<Vec<_>>()) };
  let c=unit(&tidy(&c)); let (l,w)=worsen(&sh,&c,80,60); let l=l.min(scale(&sh,&w,360));
  let h:Vec<P>=w.iter().flat_map(|u|w.iter().map(move|v|[u[0]-v[0],u[1]-v[1]])).collect(); let z=unit(&tidy(&unit(&hull(&h).iter().map(|&i|h[i]).collect::<Vec<_>>()))); let (l2,z2)=worsen(&sh,&z,60,60); let l2=l2.min(scale(&sh,&z2,360));
  all.lock().unwrap().push(if l2<l {(l2,z2)} else {(l,w)}); }); });
 let mut v=all.into_inner().unwrap(); v.sort_by(|a,b|a.0.partial_cmp(&b.0).unwrap());
 println!("least: {}",v.iter().take(12).map(|x|format!("{:.6}/{}",x.0,x.1.len())).collect::<Vec<_>>().join(" "));
 for (l,w) in v.iter().take(3) { let w:Vec<P>=hull(w).iter().map(|&i|w[i]).collect(); println!("scale {l:.7}"); let n=w.len(); for i in 0..n { let e=sub(w[(i+1)%n],w[i]); println!("   edge dir {:8.3} length {:.5}   corner {:.5} {:.5}",e[1].atan2(e[0]).to_degrees().rem_euclid(360.0),norm(e),w[i][0],w[i][1]); } } }
