"""cover_long.py part1 s0 v0 out: adds part 2. Needs numpy and scipy, six processes. Not trusted. Used with 52 21."""
import sys,math,numpy as np
import cover as V
from scipy.optimize import linprog
from multiprocessing import Pool
L0=open(sys.argv[1]).read().strip().split('\n'); s0,v0=float(sys.argv[2]),float(sys.argv[3]); _,_,_,p,co,si,t,area,_=V.setup(L0[0].split()); G=np.radians(np.arange(0,180,1.0)); goal=1.0002
def lp(R): r=linprog(np.full(len(G),4.),A_ub=-np.array([sum(np.abs(np.cos(G)*v[0]+np.sin(G)*v[1]) for v in vs) for vs,_,_ in R]),b_ub=[-y for _,y,_ in R],method='highs'); w=-r.ineqlin.marginals; return [max(0,round(x/w.max()*1000)) for x in w],r.fun
def ranges(a):
    kind,at,end=a; end=math.ceil(end*100)/100; o=[]
    while at<end:
        best=(at,None)
        for off in(0,.3,.7,1.2,2,3,4.5,6,8,10,13,16,20):
            w,_=lp(V.rows1(kind,math.radians(min(at+off,end)),p,t)); f=lambda h,cell:V.line(kind,at,h,w,p,t,cell)>goal
            if not f(at+.05,.05): continue
            l,h=at+.05,end
            if f(h,.1): best=(h,w); break
            for _ in range(9): m=(l+h)/2; l,h=(m,h) if f(m,.1) else (l,m)
            l=math.floor(l*100)/100
            if l>best[0]: best=(l,w)
        if best[1] is None: return ["STUCK %s %g %.5f"%(kind,at,lp(V.rows1(kind,math.radians(at),p,t))[1])]
        o.append("%s %.2f %.2f %s"%(kind,at,best[0]," ".join(map(str,best[1])))); at=best[0]
    return o
def box(a):
    u,v,s,d=a
    if u+v+s+3*d<V.TH-1 or u>=v+d: return []
    w,g=lp(V.rowsX(*(math.radians(x+d/2) for x in(u,v,s)),p,t))
    if V.cube(u,v,s,d,w,p,t)>goal: return ["X %g %g %g %g %s"%(u,v,s,d," ".join(map(str,w)))]
    if d<=.5: return ["STUCK X %s %.4f"%(a,g)]
    h=d/2; return [y for i in(0,1) for j in(0,1) for k in(0,1) for y in box((u+i*h,v+j*h,s+k*h,h))]
if __name__=="__main__":
    with Pool(6) as pool:
        A=pool.map_async(ranges,[('H',s0,2*V.TOP),('V',v0,V.TOP)]); D=4.; B=pool.map(box,[(i*D,j*D,k*D,D) for i in range(math.ceil(v0/D)) for j in range(i,math.ceil(v0/D)) for k in range(math.ceil(s0/D))],chunksize=1); o=[y for x in A.get()+B for y in x]
    bad=[y for y in o if y[:5]=='STUCK']; print("area %.6f"%area,"lines",len(o),"stuck",len(bad),bad[:4]); 
    if not bad: open(sys.argv[4],'w').write("\n".join(L0+["E %g %g"%(s0,v0)]+o)+"\n")
