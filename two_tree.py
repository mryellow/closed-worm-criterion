"""two_tree.py n kt kp w2 ex d2 seconds processes out.gz: makes the file for two.py. Needs numpy and scipy. Not trusted. Used with 72 34 20 .3680 .0020 0.025."""
import sys,math,time,numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from multiprocessing import Pool
n,kt,kp=map(int,sys.argv[1:4]); w2,ex,d2,sec=map(float,sys.argv[4:8]); procs=int(sys.argv[8]); NEG=1; F=16
w=math.pi/n; th,ph=kt*w,kp*w; w1=1/math.pi; c=w1/2; al,be=math.sin(th-ph)/math.sin(th),math.sin(ph)/math.sin(th)
t1=c*(1+al+be)+ex; d1=al*w1+be*w2-t1; t2=al*w1+be*w2-d2; a3=al*w1+be*w2-d1-d2; kk=math.sin(th)/math.sin(ph)/math.sin(th-ph)/2
area=w1*w2/math.sin(th)-d1*d1*kk-d2*d2*kk
HF=n*F; G=2*HF; g0=w/F; KT,KP=kt*F,kp*F; fine=np.arange(G); PL=np.arange(0,G,F); TOL=1e-5
def neg(r): return ([(a,-q) for a,q in r[0]],-r[1])
def kids_rows(x,s,root=False):
    W=([(x,1.),(x+HF,1.)],2*c); H=([(x+s*KT,1.),(x+s*KT+HF,1.)],w2); V=([(x+s*KP,1.),(x+s*KP+HF,1.)],a3)
    e=[(x+s*KP,1.),(x+HF,al),(x+s*KT+HF,be)]; f=[(x+s*KP+HF,1.),(x,al),(x+s*KT,be)]
    two=d2>0; pre=[neg(W),neg(H)]+([neg(V)] if two else [])
    K=[('W',[W]),('H',[H]+([neg(W)] if NEG else [])),]
    if two: K.append(('V',[V]+([neg(W),neg(H)] if NEG else [])))
    K.append(('D',[(e,t1),(f,t1)]+(pre if NEG else [])))
    if two: K+=[('X',[(e,t2)]+([neg((f,t1))]+pre if NEG else [])),('Y',[(f,t2)]+([neg((e,t1))]+pre if NEG else []))]
    if root: K=[(k,r+([] if NEG else [neg(W)])) for k,r in K[1:]]
    return K
def system(rows):
    Y=np.unique(np.r_[PL,[a%G for r,_ in rows for a,_ in r]]).astype(int); m=len(Y); at={int(y):i for i,y in enumerate(Y)}; u=np.roll(Y,1).astype(float); v=np.roll(Y,-1).astype(float); u[0]-=G; v[-1]+=G; i=np.arange(m)
    co=sp.csr_matrix((np.r_[np.sin((v-Y)*g0),np.sin((Y-u)*g0),-np.sin((v-u)*g0)],(np.r_[i,i,i],np.r_[(i-1)%m,(i+1)%m,i])),shape=(m,m))/math.sin(w)
    p=np.array([at[int(y)] for y in PL]); j=np.arange(n-1); lo=sp.csr_matrix((np.r_[np.ones(2*(n-1)),-np.ones(2*(n-1))],(np.r_[j,j,j,j],np.r_[p[1:n],p[n+1:],np.full(n-1,p[0]),np.full(n-1,p[n])])),shape=(n-1,m))
    R=np.zeros((len(rows),m)); r=np.zeros(len(rows))
    for q,(cf,rh) in enumerate(rows):
        for a,z in cf: R[q,at[a%G]]+=z
        r[q]=rh
    o=np.zeros(m); o[p]=1/(2*n)/c; return Y,sp.vstack([co,lo,sp.csr_matrix(R)]).tocsr(),np.r_[np.zeros(m+n-1),r],o
def lp(rows):                                            # rows may be broken at the price M, so there is always a solution, and weights
    Y,A,r,o=system(rows); m=len(Y); nr=len(rows); q=linprog(o,A_ub=-A,b_ub=-r,method='highs')
    if q.status!=0:
        B=sp.hstack([A,sp.csr_matrix(np.r_[np.zeros(A.shape[0]-nr),np.ones(nr)][:,None])]).tocsr()
        for M in(30.,300.,3000.,30000.):
            q=linprog(np.r_[o,M],A_ub=-B,b_ub=-r,method='highs')
            if q.status==0 and q.fun>1+TOL: break
        else: raise ValueError('no weights for an empty case')
    return q.fun,q.x,Y,-q.ineqlin.marginals
def line(Y,w): m=len(Y); w=w.copy(); w[:m]/=math.sin(math.pi/n); return "L "+" ".join("%d:%d"%(i,round(x*1e8)) for i,x in enumerate(w) if x>5e-9)
def up(Y,h):
    j=np.searchsorted(Y,fine,side='right')-1; a=Y[j]; k=(j+1)%len(Y); b=np.where(k==0,Y[0]+G,Y[k]); D=np.sin((b-a)*g0); return (h[j]*np.sin((b-fine)*g0)+h[k]*np.sin((fine-a)*g0))/D
def pick(h,Y):
    H=up(Y,h); Hh=np.roll(H,-HF); best=None
    g=[]
    for s in(1,-1):
        Wd=H+Hh-2*c; Hd=np.roll(H,-s*KT)+np.roll(Hh,-s*KT)-w2
        e=np.roll(H,-s*KP)+al*Hh+be*np.roll(Hh,-s*KT); f=np.roll(e,-HF)
        v=np.maximum(np.maximum(Wd,Hd),np.minimum(e,f)-t1)
        if d2>0: v=np.maximum(v,np.maximum(np.roll(H,-s*KP)+np.roll(Hh,-s*KP)-a3,np.maximum(e,f)-t2))
        g.append(v[:HF])
    g=np.array(g); gp=g[:,::F]; f_,x=np.unravel_index(np.argmin(gp),gp.shape)
    if gp[f_,x]>-3e-5: f_,x=np.unravel_index(np.argmin(g),g.shape); v=g[f_,x]
    else: v=gp[f_,x]; x=x*F
    if v>-1e-7: return None
    return int(x),(1,-1)[f_]
def run(a):
    rows,end=a; st=[rows]; out=[]
    while st:
        if time.time()>end: return None
        q=st.pop(); v,h,Y,w=lp(q)
        if v>1+TOL: out.append(line(Y,w)); continue
        k=pick(h,Y)
        if k is None: raise ValueError("a curve is left, %.6f"%v)
        out.append("B %d %d"%k); st+=[q+r for _,r in kids_rows(*k)][::-1]
    return out
def split(rows,d):
    v,h,Y,w=lp(rows)
    if d==0 or v>1+TOL: return [rows]
    k=pick(h,Y)
    if k is None: raise ValueError("a curve is left, %.6f"%v)
    return ["B %d %d"%k]+[y for _,r in kids_rows(*k) for y in split(rows+r,d-1)]
if __name__=="__main__":
    import gzip; t0=time.time(); A=kids_rows(0,1,True); B=kids_rows(0,-1,True); Q=[y for _,a in A for _,b in B for y in split(a+b,3)]; jobs=[x for x in Q if not isinstance(x,str)]
    with Pool(procs) as pool: r=pool.map(run,[(x,t0+sec) for x in jobs],chunksize=1)
    if None in r: print("area %.6f: not finished, %d of %d jobs open"%(area,r.count(None),len(r))); sys.exit(1)
    r=iter(r); o=["P %d %d %d %d %s %s %s"%(n,F,kt,kp,*sys.argv[4:7])]
    for x in Q: o+=[x] if isinstance(x,str) else next(r)
    f=gzip.GzipFile(sys.argv[9],'wb',9,mtime=0); f.write(("\n".join(o)+"\n").encode()); f.close(); print("area %.6f leaves %d %.0fs"%(area,sum(l[0]=='L' for l in o),time.time()-t0))
