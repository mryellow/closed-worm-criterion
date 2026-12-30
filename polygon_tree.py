"""polygon_tree.py n seconds processes kt kp w2 ex d2 kq out.gz: makes a file for polygon.py, for a parallelogram with one corner cut at kp steps and the opposite one at kq steps. CAND=3 tries three angles at each branch. Needs numpy and scipy. Not trusted."""
import sys,math,time,itertools,numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from multiprocessing import Pool
n=int(sys.argv[1]); sec=float(sys.argv[2]); procs=int(sys.argv[3]); kt,kp=map(int,sys.argv[4:6]); w2,ex,d2=map(float,sys.argv[6:9]); kq=int(sys.argv[9]); OUT=sys.argv[10]
CAND=int(__import__('os').environ.get('CAND','1')); F=16; w=math.pi/n; w1=1/math.pi; c=w1/2; HF=n*F; G=2*HF; g0=w/F; fine=np.arange(G); PL=np.arange(0,G,F); TOL=1e-5; th=kt*w
ab=lambda k:(math.sin(th-k*w)/math.sin(th),math.sin(k*w)/math.sin(th)); al,be=ab(kp); a2,b2=ab(kq); t1=c*(1+al+be)+ex; d1=al*w1+be*w2-t1
R12=lambda x:math.ceil(x*1e12)/1e12
E=sorted((k,R12(x)) for k,x in [(0,w1/2),(kp,(al*w1+be*w2)/2-d1),(kt,w2/2),(n,w1/2),(n+kq,(a2*w1+b2*w2)/2-d2),(n+kt,w2/2)]); K=[k for k,_ in E]; C=[x for _,x in E]; m0=len(E)
V=[]
for i in range(m0):
    j=(i+1)%m0; a,b=K[i]*w,K[j]*w; D=math.sin(b-a); V.append(((C[i]*math.sin(b)-C[j]*math.sin(a))/D,(C[j]*math.cos(a)-C[i]*math.cos(b))/D))
area=sum(V[i-1][0]*V[i][1]-V[i][0]*V[i-1][1] for i in range(m0))/2
REL=[]
for r in [x for q in(2,3) for x in itertools.combinations(range(m0),q)]:
    if len(r)==2:
        if K[r[1]]-K[r[0]]==n: REL.append((r,(1.,1.)))
    else:
        i,j,k=(K[x]*w for x in r); mu=[math.sin(k-j),math.sin(i-k),math.sin(j-i)]
        if min(mu)>1e-9: REL.append((r,tuple(x/max(mu) for x in mu)))
REL=[([(K[i]*F,u) for i,u in zip(r,mu)],sum(u*C[i] for i,u in zip(r,mu)),len(r)==2) for r,mu in REL]
SY=[q for q in REL if q[2]]; TR=[q for q in REL if not q[2]]
neg=lambda r:([(a,-q) for a,q in r[0]],-r[1])
row=lambda q,x,s:([(x+s*a,u) for a,u in q[0]],q[1])
def kids_rows(x,s,root=False):
    S=[row(q,x,s) for q in SY]; A=[row(q,x,s) for q in TR]; B=[row(q,x+HF,s) for q in TR]; o=[[S[i]]+[neg(y) for y in S[:i]] for i in range(len(S))]; base=[neg(y) for y in S]
    for i in range(len(A)):
        for j in range(len(B)): o.append([A[i],B[j]]+[neg(y) for y in A[:i]+B[:j]]+base)
    return o[1:] if root else o                       # SY[0] is the strip 1/pi
def system(rows):
    Y=np.unique(np.r_[PL,[a%G for r,_ in rows for a,_ in r]]).astype(int); m=len(Y); at={int(y):i for i,y in enumerate(Y)}; u=np.roll(Y,1).astype(float); v=np.roll(Y,-1).astype(float); u[0]-=G; v[-1]+=G; i=np.arange(m)
    co=sp.csr_matrix((np.r_[np.sin((v-Y)*g0),np.sin((Y-u)*g0),-np.sin((v-u)*g0)],(np.r_[i,i,i],np.r_[(i-1)%m,(i+1)%m,i])),shape=(m,m))/math.sin(w)
    p=np.array([at[int(y)] for y in PL]); j=np.arange(n-1); lo=sp.csr_matrix((np.r_[np.ones(2*(n-1)),-np.ones(2*(n-1))],(np.r_[j,j,j,j],np.r_[p[1:n],p[n+1:],np.full(n-1,p[0]),np.full(n-1,p[n])])),shape=(n-1,m))
    R=np.zeros((len(rows),m)); r=np.zeros(len(rows))
    for q,(cf,rh) in enumerate(rows):
        for a,z in cf: R[q,at[a%G]]+=z
        r[q]=rh
    o=np.zeros(m); o[p]=1/(2*n)/c; return Y,sp.vstack([co,lo,sp.csr_matrix(R)]).tocsr(),np.r_[np.zeros(m+n-1),r],o
def line(Y,w): m=len(Y); w=w.copy(); w[:m]/=math.sin(math.pi/n); return "L "+" ".join("%d:%d"%(i,round(x*1e8)) for i,x in enumerate(w) if x>5e-9)
def lp(rows):                                            # rows may be broken at the price M, so that an empty case has weights too. h is then the line for the file
    Y,A,r,o=system(rows); q=linprog(o,A_ub=-A,b_ub=-r,method='highs')
    if q.status!=0:
        nr=len(rows); B=sp.hstack([A,sp.csr_matrix(np.r_[np.zeros(A.shape[0]-nr),np.ones(nr)][:,None])]).tocsr()
        for M in(30.,300.,3000.,3e4):
            q=linprog(np.r_[o,M],A_ub=-B,b_ub=-r,method='highs')
            if q.status==0 and (q.fun>1+TOL or q.x[-1]<1e-9): break
        else: raise ValueError('no weights')
    return (q.fun,line(Y,-q.ineqlin.marginals),Y) if q.fun>1+TOL else (q.fun,q.x[:len(Y)],Y)
def up(Y,h):
    j=np.searchsorted(Y,fine,side='right')-1; a=Y[j]; k=(j+1)%len(Y); b=np.where(k==0,Y[0]+G,Y[k]); D=np.sin((b-a)*g0); return (h[j]*np.sin((b-fine)*g0)+h[k]*np.sin((fine-a)*g0))/D
def pick(h,Y):
    H=up(Y,h); g=[]
    for s in(1,-1):
        val=lambda Q:np.max([sum(u*np.roll(H,-s*a) for a,u in q[0])-q[1] for q in Q],0); S=val(SY); T=val(TR); g.append(np.maximum(S,np.minimum(T,np.roll(T,-HF)))[:HF])
    g=np.array(g); gp=g[:,::F]; f,x=np.unravel_index(np.argmin(gp),gp.shape)
    if gp[f,x]>-3e-5: f,x=np.unravel_index(np.argmin(g),g.shape); v=g[f,x]
    else: v=gp[f,x]; x*=F
    if v>-1e-7: return None
    o=[(int(x),(1,-1)[f])]; q=gp.copy() if gp.min()<=-3e-5 else None
    while q is not None and len(o)<CAND:
        i,j=o[-1][1]<0,o[-1][0]//F; D=np.abs((np.arange(n)-j+n//2)%n-n//2); q[int(i)][D<max(2,n//24)]=9; f,x=np.unravel_index(np.argmin(q),q.shape)
        if q[f,x]>gp.min()*.25: break
        o.append((int(x)*F,(1,-1)[f]))
    return o
def best(q,o):                                          # the candidate that leaves least open, with its children solved
    B=None
    for x,s in o:
        k=[(q+r,)+lp(q+r) for r in kids_rows(x,s)]; op=[z for z in k if z[1]<=1+TOL]; sc=sum(math.exp(-60*(z[1]-.9)) for z in op)
        if B is None or sc<B[0]: B=(sc,k,"B %d %d"%(x,s))
        if not op: break
    return B[1:]
def run(a):
    rows,end=a; st=[(rows,)+lp(rows)]; out=[]
    while st:
        if time.time()>end: return None
        q,v,h,Y=st.pop()
        if v>1+TOL: out.append(h); continue
        k=pick(h,Y)
        if k is None: raise ValueError("a curve is left, %.6f"%v)
        k,b=best(q,k); out.append(b); st+=k[::-1]
    return "\n".join(out)
def expand(q):
    if isinstance(q,str): return [q]
    v,h,Y=lp(q)
    if v>1+TOL: return [h]
    k=pick(h,Y)
    if k is None: raise ValueError("a curve is left, %.6f"%v)
    return ["B %d %d"%k[0]]+[q+r for r in kids_rows(*k[0])]
if __name__=="__main__":
    import gzip; t0=time.time(); Q=[a+b for a in kids_rows(0,1,True) for b in kids_rows(0,-1,True)]
    with Pool(procs) as pool:
        for _ in range(3): Q=[y for r in pool.map(expand,Q,chunksize=4) for y in r]
        jobs=[x for x in Q if not isinstance(x,str)]; R=pool.map(run,[(x,t0+sec) for x in jobs],chunksize=1)
    if None in R: print("area %.6f: not finished, %d of %d jobs open"%(area,R.count(None),len(R))); sys.exit(1)
    R=iter(R); o=["P %d %d "%(n,F)+" ".join("%d:%.12f"%e for e in E)]+[x if isinstance(x,str) else next(R) for x in Q]; t="\n".join(o)+"\n"
    f=gzip.GzipFile(OUT,'wb',9,mtime=0); f.write(t.encode()); f.close(); print("area %.7f leaves %d %.0fs"%(area,t.count("\nL"),time.time()-t0))
