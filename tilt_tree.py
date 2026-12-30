"""tilt_tree.py n kt kp w2 ex seconds processes out.gz: makes the file for tilt.py. Needs numpy and scipy. Not trusted. Used with 72 34 20 .3680 .0011."""
# for angles u < v < w: h(v) sin(w-u) <= h(u) sin(w-v) + h(w) sin(v-u). The mean is still over the n places.
import sys,math,time,numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from multiprocessing import Pool
F=16
n,kt,kp=map(int,sys.argv[1:4]); w2,ex,sec=map(float,sys.argv[4:7]); w=math.pi/n; th,ph=kt*w,kp*w; w1=1/math.pi; c=w1/2; al,be=math.sin(th-ph)/math.sin(th),math.sin(ph)/math.sin(th); t=c*(1+al+be)+ex; d=al*w1+be*w2-t; area=w1*w2/math.sin(th)-d*d/2*math.sin(th)/math.sin(ph)/math.sin(th-ph)
G=n*F; g0=w/F; KT,KP=kt*F,kp*F; fine=np.arange(G); PL=np.arange(0,G,F)
def ang(k,x,s): return {'W':[x%G],'H':[(x+s*KT)%G],'T':[x%G,(x+s*KT)%G,(x+s*KP)%G]}[k]
def system(ch):
    Y=np.unique(np.r_[PL,[a for q in ch for a in ang(*q)]]).astype(int); m=len(Y); at={int(y):i for i,y in enumerate(Y)}; u=np.roll(Y,1).astype(float); v=np.roll(Y,-1).astype(float); u[0]-=G; v[-1]+=G; i=np.arange(m)
    co=sp.csr_matrix((np.r_[np.sin((v-Y)*g0),np.sin((Y-u)*g0),-np.sin((v-u)*g0)],(np.r_[i,i,i],np.r_[(i-1)%m,(i+1)%m,i])),shape=(m,m)); co=co/ math.sin(w)
    p=np.array([at[int(y)] for y in PL]); lo=sp.csr_matrix((np.r_[np.ones(n-1),-np.ones(n-1)],(np.r_[np.arange(n-1)]*1 if False else np.r_[np.arange(n-1),np.arange(n-1)],np.r_[p[1:],np.full(n-1,p[0])])),shape=(n-1,m))
    R=np.zeros((len(ch),m)); r=np.zeros(len(ch))
    for q,(k,x,s) in enumerate(ch):
        a=[at[y] for y in ang(k,x,s)]
        if k=='T': R[q,a[0]]+=al; R[q,a[1]]+=be; R[q,a[2]]+=1; r[q]=t
        else: R[q,a[0]]=1; r[q]=c if k=='W' else w2/2
    o=np.zeros(m); o[p]=1/n/c; return Y,sp.vstack([co,lo,sp.csr_matrix(R)]).tocsr(),np.r_[np.zeros(m+n-1),r],o
def lp(ch):
    Y,A,r,o=system(ch); q=linprog(o,A_ub=-A,b_ub=-r,method='highs'); return (q.fun,q.x,-q.ineqlin.marginals,Y) if q.status==0 else (9.,None,None,Y)
def up(Y,h):                                              # the most h can be at every fine angle
    j=np.searchsorted(Y,fine,side='right')-1; a=Y[j]; k=(j+1)%len(Y); b=np.where(k==0,Y[0]+G,Y[k]); D=np.sin((b-a)*g0); return (h[j]*np.sin((b-fine)*g0)+h[k]*np.sin((fine-a)*g0))/D
def kids(ch,h,Y):
    H=up(Y,h); g=np.array([np.maximum(np.maximum(H-c,np.roll(H,-s*KT)-w2/2),al*H+be*np.roll(H,-s*KT)+np.roll(H,-s*KP)-t) for s in(1,-1)])
    gp=g[:,::F]; f,x=np.unravel_index(np.argmin(gp),gp.shape); 
    if gp[f,x]>-3e-5: f,x=np.unravel_index(np.argmin(g),g.shape); v=g[f,x]
    else: v=gp[f,x]; x=x*F
    if v>-1e-7: return None
    s=(1,-1)[f]; return [ch+[(k,int(x),s)] for k in 'THW']
def run(a):
    ch,end=a; st=[ch]; out=[]; n1=0
    while st:
        if time.time()>end: raise TimeoutError
        q=st.pop(); v,h,w,Y=lp(q)
        if v>1+2e-6: n1+=1; out.append("L "+" ".join("%d:%d"%(i,round(x*1e9)) for i,x in enumerate(w*np.r_[np.full(len(Y),1/math.sin(math.pi/n)),np.ones(len(w)-len(Y))]) if x>5e-10)); continue
        k=kids(q,h,Y)
        if k is None: raise ValueError("a curve is left, %.6f"%v)
        out.append("B %d %d"%k[0][-1][1:]); st+=k[::-1]
    return out
def split(ch,d):                                         # preorder list of branches and of subtrees to do
    v,h,_,Y=lp(ch)
    if d==0 or v>1+2e-6: return [ch]
    k=kids(ch,h,Y); return ["B %d %d"%k[0][-1][1:]]+[y for x in k for y in split(x,d-1)]
if __name__=="__main__":
    import gzip; t0=time.time(); Q=[y for i in 'TH' for j in 'TH' for y in split([(i,0,1),(j,0,-1)],4)]; jobs=[x for x in Q if not isinstance(x,str)]
    with Pool(int(sys.argv[7])) as pool: r=iter(pool.map(run,[(x,t0+sec) for x in jobs],chunksize=1))
    o=["P %d %d %d %d %s %s"%(n,F,kt,kp,sys.argv[4],sys.argv[5])]
    for x in Q: o+=[x] if isinstance(x,str) else next(r)
    f=gzip.GzipFile(sys.argv[8],'wb',9,mtime=0); f.write(("\n".join(o)+"\n").encode()); f.close(); print("area %.6f leaves %d %.0fs"%(area,sum(l[0]=='L' for l in o),time.time()-t0))
