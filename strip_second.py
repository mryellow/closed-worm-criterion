"""strip_second.py <file> [step] [processes]: a second check of a proof for strip.py, written apart from it and with no shared code. Not rigorous between points.
The sum of the facts of a leaf is written as a function of the direction u of a side of K, with h(v) = integral of g(u - v) dS(u). It is sampled at 1,440 directions,
at the two ends and the middle of each range of dip lengths (and every <step> deg, if that is given)."""
import sys,lzma,itertools,numpy as np
from os import cpu_count
P=np.pi; T=np.arange(1440)*2*P/1440
def rel(u,b):
    """which sets of sides can stop a move: two against each other, or three with the origin inside; found by the null space, not by sines"""
    N=np.c_[np.cos(u),np.sin(u)]; out=[]
    for r in(2,3):
        for I in itertools.combinations(range(len(u)),r):
            if I==(0,1): continue
            U,s,V=np.linalg.svd(N[list(I)].T); 
            if r==2 and s[1]>1e-9: continue
            if r==3 and s[1]<1e-9: continue
            x=V[-1]; x=x/x[np.argmax(abs(x))]
            if (x>1e-9).all(): out.append((dict(zip(I,x)),float(x@np.asarray(b)[list(I)])))
    return sorted(out,key=lambda c:tuple(sorted(c[0])))
def G(v): x=np.mod(T-np.asarray(v)[:,None],2*P); return (P-x)*np.sin(x)/(2*P)
class Leaf:
    """collects weight*(left - right) for facts left >= right"""
    def __init__(o): o.v=[];o.q=[];o.R=0.
    def wd(o,x,q): o.v+=[x,x+P]; o.q+=[q,q]
    def kind(o,S,k,x,g,e,q):
        if k<0: o.wd(x,q); o.R+=q*S[3]; return
        l,R=S[1][k]
        for i,z in l.items(): o.v.append(x+P*e+g*S[0][i]); o.q.append(q*z)
        o.R+=q*R
def turn(j,s): return j*s/256 if j<=256 else s+(j-1000)*(P-s)/512
def allowed(case,j,p,n):
    k=list(range(case[0][3] if case and j in(0,256) and p==(1 if j==0 else -1) else 0,n)); return ([-1]+k) if j>256 and all(c[0]!=j or c[3]<0 for c in case) else k
def value(S,case,lam,mu,w,s,N=False):
    A=S[3]; assert not N or (w.get(0,0.)<=0 and w.get(1,0.)<=0); o=Leaf(); g_=lambda i:w.get(i,0.); n=16; o.wd(0.,g_(0)); o.wd(s,g_(1)); o.R+=(g_(0)+g_(1))*A
    for k in range(1,n): q=g_(k+1); assert q>=0; o.wd(k*s/n,-q); o.R-=q*A
    d=s/n; kp=d/np.sin(d/2) if s>0 else 2.; M=S[2]; tot=2*sum(c for _,c in M); m0=g_(n+1); assert m0>=0; i=n+2
    for k in range(n): o.wd((k+.5)*d,-m0*tot); o.R-=m0*kp*A/2*tot
    for k in range(n):
        for t,c in M:
            for g in(1,-1): q=g_(i); i+=1; assert 0<=q<=m0; o.wd((k+.5)*d+g*t,-q*c); o.R-=q*kp*A/2*c
    def add(j,g,e,k,sg):
        nonlocal i
        q=g_(i); i+=1; assert q>=0
        if q: o.kind(S,k,turn(j,s),g,e,sg*q)
    if case:
        for j,g,e in((0,1,0),(0,1,1),(256,-1,0),(256,-1,1)):
            for k in range(case[0][3]): add(j,g,e,k,-1)
    for m,(j,g,e,k) in enumerate(case):
        K=allowed(case[:m],j,g,len(S[1]))
        for kk in K[:K.index(k)]: add(j,g,e,kk,-1)
        add(j,g,e,k,1)
    assert not w or max(w)<i,'a weight with no fact'; F=np.array(o.q)@G(o.v)+lam*np.cos(T)+mu*np.sin(T); m=F.max(); return o.R/m if m>0 else (9. if o.R>0 else 0.)
def one(j):
    S,s0,s1,L,step=j; N=s0 is None; s0,s1=(180.,180.) if N else (s0,s1); step=0 if N else step; pts=[np.radians(x) for x in sorted({s0,(s0+s1)/2,s1}|(set(np.arange(s0,s1,step)) if step else set()))]; low=9.; it=iter(L); n=0; st=[[]]
    while st:
        q=st.pop(); x=next(it).split()
        if x[0]=='B':
            j,g,e=int(x[1]),int(x[2]),int(x[3]); assert abs(g)==1 and e in(0,1) and (0<=j<=256 or (1001<=j<=1511 and not N)) and (q or (j,g,e)==(0,1,0)) and all(c[:3]!=(j,g,e) for c in q); st+=[q+[(j,g,e,k)] for k in reversed(allowed(q,j,g,len(S[1])))]
        else:
            assert x[0]=='L'; w={}
            for y in x[3:]: i,v=y.split(':'); assert int(i) not in w; w[int(i)]=float(v)
            for p in pts: low=min(low,value(S,q,float(x[1]),float(x[2]),w,p,N)); n+=1
            assert low>1,('length %.7f'%low,s0,q)
    assert next(it,None) is None; return low,n
if __name__=="__main__":
    from multiprocessing import Pool
    f=sys.argv[1]; t=(lzma.open(f,'rt') if f.endswith('.xz') else open(f)).read().split('\nD '); H={l[0]:l.split()[1:] for l in t[0].split('\n') if l and l[0]!='#'}; pr=lambda z:np.array([[float(y) for y in x.split(':')] for x in z]); s=pr(H['S']); M=[(np.radians(x),y) for x,y in pr(H['M'])]
    assert s[0,0]==0 and s[1,0]==180 and s[0,1]>=1/P-1e-16 and s[1,1]==0; u=np.radians(s[:,0]); C=rel(u,s[:,1])
    # the order in the file is for the circuits by size of the set of three, as strip.py lists them: pairs and triples together, by their sides
    C=[C[int(i)] for i in H['O']]; assert len(set(map(int,H['O'])))==len(C)==len(rel(u,s[:,1]))
    from scipy.spatial import HalfspaceIntersection,ConvexHull
    N=np.c_[np.cos(u),np.sin(u)]; from scipy.optimize import linprog
    c=linprog([0,0,-1],A_ub=np.c_[N,np.ones(len(u))],b_ub=s[:,1],bounds=[(None,None)]*3).x[:2]; area=ConvexHull(HalfspaceIntersection(np.c_[N,-s[:,1]],c).intersections).volume
    J=[]; x=0.; step=float(sys.argv[2]) if len(sys.argv)>2 else 0
    t[-1],nt=t[-1].split('\nN\n'); J.append(((u,C,M,s[0,1]),None,None,[l for l in nt.split('\n') if l],0))
    for b in t[1:]: L=[l for l in b.split('\n') if l]; s0,s1=map(float,L[0].split()); assert s0<=x<s1; x=s1; J.append(((u,C,M,s[0,1]),s0,s1,L[1:],step))
    assert x>=180
    with Pool(int(sys.argv[3]) if len(sys.argv)>3 else max(1,(cpu_count() or 2)//2)) as p: R=p.map(one,J,chunksize=1)
    print("agrees: area %.7f, %d ranges, %d points, least length %.7f"%(area,len(J)-1,sum(r[1] for r in R),min(r[0] for r in R)))
