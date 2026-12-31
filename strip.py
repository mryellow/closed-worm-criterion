"""strip.py <files>: checks a proof that a convex polygon P holds a congruent copy of every closed curve of length 1. P is any convex polygon with two parallel sides that are A >= 1/pi apart.
Plain double precision; a margin of 1e-6 is asked for.
File: 'S u:b ...'  the sides n(u).p <= b (deg); the first two are 0:A and 180:0.   'O i ...'  the order of the circuits.   'M t:c ...'  the shifts (deg) and the weights of the fact M.
Then for each range 'D s0 s1' of the dip length (deg) one tree, and one tree 'N' for a curve whose width is at most A at all turns; from the top down:
  B j g e      a branch at the place (j, g, e): the turn x of j, the sign g, the half turn e (in the tree N: s = 180 and only j <= 256).  j = 0..256: x = (j/256) s.  j = 1001..1511: x = s + (j-1000)/512 (180 - s)
  L lam mu i:w ...   a leaf: weights for the facts of the case, in the order of facts()
The conditions at a place: W (only outside the dip): w(x) >= A.  Else one of the circuits i: sum l_ik h(x + 180 e + g u_k) >= R_i.  The first that holds; the ones before it fail."""
import sys,math,numpy as np
from twodips import pi,TWO,a,c,rad,gker,maxphi,slope
NR,NO,OUT,NM,ND=256,512,1000,16,16; NEED=1+1e-6; EPS=1e-5
def kap(s): return (s/NM)/math.sin(s/(2*NM)) if s>0 else 2.
def circuits(u,b):
    """the minimal positive relations sum l_k n(u_k) = 0 of the normals, but the strip itself: [(k, l), ..], R = sum l_k b_k; the greatest l is 1"""
    n=len(u); C=[]
    for i in range(n):
        for j in range(i+1,n):
            x=math.sin(u[j]-u[i])
            if abs(x)<1e-12:
                if math.cos(u[j]-u[i])<0 and (i,j)!=(0,1): C.append(((i,1.),(j,1.)))
                continue
            for m in range(j+1,n):
                p,q=math.sin(u[m]-u[j]),math.sin(u[i]-u[m])
                if min(abs(p),abs(q))<1e-12: continue
                if (p>0)==(q>0)==(x>0): t=max(abs(p),abs(q),abs(x)); C.append(((i,abs(p)/t),(j,abs(q)/t),(m,abs(x)/t)))
    return [(x,sum(l*b[k] for k,l in x)) for x in C]
class Shape:
    def __init__(o,sides,order,shifts):
        o.ud=[x[0] for x in sides]; o.u=[rad(x) for x in o.ud]; o.b=[x[1] for x in sides]; assert o.ud[0]==0 and o.ud[1]==180 and o.b[0]>=a-1e-16 and o.b[1]==0; o.A=o.b[0]
        C=circuits(o.u,o.b); assert sorted(order)==list(range(len(C))); o.C=[C[i] for i in order]; o.nc=len(C); o.M=[(rad(t),w) for t,w in shifts]; assert all(w>0 for _,w in o.M); o.c0=2*sum(w for _,w in o.M)
        t=sorted(range(len(o.u)),key=lambda i:o.u[i]%TWO); V=[]
        for i,j in zip(t,t[1:]+t[:1]):
            U=np.array([[math.cos(o.u[k]),math.sin(o.u[k])] for k in(i,j)]); assert 0<(o.u[j]-o.u[i])%TWO<pi; V.append(np.linalg.solve(U,[o.b[i],o.b[j]]))
        o.V=np.array(V); assert (o.V@np.array([[math.cos(x),math.sin(x)] for x in o.u]).T<=np.array(o.b)+1e-12).all(),'a side does not touch the polygon'; x,y=o.V.T; o.area=float(np.dot(x,np.roll(y,-1))-np.dot(y,np.roll(x,-1)))/2; assert o.area>0
def pos(j):
    assert 0<=j<=NR or OUT<j<OUT+NO; return (0.,j/NR) if j<=NR else (pi*(j-OUT)/NO,1-(j-OUT)/NO)
def w(b,r,co): return [(b,r,co),(b+pi,r,co)]
def cond(S,k,j,g,e,sg=1.):
    """(terms, right side): sum co h(base + r s) >= rhs; k = -1 is W; sg = -1: the condition fails"""
    b,r=pos(j)
    if k<0: return w(b,r,sg),sg*S.A
    C,R=S.C[k]; return [(b+pi*e+g*S.u[i],r,sg*l) for i,l in C],sg*R
ENDS=((0,1,0),(0,1,1),(NR,-1,0),(NR,-1,1))
def kinds(S,case,j,g,e):
    """the kinds that a branch at this place must have, after the case. The first question is at ENDS[0]; by the mirror image and K -> -K its kind is the least of the four ends"""
    lo=case[0][3] if case and (j,g,e) in ENDS else 0
    return ([-1] if j>NR and not any(x[0]==j and x[3]>=0 for x in case) else [])+list(range(lo,S.nc))
def base(S,N=False):
    """w(0) = w(s) = A (in the tree N only <= A, type 'le'), w <= A at k s/16, the fact M"""
    a=S.A; c=a/2; ty='le' if N else 'eq'; F=[(w(0.,0.,1.),a,ty),(w(0.,1.,1.),a,ty)]+[(w(0.,k/ND,-1.),-a,'ge') for k in range(1,ND)]
    F.append(([x for k in range(NM) for x in w(0.,(2*k+1)/(2*NM),-S.c0)],-c*S.c0*NM,'M0'))
    return F+[(w(g*t,(2*k+1)/(2*NM),-co),-c*co,'Mp') for k in range(NM) for t,co in S.M for g in(1,-1)]
def facts(S,F0,case):
    F=list(F0)
    if case: F+=[cond(S,k,*p,-1.)+('ge',) for p in ENDS for k in range(case[0][3])]
    for n,(j,g,e,k) in enumerate(case):
        for kk in kinds(S,case[:n],j,g,e):
            if kk==k: break
            F.append(cond(S,kk,j,g,e,-1.)+('ge',))
        else: raise AssertionError('no such kind')
        F.append(cond(S,k,j,g,e)+('ge',))
    return F
class Row:
    def __init__(o,F,W,lam,mu):
        T=[]; o.lam,o.mu=lam,mu; o.Rc=o.Rm=0.
        for (t,rhs,typ),v in zip(F,W):
            if v:
                if typ[0]=='M': o.Rm+=v*rhs
                else: o.Rc+=v*rhs
                T+=[(b,r,v*q) for b,r,q in t]
        T=np.array(T).reshape(-1,3); o.b,o.r,o.q=T.T; o.g=[(abs(x),np.where(o.r==x)[0]) for x in set(o.r.tolist())]
    def bound(o,s,hs):
        """least |K| for dips within hs of s: the exact greatest Phi at s, plus, for each rate, the slope of that part times the most its angles move; M's right side at the top"""
        R=o.Rc+o.Rm*kap(s+hs)
        if R<=0 or not len(o.b): return 0.
        v=o.b+o.r*s; m=maxphi(v,o.q,o.lam,o.mu)
        if hs: m+=sum(x*hs*slope(v[i],o.q[i]) for x,i in o.g if x)
        return R/m if m>0 else 9.
def covered(row,s0,s1,need=NEED,maxcells=4000,mins=rad(1e-5)):
    st=[(s0,s1)]; low=9.; n=0
    while st:
        u,v=st.pop(); n+=1; b=row.bound((u+v)/2,(v-u)/2)
        if b>need: low=min(low,b); continue
        if n>maxcells or v-u<mins: return b,-n
        m=(u+v)/2; st+=[(u,m),(m,v)]
    return low,n
def facts_ok(F):
    assert sum(f[2]=='M0' for f in F)==1
    for t,rhs,typ in F:
        for r in {x[1] for x in t}: assert math.hypot(sum(x[2]*math.cos(x[0]) for x in t if x[1]==r),sum(x[2]*math.sin(x[0]) for x in t if x[1]==r))<1e-11,'a fact that changes when K is moved'
def leaf(S,F0,case,l,s0,s1,EPS):
    x=l.split(); assert x[0]=='L','a leaf or a branch is missing'; F=facts(S,F0,case); W=[0.]*len(F)
    for y in x[3:]: i,v=y.split(':'); assert W[int(i)]==0. and int(i)>=0; W[int(i)]=float(v)
    m0=W[2+ND-1]; assert F[2+ND-1][2]=='M0'
    for (_,_,typ),v in zip(F,W): assert math.isfinite(v) and (typ=='eq' or (v<=0 if typ=='le' else v>=0)) and (typ!='Mp' or v<=m0),'a wrong sign, or a part of M heavier than M0'
    facts_ok(F); b,n=covered(Row(F,W,float(x[1]),float(x[2])),max(0.,s0-EPS),s1+EPS); assert n>0,'length %.6f in the case %s, dips %.4f to %.4f deg'%(b,case,math.degrees(s0),math.degrees(s1)); return b,n
def block(S,s0d,s1d,lines):
    N=s0d is None; s0d,s1d=(180.,180.) if N else (s0d,s1d); F0=base(S,N); it=iter(lines); low=9.; nl=nc=dp=0; st=[()]
    while st:
        q=st.pop(); l=next(it,None); assert l,'the file ends inside a tree'
        if l[0]=='B':
            j,g,e=map(int,l.split()[1:]); assert g in(1,-1) and e in(0,1) and (j<=NR or not N); pos(j); assert q or (j,g,e)==ENDS[0],'the first question must be at the end 0'; assert (j,g,e) not in {x[:3] for x in q}
            st+=[q+((j,g,e,k),) for k in kinds(S,q,j,g,e)][::-1]; continue
        b,n=leaf(S,F0,q,l,rad(s0d),rad(s1d),0. if N else EPS); low=min(low,b); nl+=1; nc+=n; dp=max(dp,len(q))
    assert next(it,None) is None,'lines are left over'; return low,nl,nc,dp
def head(L):
    H={l[0]:l.split()[1:] for l in L[:3]}; pr=lambda z:[tuple(map(float,x.split(':'))) for x in z]; return pr(H['S']),[int(x) for x in H['O']],pr(H['M'])
def read(text):
    L=[l for l in text.split('\n') if l.strip() and l[0]!='#']; P=head(L); B=[]
    for l in L[3:]:
        if l[0]=='D': B.append(tuple(map(float,l.split()[1:]))+([],))
        elif l[0]=='N': B.append((None,None,[]))
        else: B[-1][2].append(l)
    return P,B
def load(n):
    import lzma; return (lzma.open(n,'rt') if n.endswith('.xz') else open(n)).read()
def job(j): P,(s0,s1,L)=j; return block(Shape(*P),s0,s1,L)
def check(text,procs=1,say=True):
    P,B=read(text); S=Shape(*P); x=0.
    assert [b[0] for b in B].count(None)==1,'one tree N is needed'
    for s0,s1,_ in B[:-1]: assert s0<=x<s1,'a gap at %.6f deg'%x; x=s1
    assert x>=180,'the ranges end at %.6f deg'%x
    if procs>1:
        from multiprocessing import Pool
        with Pool(procs) as p: R=p.map(job,[(P,b) for b in B],chunksize=1)
    else: R=[job((P,b)) for b in B]
    if say:
        print("ACCEPTED: area %.7f, strip %.7f, corners %s"%(S.area,S.A,' '.join("(%.6f, %.6f)"%tuple(v) for v in S.V)))
        print("  %d ranges of dip length from 0 to 180 deg, %d leaves (at most %d in one range, at most %d places in one case), %d cells, least length %.6f"%(len(B)-1,sum(r[1] for r in R),max(r[1] for r in R),max(r[3] for r in R),sum(r[2] for r in R),min(r[0] for r in R)))
    return S,R
if __name__=="__main__":
    from os import cpu_count
    for n in sys.argv[1:]: check(load(n),max(1,(cpu_count() or 2)//2))
