"""second_dip.py <files>: checks the proof of SECOND_DIP.md: a short tree of cases for each range of dip lengths. Plain double precision; a margin of 1e-6 is asked for.
File: 'P th ph z w2 d2 from'; then for each range 'D s0 s1' (deg) and its trees, one for each case at the two ends, written from the top down:
  B j g             a branch at the place j with the sign g. j = 0..256: the turn (j/256) s, in the dip. j = 1001..1063: the turn s + (j-1000)/64 (180 - s), outside
  L lam mu i:w ...  a leaf: weights for the facts of the case, in the order of facts()
The conditions at a place, in this order: W (only outside the dip): w >= a; T, H, V, S, s as in SHIFTS.md. In each branch the ones before it fail.
A leaf is checked rigorously between points: its range is split into cells until the exact greatest Phi at the middle, plus the most it can change in the cell, gives a length over 1."""
import sys,math
from shifts import Fam3,Row,NM,ND,ORDER,NEED,EPS,pi,a,c,rad,hand,rectangle,facts_ok
NR,NO,OUT=256,64,1000; KIN='THVSs'; KOUT='WTHVSs'
def pos(j):
    """(base, rate): the turn of the place j is base + rate*s"""
    assert 0<=j<=NR or OUT<j<OUT+NO; return (0.,j/NR) if j<=NR else (pi*(j-OUT)/NO,1-(j-OUT)/NO)
def cond(f,k,j,g,sg=1.):
    b,r=pos(j); t,rhs=(f.w(0,(r,0)),a) if k=='W' else f.cond(k,(r,0),g); return [(x[0]+b,x[1],x[2],sg*x[3]) for x in t],sg*rhs
def place(f,j,g,k):
    """the facts of 'k is the first condition that holds at the place'"""
    order=KIN if j<=NR else KOUT; return [("n%s%d%+d"%(kk,j,g),)+cond(f,kk,j,g,-1.)+('ge',) for kk in order[:order.index(k)]]+[("%s%d%+d"%(k,j,g),)+cond(f,k,j,g)+('ge',)]
def dip(f): return [x for x in f.family('E:..') ]                    # w(0) = w(s) = a, w <= a at k s/16, the fact M
def ends(f,s0): return [((0,1,'S'),)]+[((0,1,x),(NR,-1,y)) for x,y in('TT','TV','VV','TH','HV')+(('HH',) if s0<math.degrees(f.th)-45-1e-9 else ())]
def facts(D,f,case): return D+[x for q in case for x in place(f,*q)]
def covered(row,s0,s1,need=NEED,maxcells=4000,mins=rad(1e-5)):
    st=[(s0,s1)]; low=9e9; n=0
    while st:
        u,v=st.pop(); n+=1; b=row.bound((u+v)/2,0.,(v-u)/2,0.)
        if b>need: low=min(low,b); continue
        if n>maxcells or v-u<mins: return b,-n
        m=(u+v)/2; st+=[(u,m),(m,v)]
    return low,n
def leaf(D,f,case,l,s0,s1):
    x=l.split(); assert x[0]=='L','a leaf or a branch is missing'; F=facts(D,f,case); w=[0.]*len(F)
    for y in x[3:]: i,v=y.split(':'); assert w[int(i)]==0.; w[int(i)]=float(v)
    m0=next(w[i] for i,q in enumerate(F) if q[3]=='M0')
    for (nm,_,_,typ),v in zip(F,w): assert math.isfinite(v) and (typ=='eq' or v>=0) and (typ!='Mp' or v<=m0),'a wrong sign, or a part of M heavier than M0: '+nm
    facts_ok(F,str(case)); b,n=covered(Row(F,w,float(x[1]),float(x[2])),s0-EPS,s1+EPS); assert n>0,'length %.6f in the case %s, dips %.4f to %.4f deg'%(b,case,math.degrees(s0),math.degrees(s1)); return b,n
def block(f,D,s0d,s1d,lines):
    """one range of dip lengths: all cases, each branch with all its kinds"""
    it=iter(lines); low=9e9; nl=nc=dp=0; st=[tuple(x) for x in ends(f,s0d)][::-1]
    while st:
        q=st.pop(); l=next(it,None); assert l,'the file ends inside a tree'
        if l[0]=='B': _,j,g=l.split(); j,g=int(j),int(g); assert g in(1,-1); pos(j); st+=[q+((j,g,k),) for k in (KIN if j<=NR else KOUT)][::-1]; continue
        b,n=leaf(D,f,q,l,rad(s0d),rad(s1d)); low=min(low,b); nl+=1; nc+=n; dp=max(dp,len(q))
    assert next(it,None) is None,'lines are left over'; return low,nl,nc,dp
def read(text):
    L=[l for l in text.split('\n') if l.strip() and l[0]!='#']; assert L[0][0]=='P'; P=list(map(float,L[0].split()[1:])); B=[]
    for l in L[1:]:
        if l[0]=='D': B.append(tuple(map(float,l.split()[1:]))+([],))
        else: B[-1][2].append(l)
    return P,B
def chain(P,B):
    """the ranges follow each other from the start to theta, and one ends at theta - 45, where the rectangle step begins"""
    x=P[5]
    for s0,s1,_ in B: assert s0<=x and s1>s0,'a gap at %.6f deg'%x; assert not(s0<P[0]-45-1e-9<s1-2e-9),'a range goes over theta - 45'; x=s1
    assert x>=P[0],'the ranges end at %.6f deg'%x
def job(j): P,(s0,s1,L)=j; f=Fam3(*P[:5]); return block(f,dip(f),s0,s1,L)
def check(text,procs=1,say=True):
    P,B=read(text); H=hand(*P[:5]); G=rectangle(rad(P[0]),P[3]); assert rad(P[5])<=H['s0'],'the tables start at %.4f deg, the step by hand gives only %.4f'%(P[5],math.degrees(H['s0'])); chain(P,B)
    J=[(P,b) for b in B]
    if procs>1:
        from multiprocessing import Pool
        with Pool(procs) as p: R=p.map(job,J,chunksize=1)
    else: R=[job(j) for j in J]
    if say:
        print("ACCEPTED: th = %g, ph = %g deg, z = %g, w2 = %.7g, second cut %g deep. First cut legs %.6f, %.6f; second %.6f, %.6f. Area %.7f."%(*P[:5],*H['legs1'],*H['legs2'],H['area']))
        print("  by hand: m = %.6f (z %.5f, H %.5f, V %.5f, S %.5f); no dip under %.4f deg (tables from %g). Rectangle step: least slack %.3g."%(H['m'],P[2],H['be']*H['eta'],H['etaV'],H['zS'],math.degrees(H['s0']),P[5],G))
        print("  %d ranges of dip length, %d leaves (at most %d in one range, at most %d places in one case), %d cells, least length %.6f"%(len(B),sum(r[1] for r in R),max(r[1] for r in R),max(r[3] for r in R),sum(r[2] for r in R),min(r[0] for r in R)))
    return H,R
if __name__=="__main__":
    import gzip; from os import cpu_count
    for n in sys.argv[1:]: check((gzip.open(n,'rt') if n.endswith('.gz') else open(n)).read(),max(1,(cpu_count() or 2)//2))
