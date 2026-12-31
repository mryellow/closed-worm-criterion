"""onedip.py <tables>: the checks of DIPS.md, with the cut asked at 49 turns of the dip in place of 5 or 9. For ONEDIP.md: the allowance goes down to 1% over z(p) of ARCS.md. Everything else is dips.py.
File: 'P p z half-dip theta_a', then 'D from to i:w ..' (one dip, by its length) and 'B from to w ..' (long curves)."""
import sys
from dips import *
from dips import long_facts,hand
NT=48; NEED=1+1e-6
def facts(p,z):
    C,S=math.cos(p),math.sin(p); t=c*(1+C+S)+z; F=[([(0,0,1.)],c),([(0,1,1.)],c)]; names=[("h(0)=c",0.,True),("h(s)=c",0.,True)]
    for j in range(NT+1):
        for g in(1,-1): F.append(([(0,j/NT,C),(pi/2,j/NT,S),(g*p,j/NT,1.)],t)); names.append(("T%+d(%d/%d s)"%(g,j,NT),0.,False))
    for d in(.5,1): F+=[([(rad(d),0,-1.)],-c),([(-rad(d),1,-1.)],-c)]; names+=[("h(%g)<=c"%d,rad(d),False),("h(s-%g)<=c"%d,rad(d),False)]
    for j in range(1,8): F.append(([(0,j/8,-1.)],-c)); names.append(("h(%d/8 s)<=c"%j,0.,False))
    return F,names
def row(F,w,x,y):
    """least length on [x, y], rigorous: a part is halved until the exact greatest Phi at its middle, plus the most it can change in the part, gives a length over NEED"""
    st=[(x,y)]; low=9.; n=0
    while st:
        u,v=st.pop(); n+=1; g=bound(F,w,(u+v)/2,(v-u)/2*(1+1e-9))
        if g>NEED: low=min(low,g); continue
        assert v-u>rad(1e-4) and bound(F,w,(u+v)/2,0.)>NEED,'length %.6f at %.4f deg'%(g,math.degrees(u)); m=(u+v)/2; st+=[(m,v),(u,m)]
    return low,n
def rows(F,names,L,lo,hi,what,only=None):
    at=lo; R=[]
    for x,y,w in L:                                        # first the ranges and the signs, then the lengths
        assert len(w)==len(F) and x<=at+1e-12,'%s: a gap at %.4f deg'%(what,math.degrees(at)); assert y>x; at=max(at,y)
        for (nm,need,free),v in zip(names,w): assert math.isfinite(v) and (free or v>=0),'%s: a negative weight on %s'%(what,nm); assert v==0 or need<=x+1e-12,'%s: %s is not true for s = %.3f deg'%(what,nm,math.degrees(x))
        assert any(v>0 for (nm,_,_),v in zip(names,w) if nm[0]=='T'),'%s: no strict fact'%what
    assert at>=hi-1e-12,'%s: ends at %.4f deg, not %.4f'%(what,math.degrees(at),math.degrees(hi))
    for i,(x,y,w) in enumerate(L):
        if only is None or i==only: R.append(row(F,w,x,y))
    return len(L),sum(r[1] for r in R),min((r[0] for r in R),default=9.)
def read(text): L=[l.split() for l in text.split('\n') if l.strip() and l[0]!='#']; return L[0],L[1:]
def check(text,say=True,only=None):
    """only: look at the lengths of this one row (for onedip_faults.py)"""
    P,L=read(text); assert P[0]=='P'; p,z,d0,ta=rad(float(P[1])),float(P[2]),rad(float(P[3])),float(P[4]); assert rad(45)<p<rad(90) and z>=0; H=hand(p,z,d0,ta); F,N=facts(p,z); G,M=long_facts(p,z); D,B=[],[]
    for l in L:
        x,y=rad(float(l[1])),rad(float(l[2]))
        if l[0]=='D': w=[0.]*len(F); [w.__setitem__(int(q.split(':')[0]),float(q.split(':')[1])) for q in l[3:]]; D.append((x,y,w))
        else: assert l[0]=='B'; B.append((x,y,list(map(float,l[3:]))))
    k=None if only is None else only-len(D); d=rows(F,N,D,2*d0,H['s1'],'one dip',only); e=rows(G,M,B,H['top']/2,H['top']+1e-9,'long curves',k)
    if say: print("ACCEPTED: p = %s deg, z = %s, legs %.6f and %.6f, area %.7f. Short dips up to %g deg: %.6g > %.6g. One dip to %.3f deg: %d rows, %d parts, least length %.6f. Long curves: %d rows, %d parts, least length %.6f"%(P[1],P[2],*H['legs'],H['area'],2*float(P[3]),H['left'],H['right'],math.degrees(H['s1']),*d,*e))
    return H
if __name__=="__main__":
    for f in sys.argv[1:]: check(open(f).read())
