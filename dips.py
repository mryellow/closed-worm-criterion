"""dips.py <tables>: the two checks in one unknown of DIPS.md, and its closed-form conditions. Plain double precision; a margin of 1e-6 is asked for.
Between grid points the check is rigorous: the greatest value of Phi is found piece by piece at the middle of each part, and the most it can change inside the part is added.

The lemma: for a closed convex curve K with a centre, support function h, and weights c_i of any sign,
      sum c_i h(v_i) <= (|K|/4) max over u of Phi(u),  Phi(u) = sum c_i |cos(u - v_i)|.
A fact is  sum coef * h(angle) >= rhs.  Its angles are  base + rate * s,  where s is the one unknown (a dip length, or a turn).
With weights (>= 0, or any sign for an equality), the facts add up to  sum c_i h(v_i) >= R, so |K| >= 4R / max Phi."""
import sys,math
pi=math.pi; a=1/pi; b=math.sqrt(.25-1/pi**2); c=1/(2*pi); rad=math.radians
def pieces(terms):
    """terms: (angle, coef). Phi = A cos u + B sin u between its kinks. Returns (u0, u1, A, B) over one period of length pi."""
    ks=sorted(set(round((v+pi/2)%pi,15) for v,_ in terms)); ks=ks+[ks[0]+pi]; out=[]
    for u0,u1 in zip(ks,ks[1:]):
        if u1-u0<1e-14: continue
        m=(u0+u1)/2; A=B=0.
        for v,co in terms:
            s=co if math.cos(m-v)>0 else -co; A+=s*math.cos(v); B+=s*math.sin(v)
        out.append((u0,u1,A,B))
    return out
def maxphi(terms):
    best=-1e9
    for u0,u1,A,B in pieces(terms):
        best=max(best,A*math.cos(u0)+B*math.sin(u0),A*math.cos(u1)+B*math.sin(u1))
        r=math.hypot(A,B)
        if r>0:
            t=math.atan2(B,A)                      # the top of A cos u + B sin u, if it lies in the piece
            k=math.ceil((u0-t)/(2*pi)); t+=2*pi*k
            if u0<=t<=u1: best=max(best,r)
    return best
def slope(terms):
    """an upper bound for |Phi'|"""
    return max((math.hypot(A,B) for _,_,A,B in pieces(terms)),default=0.) if terms else 0.
def bound(facts,weights,s,half):
    """least 4R/maxPhi for the unknown within half of s. facts: (rows, rhs), rows: (base, rate, coef)."""
    R=sum(w*rhs for (rows,rhs),w in zip(facts,weights))
    terms=[(base+rate*s,w*co) for (rows,rhs),w in zip(facts,weights) if w for base,rate,co in rows]
    m=maxphi(terms)
    for r in sorted(set(rate for (rows,_),w in zip(facts,weights) if w for _,rate,_ in rows)):
        if r: m+=r*half*slope([(base+rate*s,w*co) for (rows,rhs),w in zip(facts,weights) if w for base,rate,co in rows if rate==r])
    assert R>0,'the right side is not over 0'
    return 4*R/m if m>0 else 9.
# one dip [0, s] of the half width h: h = c at both ends, h <= c between, and the cut blocks K (T, both signs) all along it
def dip_facts(p,z,rich=False):
    C,S=math.cos(p),math.sin(p); t=c*(1+C+S)+z; F=[]; names=[]
    def T(base,rate,sg): return ([(base,rate,C),(base+pi/2,rate,S),(base+sg*p,rate,1.)],t)
    def add(name,f,lo=0.,free=False): names.append((name,lo,free)); F.append(f)
    add("h(0)=c",([(0,0,1.)],c),free=True); add("h(s)=c",([(0,1,1.)],c),free=True)
    for fr,nm in((0,"0"),(1,"s"),(.5,"s/2"),(.25,"s/4"),(.75,"3s/4")):
        add("T+(%s)"%nm,T(0,fr,1)); add("T-(%s)"%nm,T(0,fr,-1))
    e=rad(1)
    add("h(1)<=c",([(e,0,-1.)],-c),lo=e); add("h(s-1)<=c",([(-e,1,-1.)],-c),lo=e)
    add("h(s/2)<=c",([(0,.5,-1.)],-c))
    add("h(p)<=c",([(p,0,-1.)],-c),lo=p); add("h(s-p)<=c",([(-p,1,-1.)],-c),lo=p)       # true only when the dip is longer than p
    if rich:                                                                        # more places for T, for the tables with little room
        for fr,nm in((.125,"s/8"),(.375,"3s/8"),(.625,"5s/8"),(.875,"7s/8")):
            add("T+(%s)"%nm,T(0,fr,1)); add("T-(%s)"%nm,T(0,fr,-1))
    return F,names
# a long curve: its greatest width, over b, is at 90 deg. s = B is the first turn at which the width is a. There only the cut blocks K
YS=(50,60,66,70,76,80,86,90,94,98,104,110,116,124,130)
def long_facts(p,z):
    C,S=math.cos(p),math.sin(p); t=c*(1+C+S)+z; F=[]; names=[]
    def add(name,f,lo=0.,free=False): names.append((name,lo,free)); F.append(f)
    add("h(s)=c",([(0,1,1.)],c),free=True)
    add("T+(s)",([(0,1,C),(pi/2,1,S),(p,1,1.)],t)); add("T-(s)",([(0,1,C),(pi/2,1,S),(-p,1,1.)],t))
    for y in YS: add("h(%d)>=b/2 sin"%y,([(rad(y),0,1.)],b/2*math.sin(rad(y))))
    for y in (80,85,95,100): add("h(90)>=h(%d)"%y,([(pi/2,0,1.),(rad(y),0,-1.)],0.))
    for y in (0,10,20): add("h(%d)<=c"%y,([(rad(y),0,-1.)],-c),lo=rad(y))
    add("h(s-1)<=c",([(-rad(1),1,-1.)],-c),lo=rad(1))
    return F,names
def rows(F,names,L,lo,hi,part,what):
    at=lo; low=9; n=0
    for l in L:
        x,y=rad(float(l[1])),rad(float(l[2])); w=list(map(float,l[3:])); assert len(w)==len(F),'%s: %d weights for %d facts'%(what,len(w),len(F))
        assert x<=at+1e-12,'%s: a gap at %.4f deg'%(what,math.degrees(at)); assert y>x
        for (nm,need,free),v in zip(names,w): assert free or v>=0,'%s: a negative weight on %s'%(what,nm); assert v==0 or need<=x+1e-12,'%s: %s is not true for s = %.3f deg'%(what,nm,math.degrees(x))
        assert any(v>0 for (nm,_,_),v in zip(names,w) if nm[0]=='T'),'%s: no strict fact'%what
        k=max(1,math.ceil((y-x)/part)); hw=(y-x)/k/2
        for i in range(k):
            g=bound(F,w,x+(2*i+1)*hw,hw); assert g>1+1e-6,'%s at s = %.4f deg: length %.6f'%(what,math.degrees(x+(2*i+1)*hw),g); low=min(low,g)
        at=max(at,y); n+=1
    assert at>=hi-1e-12,'%s: ends at %.4f deg, not %.4f'%(what,math.degrees(at),math.degrees(hi)); return n,low
def hand(p,z,d0,ta):
    """the closed-form conditions. Returns the numbers that DIPS.md quotes."""
    C,S=math.cos(p),math.sin(p)
    # short dips: 4 thT z d >= 2 A c (d - sin d) + 2 c tha (2 phi - sin 2 phi) at d = d0, with sin^2 phi = A sin^2(d/2) / tha
    tT=(1-2*ta)/(2*S+2); A=1-2*C*tT; assert ta>0 and tT>0 and A>0; e=A*math.sin(d0/2)**2/ta; assert e<1; ph=math.asin(math.sqrt(e))
    left=4*tT*z*d0; right=2*A*c*(d0-math.sin(d0))+2*c*ta*(2*ph-math.sin(2*ph)); assert left>right*(1+1e-6),'short dips: %.6g against %.6g'%(left,right)
    # very long dips, s >= s1 >= p: sin((90 - s1)/2) <= 2 sqrt2 z / S
    lim=2*math.sqrt(2)*z/S; s1=pi/2-2*math.asin(lim); assert s1>p
    # the shape
    D=c*C+(b-c)*S-c-z; legs=(D/C,D/S); assert 0<legs[0]<a and 0<legs[1]<b; area=a*b-D*D/math.sin(2*p)
    # long curves: A + B > asin(a/b). Reflection lemma from 33.48 deg up, case 1 of EVEN.md below atan(a/b) = 39.54 deg
    top=math.asin(a/b); assert math.atan(a/b)>rad(33.6)
    for i in range(2000):
        s=rad(33.6)+(top-rad(33.6))*i/2000; assert (a+b*math.sin(s)-2*a*math.cos(s))>0 and a-b*math.sin(s)>=-1e-15
    return dict(left=left,right=right,s1=s1,legs=legs,area=area,top=top,tT=tT,A=A)
def check(text,say=True,part=rad(.01)):
    L=[l.split() for l in text.strip().split('\n') if l.strip() and l[0]!='#']; P=L[0]; assert P[0]=='P'
    p,z,d0,ta=rad(float(P[1])),float(P[2]),rad(float(P[3])),float(P[4]); assert rad(45)<p<rad(90) and z>=0
    H=hand(p,z,d0,ta)
    F,names=dip_facts(p,z,rich=len(P)>5 and P[5]=='rich'); n1,l1=rows(F,names,[l for l in L if l[0]=='D'],2*d0,H['s1'],part,'one dip')
    F,names=long_facts(p,z); n2,l2=rows(F,names,[l for l in L if l[0]=='B'],H['top']/2,H['top']+1e-9,part,'long curves')
    if say: print("ACCEPTED: p = %s deg, z = %s, legs %.6f and %.6f, area %.7f. Short dips up to %s deg: %.6g > %.6g. One dip from %s to %.3f deg: %d rows, least length %.5f. Long curves, turn from %.3f to %.3f deg: %d rows, least length %.5f"%(P[1],P[2],*H['legs'],H['area'],2*float(P[3]),H['left'],H['right'],2*float(P[3]),math.degrees(H['s1']),n1,l1,math.degrees(H['top']/2),math.degrees(H['top']),n2,l2))
    return H
if __name__=="__main__":
    for f in sys.argv[1:]: check(open(f).read())
