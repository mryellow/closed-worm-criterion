"""tdips.py <tables>: every step of TDIPS.md that a computer does. Plain double precision; a margin of 1e-6 is asked for in the tables.
Between grid points the checks are rigorous: for a table, the greatest value of Phi is found piece by piece at the middle of each part of 0.01 deg, and the most it
can change inside the part is added. For the rectangle step, the slope of the function is bounded. The lemma and its tools are those of dips.py.

Facts about one dip [0, s] of the half width h. A fact is (rows, rhs): sum coef * h(base + rate*s) >= rhs.
 T(x,g):  al h(x) + be h(x + g th) + h(x + g ph) >= t        (the cut blocks K at the turn x, sign g)
 H(x,g):  h(x + g th) >= w2/2                                (the second strip blocks K)
 N(x,g):  al h(x) + be h(x + g th) + h(x + g ph) <= t        (T fails: used together with H)
The turn x is a fraction of s. family(name) gives the facts of one case."""
import sys,math
from dips import pi,a,c,rad,bound,maxphi,slope
def co(th,ph): return math.sin(th-ph)/math.sin(th),math.sin(ph)/math.sin(th)
class Fam:
    def __init__(s,thd,phd,z,w2):
        s.th,s.ph=rad(thd),rad(phd); s.z=z; s.w2=w2; s.al,s.be=co(s.th,s.ph); s.t=c*(1+s.al+s.be)+z
    def T(s,fr,g): return ([(0,fr,s.al),(g*s.th,fr,s.be),(g*s.ph,fr,1.)],s.t)
    def N(s,fr,g): return ([(0,fr,-s.al),(g*s.th,fr,-s.be),(g*s.ph,fr,-1.)],-s.t)
    def H(s,fr,g): return ([(g*s.th,fr,1.)],s.w2/2)
    def dip(s,more=()):
        e=rad(1); L=[("h(0)=c",([(0,0,1.)],c),0.,True),("h(s)=c",([(0,1,1.)],c),0.,True),("h(1)<=c",([(e,0,-1.)],-c),e,False),("h(s-1)<=c",([(-e,1,-1.)],-c),e,False)]
        for fr,nm in((.5,"s/2"),(.25,"s/4"),(.75,"3s/4"))+tuple(more): L.append(("h(%s)<=c"%nm,([(0,fr,-1.)],-c),0.,False))
        return L
    def family(s,name):
        """returns (facts, names) with names = (name, least s for which the fact is true, free sign)"""
        sg=lambda g:'+' if g>0 else '-'; L=s.dip(); nm=lambda k,fr,g:"%s%s(%gs)"%(k,sg(g),fr)
        def add(k,fr,g): L.append((nm(k,fr,g),getattr(s,k)(fr,g),0.,False))
        def inside(base,rate,label,lo): L.append((label,([(base,rate,-1.)],-c),lo,False))
        if name=='T9i':                                      # the cut blocks K at all 16 places (at the ends only the inner sign)
            for fr in (0,1,.5,.25,.75)+(.125,.375,.625,.875):
                for g in(1,-1):
                    if (fr==0 and g<0) or (fr==1 and g>0): continue
                    add('T',fr,g)
            inside(s.ph,0,"h(ph)<=c",s.ph); inside(-s.ph,1,"h(s-ph)<=c",s.ph)
        elif name[0]=='C':                                 # C:fr:g  T at both ends (inner signs), and at the turn fr*s the strip blocks K and the cut does not
            _,fr,g=name.split(':'); fr=float(fr); g=1 if g=='+' else -1
            add('T',0,1); add('T',1,-1); add('H',fr,g); add('N',fr,g)
        elif name=='B':                                    # at the end 0 the strip blocks K and the cut does not; at the end s the cut blocks K (inner signs)
            add('H',0,1); add('N',0,1); add('T',1,-1)
        elif name=='A':
            add('H',0,1); add('N',0,1); add('H',1,-1); add('N',1,-1)
        else: raise SystemExit("no family "+name)
        return [f for _,f,_,_ in L],[(n,lo,fr) for n,_,lo,fr in L]
def tbound(facts,weights,s,half):
    """as bound() of dips.py, but facts that contradict each other (R > 0 and Phi <= 0 everywhere) give infinity"""
    R=sum(w*rhs for (rows,rhs),w in zip(facts,weights))
    terms=[(base+rate*s,w*co) for (rows,rhs),w in zip(facts,weights) if w for base,rate,co in rows]
    m=maxphi(terms)
    for r in sorted(set(rate for (rows,_),w in zip(facts,weights) if w for _,rate,_ in rows)):
        if r: m+=r*half*slope([(base+rate*s,w*co) for (rows,rhs),w in zip(facts,weights) if w for base,rate,co in rows if rate==r])
    if R<=0: return 0.
    return 4*R/m if m>0 else float('inf')
PLACES=[.125,.25,.375,.5,.625,.75,.875]
def cases(thd,s1d,d0d):
    """the tables that the proof needs: (family, from, to) in degrees"""
    return [('T9i',2*d0d,s1d),('A',2*d0d,thd-45.),('B',2*d0d,s1d)]+[('C:%g:+'%fr,2*d0d,s1d) for fr in PLACES]
def hand(thd,phd,z,d0d,ta,w2):
    th,ph,d0=rad(thd),rad(phd),rad(d0d); al,be=co(th,ph); eta=w2/2-c
    assert rad(45)<ph<th<=rad(90) and z>0 and al>0 and be>0
    # the shape: the cut must take off a true corner
    D=al*a+be*w2-c*(1+al+be)-z; legs=(D/math.sin(ph),D/math.sin(th-ph)); assert 0<legs[0]<a/math.sin(th) and 0<legs[1]<w2/math.sin(th)
    area=a*w2/math.sin(th)-D*D*math.sin(th)/(2*math.sin(ph)*math.sin(th-ph))
    # 1a: no dip is longer than s1 = th - 2 asin(2z / (be cos(th/2))); needs s1 >= ph
    lim=2*z/(be*math.cos(th/2)); s1=th-2*math.asin(lim); assert s1>ph
    # 1c: in a dip of half length <= d0, |f| <= F. With al1 = min(al, (be eta - z)/F), H gives as much as T
    F=c*(1-math.cos(d0))+math.sqrt(1/16-c*c)*math.sin(d0); assert be*eta>z; al1=min(al,(be*eta-z)/F)
    tT=(1-2*ta)/(2*be+2); A=1-2*al1*tT; assert ta>0 and tT>0 and A>0; e=A*math.sin(d0/2)**2/ta; assert e<1; p_=math.asin(math.sqrt(e))
    left=4*tT*z*d0; right=2*A*c*(d0-math.sin(d0))+2*c*ta*(2*p_-math.sin(2*p_))
    return dict(w2=w2,al=al,be=be,legs=legs,area=area,s1=s1,F=F,al1=al1,tT=tT,A=A,left=left,right=right)
def rows(F,names,L,lo,hi,part,what):
    at=lo; low=9; n=0
    for l in L:
        x,y=rad(float(l[1])),rad(float(l[2])); w=list(map(float,l[3:])); assert len(w)==len(F),'%s: %d weights for %d facts'%(what,len(w),len(F))
        assert x<=at+1e-12,'%s: a gap at %.4f deg'%(what,math.degrees(at)); assert y>x
        for (nm,need,free),v in zip(names,w): assert free or v>=0,'%s: a negative weight on %s'%(what,nm); assert v==0 or need<=x+1e-12,'%s: %s is not true for s = %.3f deg'%(what,nm,math.degrees(x))
        k=max(1,math.ceil((y-x)/part)); hw=(y-x)/k/2
        for i in range(k):
            g=tbound(F,w,x+(2*i+1)*hw,hw); assert g>1+1e-6,'%s at s = %.4f deg: length %.6f'%(what,math.degrees(x+(2*i+1)*hw),g); low=min(low,g)
        at=max(at,y); n+=1
    assert at>=hi-1e-12,'%s: ends at %.4f deg, not %.4f'%(what,math.degrees(at),math.degrees(hi)); return n,low
def rectangle(th,w2,n=400000):
    """case A for dips of th - 45 deg and more (PARALLELOGRAM.md, long dips). Returns the least of G = 2(p a + q w2) - sin(th - 2d) over d0' <= d <= ds, less the most it can change."""
    d0=(th-pi/4)/2; ds=math.asin(2*a); assert d0<ds<pi/4 and th-ds>pi/4; h=(ds-d0)/n; low=9
    for i in range(n):
        d=d0+(i+.5)*h; om=th-d; G=2*((math.sin(om)-math.cos(om))*a+(math.cos(d)-math.sin(d))*w2)-math.sin(th-2*d); low=min(low,G-(2*math.sqrt(2)*(a+w2)+2)*h/2)
    assert low>0,'the rectangle step fails: %.3g'%low
    assert math.sin(th-ds)<2*w2 and math.cos(th/2)<2*w2,'the rectangle step for d > ds fails'       # beyond ds: |K| > 2 w2 / max(sin om, cos om)
    return low
def check(text,say=True,part=rad(.01)):
    L=[l.split() for l in text.strip().split('\n') if l.strip() and l[0]!='#']; P=L[0]; assert P[0]=='P'
    thd,phd,z,d0d,ta,w2=map(float,P[1:7]); H=hand(thd,phd,z,d0d,ta,w2); assert H['left']>H['right']*(1+1e-6),'short dips: %.6g against %.6g'%(H['left'],H['right'])
    assert H['be']*(w2/2-c)>z
    G=rectangle(rad(thd),w2,n=max(2000,int(4e3/part*rad(1)))) if say else rectangle(rad(thd),w2,n=400000)
    fam=Fam(thd,phd,z,w2); s1d=math.degrees(H['s1']); out=[]
    for name,lo,hi in cases(thd,s1d,d0d):
        F,names=fam.family(name); n,low=rows(F,names,[l for l in L if l[0]==name],rad(lo),rad(hi),part,name); out.append((name,lo,hi,n,low))
    if say:
        print("ACCEPTED: th = %s, ph = %s deg, w2 = %s, z = %s. Cut legs %.6f (along the long side) and %.6f (along the short side), area %.7f."%(P[1],P[2],P[6],P[3],*H['legs'],H['area']))
        print("  short dips up to %s deg: %.6g > %.6g (al' = %.4f). No dip over s1 = %.3f deg. Rectangle step: least slack %.3g."%(2*d0d,H['left'],H['right'],H['al1'],s1d,G))
        for name,lo,hi,n,low in out: print("  table %-10s dips from %.3f to %.3f deg: %3d rows, least length %.5f"%(name,lo,hi,n,low))
    return H,out
if __name__=="__main__":
    for f in sys.argv[1:]: check(open(f).read())
