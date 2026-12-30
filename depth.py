"""depth.py <tables>: every step of DEPTH.md that a computer does. Plain double precision; a margin of 1e-6 is asked for in the tables.
Between grid points the checks are rigorous, by the method of tdips.py: the greatest value of Phi is found piece by piece at the middle of each part of 0.01 deg,
and the most it can change inside the part is added. A right side that depends on s is taken at the end of the part where it is least.

The proof (DEPTH.md):  K has length <= 1 and no copy.
 1a  no dip is longer than s1                                   (by hand, TDIPS.md)
 1b  no dip is from 2 d0 to s1 long                             (ten tables, families T9i A B C:x:+ of tdips.py; A only up to th - 45, then the rectangle step.
                                                                 With a window (P line: name from to), dips of those lengths are looked at in more places: one table T17i or T33i, and a table C:x:+ for each new place)
 S1  if every dip is under 2 d0 long, some dip has mean depth over rho0 = z / (1 + be - al')          (by hand)
 S2  a dip of half length d has mean depth at most meandepth(d); so that dip is longer than s0         (by hand)
 S3  no dip from s0 to 2 d0 long has mean depth over rho0       (ten tables, families sT9i sA sB sC:x:+ : the same facts and the fact 'depth')"""
import sys,math
# --- the facts: facts for the short-dip step. A dip [0,s] with mean depth over rho0 = z/(1+be-al'). Uses the families of tdips.py and adds the fact 'depth':
#      sum_{j=1..n} h((j-1/2) s/n) <= (c - rho0) s / (2 sin(s/2n))        (midpoint rule, true for every support function)
from tdips import Fam,co,rectangle,PLACES
from dips import pi,a,c,rad,maxphi,slope
KMAX=math.sqrt(1/16-c*c)
RHO_SCALE=1.            # only depth_faults.py changes this: it asks a mean depth that is not proved, or less than is proved
def Fdepth(d0): return c*(1-math.cos(d0))+KMAX*math.sin(d0)
def meandepth(d): return (c*(d-math.sin(d))+KMAX*(1-math.cos(d)))/d          # the most that the mean depth of a dip of half length d can be
class SFam(Fam):
    def __init__(s,thd,phd,z,w2,d0d,n=8):
        Fam.__init__(s,thd,phd,z,w2); s.n=n; s.eta=w2/2-c; s.F=Fdepth(rad(d0d)); s.al1=min(s.al,(s.be*s.eta-z)/s.F); s.rho0=RHO_SCALE*z/(1+s.be-s.al1)
    def Rb(s,x): return (c-s.rho0)*x/(2*math.sin(x/(2*s.n)))
    def family(s,name):
        F,names=Fam.family(s,name[1:]); n=s.n
        F.append(([(0,(j+.5)/n,-1.) for j in range(n)],lambda x:-s.Rb(x))); names.append(("depth",0.,False))
        return F,names
def lfamily(fam,name):
    """the families of tdips.py, and T17i / T33i: as T9i, with T also at the odd 16ths (32nds) of the dip, both signs"""
    if name in('T17i','T33i'):
        F,names=Fam.family(fam,'T9i'); q=16 if name=='T17i' else 32
        for j in range(1,q):
            if q==16 and j%2==0: continue
            if q==32 and j%4==0: continue
            for g in(1,-1): F.append(fam.T(j/q,g)); names.append(("T%s(%gs)"%('+' if g>0 else '-',j/q),0.,False))
        return F,names
    return Fam.family(fam,name)
def rhs(f,x):
    return f[1](x) if callable(f[1]) else f[1]
def sbound(facts,weights,s,half):
    """least 4R/maxPhi for the unknown within half of s. A right side that depends on s is taken at s + half (it falls as s grows)."""
    R=sum(w*rhs(f,s+half) for f,w in zip(facts,weights) if w)
    terms=[(base+rate*s,w*co_) for (rows,_),w in zip(facts,weights) if w for base,rate,co_ in rows]
    m=maxphi(terms)
    for r in sorted(set(rate for (rows,_),w in zip(facts,weights) if w for _,rate,_ in rows)):
        if r: m+=r*half*slope([(base+rate*s,w*co_) for (rows,_),w in zip(facts,weights) if w for base,rate,co_ in rows if rate==r])
    if R<=0: return 0.
    return 4*R/m if m>0 else float('inf')
def scases(lo,hi): return [('sT9i',lo,hi),('sA',lo,hi),('sB',lo,hi)]+[('sC:%g:+'%fr,lo,hi) for fr in PLACES]
# --- the checker
def lcases(thd,s1d,d0d,win=None):
    """the tables of step 1b: (family, from, to) in deg. win = (name, from, to): for dips of these lengths T is looked at in more places (name = T17i: the 16ths, T33i: the 32nds)"""
    if not win: return [('T9i',2*d0d,s1d),('A',2*d0d,thd-45.),('B',2*d0d,s1d)]+[('C:%g:+'%fr,2*d0d,s1d) for fr in PLACES]
    name,sa,sb=win; q={'T17i':16,'T33i':32}[name]; assert 2*d0d<sa<sb<s1d and sa>=thd-45.
    return [('T9i',2*d0d,sa),(name,sa,sb),('T9i',sb,s1d),('A',2*d0d,thd-45.),('B',2*d0d,s1d)]+[('C:%g:+'%fr,2*d0d,s1d) for fr in PLACES]+[('C:%g:+'%(j/q),sa,sb) for j in range(1,q) if (j/q) not in PLACES]
def hand2(thd,phd,z,d0d,w2):
    th,ph,d0=rad(thd),rad(phd),rad(d0d); al,be=co(th,ph); eta=w2/2-c
    assert rad(45)<ph<th<=rad(90) and z>0 and al>0 and be>0 and 0<d0<rad(45)
    D=al*a+be*w2-c*(1+al+be)-z; legs=(D/math.sin(ph),D/math.sin(th-ph)); assert 0<legs[0]<a/math.sin(th) and 0<legs[1]<w2/math.sin(th)      # the cut takes off a true corner
    area=a*w2/math.sin(th)-D*D*math.sin(th)/(2*math.sin(ph)*math.sin(th-ph))
    lim=2*z/(be*math.cos(th/2)); s1=th-2*math.asin(lim); assert s1>ph                                                                       # 1a
    F=Fdepth(d0); assert be*eta>z; al1=min(al,(be*eta-z)/F); assert 1+be-al1>0; rho0=z/(1+be-al1)                                           # S1
    # S2: meandepth(d) rises with d on (0, 90 deg). Find s0 = 2 d with meandepth(d) <= rho0 by bisection; only meandepth(s0/2) <= rho0 is used
    lo,hi=1e-9,d0; assert meandepth(d0)>rho0
    for _ in range(200):
        m=(lo+hi)/2
        if meandepth(m)<=rho0: lo=m
        else: hi=m
    assert meandepth(lo)<=rho0
    for i in range(1,2001): assert meandepth(lo*i/2000)<=meandepth(lo)+1e-18                                                                 # it rises (also clear from its formula)
    return dict(w2=w2,al=al,be=be,legs=legs,area=area,s1=s1,F=F,al1=al1,rho0=rho0,s0=2*lo)
def srows(F,names,L,lo,hi,part,what):
    """the rows L must cover [lo, hi]; rows that lie outside it are not looked at"""
    at=lo; low=9; n=0
    for l in L:
        x,y=rad(float(l[1])),rad(float(l[2])); w=list(map(float,l[3:])); assert y>x
        if y<=lo+1e-12 or x>=hi-1e-12: continue
        assert len(w)==len(F),'%s: %d weights for %d facts'%(what,len(w),len(F))
        assert x<=at+1e-12,'%s: a gap at %.4f deg'%(what,math.degrees(at))
        for (nm,need,free),v in zip(names,w): assert free or v>=0,'%s: a negative weight on %s'%(what,nm); assert v==0 or need<=x+1e-12,'%s: %s is not true for s = %.3f deg'%(what,nm,math.degrees(x))
        x=max(x,lo); y=min(y,hi); k=max(1,math.ceil((y-x)/part)); hw=(y-x)/k/2
        for i in range(k):
            g=sbound(F,w,x+(2*i+1)*hw,hw); assert g>1+1e-6,'%s at s = %.4f deg: length %.6f'%(what,math.degrees(x+(2*i+1)*hw),g); low=min(low,g)
        at=max(at,y); n+=1
    assert at>=hi-1e-12,'%s: ends at %.4f deg, not %.4f'%(what,math.degrees(at),math.degrees(hi)); return n,low
def window(P): return (P[6],float(P[7]),float(P[8])) if len(P)>6 else None
def check(text,say=True,part=rad(.01)):
    L=[l.split() for l in text.strip().split('\n') if l.strip() and l[0]!='#']; P=L[0]; assert P[0]=='P'
    thd,phd,z,d0d,w2=map(float,P[1:6]); H=hand2(thd,phd,z,d0d,w2)
    G=rectangle(rad(thd),w2,n=max(2000,int(4e3/part*rad(1)))) if say else rectangle(rad(thd),w2,n=400000)
    fam=SFam(thd,phd,z,w2,d0d); assert abs(fam.rho0-RHO_SCALE*H['rho0'])<1e-18; s1d=math.degrees(H['s1']); s0d=math.degrees(H['s0']); out=[]
    for name,lo,hi in scases(s0d,2*d0d):
        F,names=fam.family(name); n,low=srows(F,names,[l for l in L if l[0]==name],rad(lo),rad(hi),part,name); out.append((name,lo,hi,n,low))
    for name,lo,hi in lcases(thd,s1d,d0d,window(P)):
        F,names=lfamily(fam,name); n,low=srows(F,names,[l for l in L if l[0]==name],rad(lo),rad(hi),part/5 if name in('T17i','T33i') else part,name); out.append((name,lo,hi,n,low))
    assert {l[0] for l in L[1:]}=={name for name,_,_,_,_ in out},'a table that the proof does not use' 
    if say:
        print("ACCEPTED: th = %s, ph = %s deg, w2 = %s, z = %s. Cut legs %.6f (along the long side) and %.6f (along the short side), area %.7f."%(P[1],P[2],P[5],P[3],*H['legs'],H['area']))
        print("  short dips, under %s deg: some dip has mean depth over rho0 = %.6f (al' = %.4f, F = %.5f), so it is over s0 = %.4f deg long. No dip over s1 = %.3f deg. Rectangle step: least slack %.3g."%(2*d0d,H['rho0'],H['al1'],H['F'],s0d,s1d,G))
        for name,lo,hi,n,low in out: print("  table %-11s dips from %.3f to %.3f deg: %3d rows, least length %.5f"%(name,lo,hi,n,low))
    return H,out
if __name__=="__main__":
    for f in sys.argv[1:]: check(open(f).read())
