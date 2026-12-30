"""twodips.py <table> [families]: every step of TWODIPS.md that a computer does, for the shape with two parallel cuts. Plain double precision; a margin of 1e-6 is asked for.
The tables are checked rigorously between grid points: a block of a row is split into cells until, in each cell, the exact greatest value of Phi at the middle plus the
most that Phi can change inside the cell (slope bound, bound) still gives a length over 1."""
import sys,math,numpy as np
# --- the lemma
# The lemma without a centre. K is a closed convex curve, h its support function on 360 deg, S its length measure over the outer normal u (total |K|, and
# integral of e(u) dS = 0). Put g(t) = (pi - t) sin t / (2 pi) for 0 <= t <= 360 deg, and on with period 360 deg. g is continuous, g'' + g = - cos t / pi between the
# corners, and g' jumps by 1 at t = 0. So v -> integral of g(u - v) dS(u) is a support function of K (K put with its Steiner point at the origin), and for weights c_i with
# sum c_i e(v_i) = 0  (the sum does not change when K is moved), and any two numbers lam, mu:
#       sum c_i h(v_i) = integral of Phi dS <= |K| max Phi,     Phi(u) = sum c_i g(u - v_i) + lam cos u + mu sin u.
# The terms u sin(u - v_i) cancel, so between the angles v_i  Phi = A cos u + B sin u, and its greatest value is found exactly.
# Phi depends on the v_i continuously, and a group of terms with a zero sum that all move by d has its part of Phi moved by d.
pi=math.pi; TWO=2*pi; a=1/pi; c=a/2; rad=math.radians
def gker(t): t=np.asarray(t,float)%TWO; return (pi-t)*np.sin(t)/TWO
def pieces(v,co,lam=0.,mu=0.):
    """arrays u0, u1, A, B: Phi = A cos u + B sin u for u0 <= u <= u1; the pieces cover 0 .. 360 deg"""
    v=np.asarray(v,float); co=np.asarray(co,float); d=v%TWO; o=np.argsort(d); d=d[o]; cs=co[o]; sa=cs*np.sin(d); sb=-cs*np.cos(d)
    A0=-float(np.dot(cs*(pi+d),np.sin(d)))/TWO; B0=float(np.dot(cs*(pi+d),np.cos(d)))/TWO
    A=np.concatenate((np.cumsum(sa[::-1])[::-1],[0.]))+A0+lam; B=np.concatenate((np.cumsum(sb[::-1])[::-1],[0.]))+B0+mu      # piece k: the terms k.. are ahead of u
    u0=np.concatenate(([0.],d)); u1=np.concatenate((d,[TWO])); return u0,u1,A,B
def maxphi(v,co,lam=0.,mu=0.):
    u0,u1,A,B=pieces(v,co,lam,mu); best=max(float(np.max(A*np.cos(u0)+B*np.sin(u0))),float(np.max(A*np.cos(u1)+B*np.sin(u1))))
    r=np.hypot(A,B); t=np.arctan2(B,A); t=t+TWO*np.ceil((u0-t)/TWO); ok=(t<=u1)&(r>0)
    return max(best,float(r[ok].max())) if ok.any() else best
def slope(v,co):
    """an upper bound for |Phi'|, for a group of terms whose sum does not change when K is moved"""
    u0,u1,A,B=pieces(v,co); k=u1-u0>1e-15; return float(np.hypot(A,B)[k].max()) if k.any() else 0.
def moved(v,co): return math.hypot(float(np.dot(co,np.cos(v))),float(np.dot(co,np.sin(v))))      # 0 when the sum does not change with a move
def argmax(v,co,lam=0.,mu=0.):
    """the greatest value of Phi and a direction where it is taken (for the program that makes the weights)"""
    u0,u1,A,B=pieces(v,co,lam,mu); e0=A*np.cos(u0)+B*np.sin(u0); e1=A*np.cos(u1)+B*np.sin(u1); i=int(np.argmax(e0)); j=int(np.argmax(e1)); best,ub=(e0[i],u0[i]) if e0[i]>=e1[j] else (e1[j],u1[j])
    r=np.hypot(A,B); t=np.arctan2(B,A); t=t+TWO*np.ceil((u0-t)/TWO); ok=(t<=u1)&(r>0)
    if ok.any():
        k=int(np.argmax(np.where(ok,r,-1)))
        if r[k]>best: best,ub=r[k],t[k]
    return float(best),float(ub)
# --- the shape
# The shape with two cuts: strips a = 1/pi (normal at 0) and w2 (normal at th); the first corner cut by n_ph.p <= t1 = c(1+al+be)+z; the opposite corner cut by n_ph.p >= d2.
def co(th,ph): return math.sin(th-ph)/math.sin(th),math.sin(ph)/math.sin(th)
def consts(thd,phd,w2,z,d2):
    th,ph=rad(thd),rad(phd); al,be=co(th,ph); DD=al*a+be*w2; t1=c*(1+al+be)+z; d1=DD-t1; t2=DD-d2; a3=t1-d2; k=math.sin(th)/(2*math.sin(ph)*math.sin(th-ph))
    return dict(th=th,ph=ph,al=al,be=be,DD=DD,t1=t1,t2=t2,d1=d1,d2=d2,a3=a3,w2=w2,z=z,area=a*w2/math.sin(th)-(d1*d1+d2*d2)*k,legs1=(d1/math.sin(ph),d1/math.sin(th-ph)),legs2=(d2/math.sin(ph),d2/math.sin(th-ph)))
def verts(thd,phd,w2,z,d2):
    C=consts(thd,phd,w2,z,d2); e=lambda t:(math.cos(t),math.sin(t)); th,ph=C['th'],C['ph']
    L=[(e(th),0.),(e(0),a),(e(ph),C['t1']),(e(th),w2),(e(0),0.),(e(ph),d2)]; V=[]
    for i in range(6):
        (n1,k1),(n2,k2)=L[i],L[(i+1)%6]; V.append(np.linalg.solve(np.array([n1,n2]),[k1,k2]))
    return np.array(V)
# --- the facts
# Facts for the shape with two cuts, about one dip [0, s] of the width w. No centre is assumed: h is the support function on 360 deg, w(v) = h(v) + h(v+180).
# A fact is (terms, rhs): sum coef * h(angle) >= rhs, with angle = base + rs*s + rx*x, where s is the dip length and x = q*s a turn in the dip (the second unknown).
# Each fact has one pair (rs, rx), and its sum does not change when K is moved.
#  Tb(x,g): al w(x) + be w(x+g th) + w(x+g ph) >= 2 t1          (if both trios are over t1; "the cut blocks the mean of K")
#  H(x,g):  w(x+g th) >= w2          V(x,g): w(x+g ph) >= a3          X(x,g): trio(x,g) = al h(x) + be h(x+g th) + h(x+g ph+180) >= t2
#  N.. : the same with <= (the kind fails).
class Fam:
    def __init__(o,thd,phd,z,w2,d2):
        C=consts(thd,phd,w2,z,d2); o.C=C; o.th,o.ph,o.al,o.be,o.t1,o.t2,o.w2,o.a3=C['th'],C['ph'],C['al'],C['be'],C['t1'],C['t2'],w2,C['a3']
    def w(o,base,r,co=1.): return [(base,r[0],r[1],co),(base+pi,r[0],r[1],co)]
    def tb(o,r,g,co=1.): return o.w(0,r,co*o.al)+o.w(g*o.th,r,co*o.be)+o.w(g*o.ph,r,co)
    def Tb(o,r,g): return (o.tb(r,g),2*o.t1)
    def NTb(o,r,g): return (o.tb(r,g,-1.),-2*o.t1)
    def H(o,r,g): return (o.w(g*o.th,r),o.w2)
    def NH(o,r,g): return (o.w(g*o.th,r,-1.),-o.w2)
    def V(o,r,g): return (o.w(g*o.ph,r),o.a3)
    def NV(o,r,g): return (o.w(g*o.ph,r,-1.),-o.a3)
    def X(o,r,g,half=0): b=half*pi; return ([(b,r[0],r[1],o.al),(b+g*o.th,r[0],r[1],o.be),(b+g*o.ph+pi,r[0],r[1],1.)],o.t2)
    def NX1(o,r,g,half=1): b=half*pi; return ([(b,r[0],r[1],-o.al),(b+g*o.th,r[0],r[1],-o.be),(b+g*o.ph+pi,r[0],r[1],-1.)],-o.t1)       # the other trio is at most t1
    def dip(o):
        e=rad(1); L=[("w(0)=a",(o.w(0,(0,0)),a),True),("w(s)=a",(o.w(0,(1,0)),a),True),("w(1)<=a",(o.w(e,(0,0),-1.),-a),False),("w(s-1)<=a",(o.w(-e,(1,0),-1.),-a),False)]
        for fr,nm in((.5,"s/2"),(.25,"s/4"),(.75,"3s/4")): L.append(("w(%s)<=a"%nm,(o.w(0,(fr,0),-1.),-a),False))
        return L
    def kind(o,L,k,r,g,nm):
        """the kind k at a place, with what comes before it failing: T; H and not T; V, not T, not H; S (the trio at the place over t2, the other at most t1), not T, not H, not V"""
        add=lambda kk,f: L.append((kk+nm,f,False))
        if k=='T': add('T',o.Tb(r,g))
        if k in 'HVS': add('nT',o.NTb(r,g))
        if k=='H': add('H',o.H(r,g))
        if k in 'VS': add('nH',o.NH(r,g))
        if k=='V': add('V',o.V(r,g))
        if k=='S': add('nV',o.NV(r,g)); add('X',o.X(r,g)); add('nX',o.NX1(r,g))
    def family(o,name):
        """one unknown: T9i; ends <e0><e1> with e in T,H,V,S and '.' for nothing (the inner signs).  Two unknowns: R:<k>, the run case."""
        L=o.dip()
        if name=='T9i':
            for fr in (0,1,.5,.25,.75,.125,.375,.625,.875):
                for g in(1,-1):
                    if (fr==0 and g<0) or (fr==1 and g>0): continue
                    o.kind(L,'T',(fr,0),g,"%s(%gs)"%('+' if g>0 else '-',fr))
            L.append(("w(ph)<=a",(o.w(o.ph,(0,0),-1.),-a),False,o.ph)); L.append(("w(s-ph)<=a",(o.w(-o.ph,(1,0),-1.),-a),False,o.ph))        # true when the dip is at least ph long
        elif name[:2]=='R:':
            k=name[2]
            for fr in(0,.25,.5,.75): L.append(("T+(%gx)"%fr,o.Tb((0,fr),1),False))
            L.append(("T+(x)=",o.Tb((0,1),1),True))
            if k=='H': L.append(("H+(x)",o.H((0,1),1),False))
            if k=='V': L.append(("nH+(x)",o.NH((0,1),1),False)); L.append(("V+(x)",o.V((0,1),1),False))
            if k=='S': L.append(("nH+(x)",o.NH((0,1),1),False)); L.append(("nV+(x)",o.NV((0,1),1),False)); L.append(("X+(x)",o.X((0,1),1),False))
            for fr in(0,.25,.5,.75,1): L.append(("T-(s-%gx)"%(1-fr),o.Tb((1,-(1-fr)),-1),False))
        else:
            if name[0]!='.': o.kind(L,name[0],(0,0),1,"+(0)")
            if name[1]!='.': o.kind(L,name[1],(1,0),-1,"-(s)")
        return [x[1] for x in L],[(x[0],x[2],x[3] if len(x)>3 else 0.) for x in L]              # names: (name, free sign, least s for which the fact is true)
def bound(F,w,lam,mu,s,q,hs=0.,hq=0.):
    """least |K| that the weighted facts give, for the dip length within hs of s and the turn x = q's with q' within hq of q. Rigorous: exact greatest Phi at (s,q), plus,
    for each pair of rates, the slope of that part times the most its angles can move."""
    R=0.; G={}
    for (terms,rhs),wt in zip(F,w):
        if wt==0: continue
        R+=wt*rhs
        for base,rs,rx,co in terms: G.setdefault((rs,rx),[]).append((base+rs*s+rx*q*s,wt*co))
    if R<=0: return 0.
    allv=[x for g in G.values() for x in g]; v=np.array([x[0] for x in allv]); co=np.array([x[1] for x in allv]); m=maxphi(v,co,lam,mu)
    if hs or hq:
        for (rs,rx),g in G.items():
            mv=max(abs(rs+rx*(q-hq)),abs(rs+rx*(q+hq)))*hs+abs(rx)*(s+hs)*hq
            if mv: m+=mv*slope(np.array([x[0] for x in g]),np.array([x[1] for x in g]))
    return R/m if m>0 else float('inf')
# --- the checker
NEED=1+1e-6; EPS=1e-5
def hand(thd,phd,z,w2,d2,d0d,ta):
    C=consts(thd,phd,w2,z,d2); th,ph,al,be=C['th'],C['ph'],C['al'],C['be']; d0=rad(d0d); eta=w2/2-c; etaV=C['a3']/2-c
    assert rad(45)<ph<th<=rad(90) and z>0 and 0<d2<=C['d1'] and C['a3']>0
    assert all(0<p<q for p,q in zip(C['legs1'],(w2/math.sin(th),a/math.sin(th)))) and C['legs1'][0]+C['legs2'][0]<w2/math.sin(th) and C['legs1'][1]+C['legs2'][1]<a/math.sin(th)
    assert be*eta>z and be*eta-d2/2>z and etaV>z,'H, S or V gives less than T'          # used in 1a and 1c
    s1=th-2*math.asin(2*z/(be*math.cos(th/2))); assert s1>ph
    F=c*(1-math.cos(d0))+math.sqrt(1/16-c*c)*math.sin(d0); al1=min(al,(be*eta-z)/F,(etaV-z)/F)
    tT=(1-2*ta)/(2*be+2); A=1-2*al1*tT; assert ta>0 and tT>0 and A>0; e=A*math.sin(d0/2)**2/ta; assert e<1; p_=math.asin(math.sqrt(e))
    left=4*tT*z*d0; right=2*A*c*(d0-math.sin(d0))+2*c*ta*(2*p_-math.sin(2*p_)); assert left>right*(1+1e-6),'short dips: %.6g against %.6g'%(left,right)
    return dict(C,s1=s1,F=F,al1=al1,left=left,right=right,eta=eta,etaV=etaV)
def rectangle(th,w2,n=400000):
    d0=(th-pi/4)/2; ds=math.asin(2*a); assert d0<ds<pi/4 and th-ds>pi/4; h=(ds-d0)/n; d=d0+(np.arange(n)+.5)*h; om=th-d
    low=float(np.min(2*((np.sin(om)-np.cos(om))*a+(np.cos(d)-np.sin(d))*w2)-np.sin(th-2*d)))-(2*math.sqrt(2)*(a+w2)+2)*h/2
    assert low>0,'the rectangle step fails: %.3g'%low; assert math.sin(th-ds)<2*w2 and math.cos(th/2)<2*w2; return low
def covered(F,w,lam,mu,blk,need=NEED,maxcells=20000,mins=rad(.0005),minq=2e-6):
    st=[blk]; low=9e9; n=0
    while st:
        s0,s1,q0,q1=st.pop(); n+=1; assert n<=maxcells,'too many cells'
        hs,hq=(s1-s0)/2,(q1-q0)/2; b=bound(F,w,lam,mu,(s0+s1)/2,(q0+q1)/2,hs,hq)
        if b>need: low=min(low,b); continue
        assert hs>mins or hq>minq,'length %.6f at s = %.4f deg, q = %.4f'%(b,math.degrees((s0+s1)/2),(q0+q1)/2)
        if hq>minq and hq*(s0+s1)/2>hs: m=(q0+q1)/2; st+=[(s0,s1,q0,m),(s0,s1,m,q1)]
        else: m=(s0+s1)/2; st+=[(s0,m,q0,q1),(m,s1,q0,q1)]
    return low,n
def cases(thd,s1d,d0d):
    """(family, s from, s to, two unknowns)"""
    return [('T9i',2*d0d,s1d,0),('HH',2*d0d,thd-45.,0)]+[(n,2*d0d,s1d,0) for n in('HT','VT','VH','VV','S.')]+[('R:'+k,2*d0d,s1d,1) for k in 'HVS']
def cover(B,lo,hi,two,what):
    """the blocks must cover s from lo to hi (and q from 0 to 1): they are cut to that range, must not overlap (but for 1e-12), and their sizes must add up to all of it
    but for 1e-11. Then a point with no block is within 4e-6 of a block (a disc, or a quarter disc in a corner of the range, of no block has area under 1e-11).
    So each row is checked on its block made larger by EPS = 1e-5 on each side (in s, radians, and in q)."""
    B=np.array(B); s0=np.clip(B[:,0],lo,hi); s1=np.clip(B[:,1],lo,hi); q0,q1=(np.clip(B[:,2],0,1),np.clip(B[:,3],0,1)) if two else (np.zeros(len(B)),np.ones(len(B)))
    assert (B[:,1]>B[:,0]).all() and (not two or (B[:,3]>B[:,2]).all()); tot=float(((s1-s0)*(q1-q0)).sum()); assert abs(tot-(hi-lo))<1e-11,'%s: the rows cover %.9f of %.9f'%(what,tot,hi-lo)
    if not two:                                                           # one unknown: an exact chain, with no size argument: each row starts where an earlier one has not ended yet
        o=np.argsort(B[:,0]); assert B[o[0],0]<=lo,'%s: no row at the start'%what; top=B[o[0],1]
        for k in o[1:]: assert B[k,0]<=top,'%s: a gap at s = %.6f deg'%(what,math.degrees(top)); top=max(top,B[k,1])
        assert top>=hi,'%s: no row at the end'%what
    for i in range(len(B)):
        ov=(np.minimum(s1[i],s1[i+1:])-np.maximum(s0[i],s0[i+1:])>1e-12)&(np.minimum(q1[i],q1[i+1:])-np.maximum(q0[i],q0[i+1:])>1e-12); assert not ov.any(),'%s: rows overlap'%what
def check(text,say=True,only=None,sel=None,tables_only=False):
    """only: the families to check. tables_only: the steps by hand are not asked (the fault test uses it, to see that the tables alone refuse a wrong shape). sel: {family: rows}: split into cells only these rows (the cover and the signs are checked for all). Both are for tests."""
    L=[l.split() for l in text.strip().split('\n') if l.strip() and l[0]!='#']; P=L[0]; assert P[0]=='P'; thd,phd,z,w2,d2,d0d,ta=map(float,P[1:8])
    if tables_only: th_=rad(thd); be_=math.sin(rad(phd))/math.sin(th_); H=dict(s1=th_-2*math.asin(2*z/(be_*math.cos(th_/2)))); G=0.
    else: H=hand(thd,phd,z,w2,d2,d0d,ta); G=rectangle(rad(thd),w2)
    fam=Fam(thd,phd,z,w2,d2); s1d=math.degrees(H['s1']); out=[]
    for name,lo,hi,two in cases(thd,s1d,d0d):
        if only and name not in only: continue
        F,names=fam.family(name); R=[l for l in L if l[0]==name]; assert R,'no rows for '+name; B=[]; low=9e9; nc=0
        for (terms,rhs),(nm,free,need) in zip(F,names):                    # each fact: one pair of rates, and a sum that does not change when K is moved
            assert len({(t[1],t[2]) for t in terms})==1 and math.hypot(sum(t[3]*math.cos(t[0]) for t in terms),sum(t[3]*math.sin(t[0]) for t in terms))<1e-12,'%s: the fact %s'%(name,nm)
            assert need==0 or not two
        for l in R:
            s0,s1,q0,q1=map(float,l[1:5]); w=list(map(float,l[7:])); assert len(w)==len(F),'%s: %d weights for %d facts'%(name,len(w),len(F)); assert two or q0==q1==0
            for (nm,free,need),v in zip(names,w): assert free or v>=0,'%s: a negative weight on %s'%(name,nm); assert v==0 or need<=rad(s0),'%s: %s is not true for s = %.3f deg'%(name,nm,s0)
            B.append((rad(s0),rad(s1),q0,q1))
        cover(B,rad(lo),rad(hi),two,name)
        for i,l in enumerate(R):
            if sel is not None and i not in sel.get(name,()): continue
            s0,s1,q0,q1=B[i]; b,n=covered(F,list(map(float,l[7:])),float(l[5]),float(l[6]),(s0-EPS,s1+EPS,q0-EPS*two,q1+EPS*two)); low=min(low,b); nc+=n
        out.append((name,lo,hi,len(R),nc,low))
    if say:
        print("ACCEPTED: th = %s, ph = %s deg, w2 = %s, z = %s, second cut %s deep. First cut legs %.6f, %.6f; second %.6f, %.6f. Area %.7f."%(P[1],P[2],P[4],P[3],P[5],*H['legs1'],*H['legs2'],H['area']))
        print("  short dips up to %s deg: %.6g > %.6g (al' = %.4f). No dip over s1 = %.3f deg. Rectangle step: least slack %.3g."%(2*d0d,H['left'],H['right'],H['al1'],s1d,G))
        for name,lo,hi,n,nc,low in out: print("  table %-4s dips from %.3f to %.3f deg: %5d rows, %7d cells, least length %.5f"%(name,lo,hi,n,nc,low))
    return H,out
if __name__=="__main__":
    check(open(sys.argv[1]).read(),only=sys.argv[2].split(',') if len(sys.argv)>2 else None)
