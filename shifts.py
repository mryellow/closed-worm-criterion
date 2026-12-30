"""shifts.py <table>: every step of SHIFTS.md that a computer does, for the shape with two cuts and the fact M. Plain double precision; a margin of 1e-6 is asked for.
The tables are checked rigorously between grid points: a block of a row is split into cells until, in each cell, the exact greatest value of Phi at the middle plus the
most that Phi can change inside the cell (slope bound, Row.bound) still gives a length over 1.

The facts about the chosen dip [0, s] of the width w, for the shape with two cuts. No centre: h is the support function on 360 deg, w(v) = h(v) + h(v+180).
A fact is (name, terms, rhs, typ). It says  sum co * h(angle) >= rhs  (typ 'ge'; '=' for typ 'eq'), with angle = base + rs*s + rx*x, x = q*s the second unknown.
The conditions at a place (x, g), all in the weak form, in the order T H V S s:
  T: al w(x) + be w(x+g th) + w(x+g ph) >= 2 t1      H: w(x+g th) >= w2      V: w(x+g ph) >= a3
  S: trio(x,g) >= t2      s: trio(x+180,g) >= t2      with trio(x,g) = al h(x) + be h(x+g th) + h(x+g ph+180)
The fact M (typ 'M0' and 'Mp'), with n = NM parts of the dip, midpoints m_k, the four shifts j = +th, -th, +ph, -ph with c_j = be, be, 1, 1, and kap(s) = (s/n)/sin(s/(2n)):
  M0:    - (2be+2) sum_k w(m_k)                >=  - kap(s) c (2be+2) n
  Mp k,j: - c_j w(m_k + j)                     >=  - kap(s) c c_j          (not true alone: only with a weight at most that of M0)
Its right side grows (in size) with s, so on a cell it is taken at the top of the cell."""
import sys,math,numpy as np
from twodips import pi,TWO,a,c,rad,gker,maxphi,slope,argmax,consts
ORDER='THVSs'; NM=16; ND=16
def kap(s): return (s/NM)/math.sin(s/(2*NM))
class Fam3:
    def __init__(o,thd,phd,z,w2,d2):
        C=consts(thd,phd,w2,z,d2); o.C=C; o.th,o.ph,o.al,o.be,o.t1,o.t2,o.w2,o.a3=C['th'],C['ph'],C['al'],C['be'],C['t1'],C['t2'],w2,C['a3']
    def w(o,base,r,co=1.): return [(base,r[0],r[1],co),(base+pi,r[0],r[1],co)]
    def cond(o,k,r,g,sg=1.):
        """(terms, rhs) of the condition k at the place with rates r and sign g; sg = -1: the condition fails (weakly)"""
        if k=='T': t,rhs=o.w(0,r,o.al)+o.w(g*o.th,r,o.be)+o.w(g*o.ph,r),2*o.t1
        elif k=='H': t,rhs=o.w(g*o.th,r),o.w2
        elif k=='V': t,rhs=o.w(g*o.ph,r),o.a3
        else:
            b=0. if k=='S' else pi; t,rhs=[(b,r[0],r[1],o.al),(b+g*o.th,r[0],r[1],o.be),(b+g*o.ph+pi,r[0],r[1],1.)],o.t2
        return [(x[0],x[1],x[2],sg*x[3]) for x in t],sg*rhs
    def first(o,L,k,r,g,nm):
        """k is the first condition in the order that holds at the place: it holds and those before it fail"""
        for kk in ORDER[:ORDER.index(k)]: L.append(("n%s%s"%(kk,nm),)+o.cond(kk,r,g,-1.)+('ge',))
        L.append((k+nm,)+o.cond(k,r,g)+('ge',))
    def family(o,name):
        """E:ab  the first conditions a at (0,+) and b at (s,-)  ('.' = nothing)                                       one unknown
           W:ab  a holds on the whole dip with +, b with -, and they are the first conditions at (0,+) and (s,-)       one unknown
           R:abc a first at (0,+) and on [0,x] with +, equal at x; b at (x,+); c first at (s,-) and on [s-x,s] with -  two unknowns
           then /op: o is the first condition at (s,+), p at (0,-)  ('.' = nothing)."""
        base,_,outer=name.partition('/'); typ,ks=base.split(':'); L=[("w(0)=a",o.w(0,(0,0)),a,'eq'),("w(s)=a",o.w(0,(1,0)),a,'eq')]
        for k in range(1,ND): L.append(("w(%ds/%d)<=a"%(k,ND),o.w(0,(k/ND,0),-1.),-a,'ge'))
        if ks[0]!='.': o.first(L,ks[0],(0,0),1,"+(0)")
        if ks[-1]!='.': o.first(L,ks[-1],(1,0),-1,"-(s)")
        if typ=='W':
            for k in range(1,9): L.append(("%s+(%ds/8)"%(ks[0],k),)+o.cond(ks[0],(k/8,0),1)+('ge',)); L.append(("%s-(%ds/8)"%(ks[1],8-k),)+o.cond(ks[1],(1-k/8,0),-1)+('ge',))
        if typ=='R':
            for fr in(.25,.5,.75): L.append(("%s+(%gx)"%(ks[0],fr),)+o.cond(ks[0],(0,fr),1)+('ge',)); L.append(("%s-(s-%gx)"%(ks[2],fr),)+o.cond(ks[2],(1,-fr),-1)+('ge',))
            L.append(("%s+(x)="%ks[0],)+o.cond(ks[0],(0,1),1)+('eq',)); L.append(("%s+(x)"%ks[1],)+o.cond(ks[1],(0,1),1)+('ge',)); L.append(("%s-(s-x)"%ks[2],)+o.cond(ks[2],(1,-1),-1)+('ge',))
        if outer and outer[0]!='.': o.first(L,outer[0],(1,0),1,"+(s)")
        if outer and outer[1]!='.': o.first(L,outer[1],(0,0),-1,"-(0)")
        t=[]
        for k in range(NM): t+=o.w(0,((2*k+1)/(2*NM),0),-(2*o.be+2))
        L.append(("M0",t,-c*(2*o.be+2)*NM,'M0'))
        for k in range(NM):
            for jn,sh,cj in(("+th",o.th,o.be),("-th",-o.th,o.be),("+ph",o.ph,1.),("-ph",-o.ph,1.)): L.append(("M%d%s"%(k,jn),o.w(sh,((2*k+1)/(2*NM),0),-cj),-c*cj,'Mp'))
        return L
class Row:
    """a row of weights, made ready for many cells"""
    def __init__(o,F,w,lam,mu):
        o.lam,o.mu=lam,mu; T=[]; o.Rc=0.; o.Rm=0.
        for (nm,terms,rhs,typ),wt in zip(F,w):
            if wt==0: continue
            if typ in('M0','Mp'): o.Rm+=wt*rhs
            else: o.Rc+=wt*rhs
            T+=[(b,rs,rx,wt*co) for b,rs,rx,co in terms]
        T=np.array(T).reshape(-1,4); o.b,o.rs,o.rx,o.co=T[:,0],T[:,1],T[:,2],T[:,3]; o.rates=sorted({(float(x),float(y)) for x,y in zip(o.rs,o.rx)}); o.idx=[np.where((o.rs==x)&(o.rx==y))[0] for x,y in o.rates]
    def bound(o,s,q,hs=0.,hq=0.):
        """least |K| that the row gives for the dip length within hs of s and x = q's with q' within hq of q. Rigorous: the exact greatest Phi at (s, q), plus, for each pair
        of rates, the slope of that part times the most its angles can move; the right side of the fact M at the top of the cell."""
        R=o.Rc+o.Rm*kap(s+hs)
        if R<=0 or len(o.b)==0: return 0.
        v=o.b+o.rs*s+o.rx*q*s; m=maxphi(v,o.co,o.lam,o.mu)
        if hs or hq:
            for (rs,rx),ix in zip(o.rates,o.idx):
                mv=max(abs(rs+rx*(q-hq)),abs(rs+rx*(q+hq)))*hs+abs(rx)*(s+hs)*hq
                if mv: m+=mv*slope(v[ix],o.co[ix])
        return R/m if m>0 else float('inf')
NEED=1+1e-6; EPS=1e-5; K0=math.sqrt(1/16-c*c)
def Dmean(d): return (c*(d-math.sin(d))+K0*(1-math.cos(d)))/d            # the greatest mean depth of a dip of half length d
def hand(thd,phd,z,w2,d2):
    C=consts(thd,phd,w2,z,d2); th,ph,al,be=C['th'],C['ph'],C['al'],C['be']; eta=w2/2-c; etaV=C['a3']/2-c; zS=be*eta-d2/2
    assert rad(45)<ph<th<=rad(90) and z>0 and 0<d2<=C['d1'] and C['a3']>0
    assert all(0<p<q for p,q in zip(C['legs1'],(w2/math.sin(th),a/math.sin(th)))) and C['legs1'][0]+C['legs2'][0]<w2/math.sin(th) and C['legs1'][1]+C['legs2'][1]<a/math.sin(th)
    assert a<C['a3']<w2,'step 0'
    m=min(z,be*eta,etaV,zS); assert m>0,'a condition gives nothing: z %.5f, H %.5f, V %.5f, S %.5f'%(z,be*eta,etaV,zS)       # steps 2a and 2b
    need=m/(be+1); lo,hi=1e-6,rad(45); assert Dmean(lo)<need<Dmean(hi)
    g=np.linspace(lo,hi,20001); assert (np.diff([Dmean(x) for x in g])>0).all()                                             # D grows (also clear by hand)
    for _ in range(80):
        mid=(lo+hi)/2
        if Dmean(mid)<need: lo=mid
        else: hi=mid
    s0=2*lo*(1-1e-9); assert Dmean(s0/2)<need
    return dict(C,m=m,s0=s0,eta=eta,etaV=etaV,zS=zS)
def rectangle(th,w2,n=400000):
    d0=(th-pi/4)/2; ds=math.asin(2*a); assert d0<ds<pi/4 and th-ds>pi/4; h=(ds-d0)/n; d=d0+(np.arange(n)+.5)*h; om=th-d
    low=float(np.min(2*((np.sin(om)-np.cos(om))*a+(np.cos(d)-np.sin(d))*w2)-np.sin(th-2*d)))-(2*math.sqrt(2)*(a+w2)+2)*h/2
    assert low>0,'the rectangle step fails: %.3g'%low; assert math.sin(th-ds)<2*w2 and math.cos(th/2)<2*w2; return low
def covered(row,blk,need=NEED,maxcells=40000,mins=rad(.0005),minq=2e-6):
    st=[blk]; low=9e9; n=0
    while st:
        s0,s1,q0,q1=st.pop(); n+=1; assert n<=maxcells,'too many cells'
        hs,hq=(s1-s0)/2,(q1-q0)/2; b=row.bound((s0+s1)/2,(q0+q1)/2,hs,hq)
        if b>need: low=min(low,b); continue
        assert hs>mins or hq>minq,'length %.6f at s = %.4f deg, q = %.4f'%(b,math.degrees((s0+s1)/2),(q0+q1)/2)
        if hq>minq and hq*(s0+s1)/2>hs: m=(q0+q1)/2; st+=[(s0,s1,q0,m),(s0,s1,m,q1)]
        else: m=(s0+s1)/2; st+=[(s0,m,q0,q1),(m,s1,q0,q1)]
    return low,n
def cases(thd,s0d):
    """(family, s from, s to, two unknowns): the flat list of SHIFTS.md"""
    L=[('E:S.',s0d,thd,0),('E:TH',s0d,thd,0),('E:HV',s0d,thd,0),('E:HH',s0d,thd-45.,0),('W:TT',s0d,thd,0),('W:TV',s0d,thd,0),('W:VV',s0d,thd,0)]
    L+=[('R:'+n,s0d,thd,1) for n in('THT','TST','THV','TSV','VHT','VST','VHV','VSV')]
    return L+[('R:%s/%s.'%(n,o),s0d,thd,1) for n in('TVT','TVV','VTT','VTV') for o in 'THVS']
def cover(B,lo,hi,two,what):
    """the blocks must cover s from lo to hi (and q from 0 to 1): they are cut to that range, must not overlap (but for 1e-12), and their sizes must add up to all of it
    but for 1e-11. Then a point with no block is within 4e-6 of a block (a disc, or a quarter disc in a corner of the range, of no block has area under 1e-11).
    So each row is checked on its block made larger by EPS = 1e-5 on each side (in s, radians, and in q)."""
    B=np.array(B); s0=np.clip(B[:,0],lo,hi); s1=np.clip(B[:,1],lo,hi); q0,q1=(np.clip(B[:,2],0,1),np.clip(B[:,3],0,1)) if two else (np.zeros(len(B)),np.ones(len(B)))
    assert (B[:,1]>B[:,0]).all() and (not two or (B[:,3]>B[:,2]).all()); tot=float(((s1-s0)*(q1-q0)).sum()); assert abs(tot-(hi-lo))<1e-11,'%s: the rows cover %.9f of %.9f'%(what,tot,hi-lo)
    if not two:                                                           # one unknown: an exact chain, with no size argument
        o=np.argsort(B[:,0]); assert B[o[0],0]<=lo,'%s: no row at the start'%what; top=B[o[0],1]
        for k in o[1:]: assert B[k,0]<=top,'%s: a gap at s = %.6f deg'%(what,math.degrees(top)); top=max(top,B[k,1])
        assert top>=hi,'%s: no row at the end'%what
    for i in range(len(B)):
        ov=(np.minimum(s1[i],s1[i+1:])-np.maximum(s0[i],s0[i+1:])>1e-12)&(np.minimum(q1[i],q1[i+1:])-np.maximum(q0[i],q0[i+1:])>1e-12); assert not ov.any(),'%s: rows overlap'%what
def facts_ok(F,name):
    """each fact: for each pair of rates, a sum that does not change when K is moved; one M0; the types are known"""
    assert sum(f[3]=='M0' for f in F)==1
    for nm,terms,rhs,typ in F:
        assert typ in('ge','eq','M0','Mp')
        for r in {(t[1],t[2]) for t in terms}:
            g=[t for t in terms if (t[1],t[2])==r]; assert math.hypot(sum(t[3]*math.cos(t[0]) for t in g),sum(t[3]*math.sin(t[0]) for t in g))<1e-12,'%s: the fact %s'%(name,nm)
def check(text,say=True,only=None,sel=None,tables_only=False):
    """only: the families to check. tables_only: the steps by hand are not asked (the fault test uses it, to see that the tables alone refuse a wrong shape).
    sel: {family: rows}: split into cells only these rows (the cover and the signs are checked for all). Both are for tests."""
    L=[l.split() for l in text.strip().split('\n') if l.strip() and l[0]!='#']; P=L[0]; assert P[0]=='P'; thd,phd,z,w2,d2,s0d=map(float,P[1:7])
    if tables_only: H=dict(s0=rad(s0d)); G=0.
    else: H=hand(thd,phd,z,w2,d2); G=rectangle(rad(thd),w2); assert rad(s0d)<=H['s0'],'the tables start at %.4f deg, the step by hand gives only %.4f'%(s0d,math.degrees(H['s0']))
    fam=Fam3(thd,phd,z,w2,d2); out=[]
    for name,lo,hi,two in cases(thd,s0d):
        if only and name not in only: continue
        F=fam.family(name); facts_ok(F,name); R=[l for l in L if l[0]==name]; assert R,'no rows for '+name; B=[]; low=9e9; nc=0; i0=next(i for i,f in enumerate(F) if f[3]=='M0')
        for l in R:
            s0,s1,q0,q1=map(float,l[1:5]); w=list(map(float,l[7:])); assert len(w)==len(F),'%s: %d weights for %d facts'%(name,len(w),len(F)); assert two or q0==q1==0
            for (nm,terms,rhs,typ),v in zip(F,w):
                assert typ=='eq' or v>=0,'%s: a negative weight on %s'%(name,nm); assert typ!='Mp' or v<=w[i0],'%s: the part %s of the fact M has more weight than M0'%(name,nm)
            B.append((rad(s0),rad(s1),q0,q1))
        cover(B,rad(lo),rad(hi),two,name)
        for i,l in enumerate(R):
            if sel is not None and i not in sel.get(name,()): continue
            s0,s1,q0,q1=B[i]; b,n=covered(Row(F,list(map(float,l[7:])),float(l[5]),float(l[6])),(s0-EPS,s1+EPS,q0-EPS*two,q1+EPS*two)); low=min(low,b); nc+=n
        out.append((name,lo,hi,len(R),nc,low))
    if say:
        if not tables_only:
            print("ACCEPTED: th = %s, ph = %s deg, w2 = %s, z = %s, second cut %s deep. First cut legs %.6f, %.6f; second %.6f, %.6f. Area %.7f."%(P[1],P[2],P[4],P[3],P[5],*H['legs1'],*H['legs2'],H['area']))
            print("  by hand: each condition gives over m = %.5f (z %.5f, H %.5f, V %.5f, S %.5f); no dip under s0 = %.4f deg (tables from %s); none from th on. Rectangle step: least slack %.3g."%(H['m'],z,H['be']*H['eta'],H['etaV'],H['zS'],math.degrees(H['s0']),P[6],G))
        for name,lo,hi,n,nc,low in out: print("  table %-9s dips from %.3f to %.3f deg: %5d rows, %7d cells, least length %.5f"%(name,lo,hi,n,nc,low),flush=True)
        print("  in all %d tables, %d rows, %d cells, least length %.5f"%(len(out),sum(o[3] for o in out),sum(o[4] for o in out),min(o[5] for o in out)))
    return H,out
if __name__=="__main__": check(open(sys.argv[1]).read(),only=sys.argv[2].split(',') if len(sys.argv)>2 else None)
