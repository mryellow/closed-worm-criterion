"""shifts_second.py <table>: a second check of the tables, written apart from shifts.py and twodips.py. Each fact is typed in again here, by its place in the row.
Phi is found by sampling 3,600 directions, from the formula for g. The unknowns are sampled: s every 0.05 deg in a row with one unknown; the middle and the four corners
of a block with two. 20,000 random points test that the blocks cover the range. So it is not rigorous between points. The list of tables is typed in again too."""
import sys,numpy as np
from math import pi,sin,cos,radians,degrees,sqrt
L=[l.split() for l in open(sys.argv[1]) if l.strip() and l[0]!='#']; thd,phd=float(L[0][1]),float(L[0][2]); th,ph=radians(thd),radians(phd); z,w2,d2=map(float,L[0][3:6]); lo0=radians(float(L[0][6]))
A_=1/pi; C_=A_/2; al=sin(th-ph)/sin(th); be=sin(ph)/sin(th); t1=C_*(1+al+be)+z; t2=al*A_+be*w2-d2; a3=t1-d2; N=16
u=np.linspace(0,2*pi,3600,endpoint=False)
def hk(v): t=(u-v)%(2*pi); return (pi-t)*np.sin(t)/(2*pi)          # the kernel of h(v): h(v) = integral of hk(v) dS when the Steiner point of K is the origin
def wk(v): return hk(v)+hk(v+pi)
def ck(k,x,g):
    """kernel (as a function, worked out only when its weight is not 0) and right side of the condition k at the place (x, g)"""
    if k=='T': return (lambda:al*wk(x)+be*wk(x+g*th)+wk(x+g*ph)),2*t1
    if k=='H': return (lambda:wk(x+g*th)),w2
    if k=='V': return (lambda:wk(x+g*ph)),a3
    if k=='S': return (lambda:al*hk(x)+be*hk(x+g*th)+hk(x+g*ph+pi)),t2
    if k=='s': return (lambda:al*hk(x+pi)+be*hk(x+pi+g*th)+hk(x+g*ph)),t2
class Sum:
    def __init__(s,lam,mu,w): s.ph=lam*np.cos(u)+mu*np.sin(u); s.R=0.; s.k=0; s.w=w
    def add(s,sign,phi,rhs,free=False):
        v=s.w[s.k]; assert free or v>=0,'a negative weight at place %d'%s.k; s.k+=1
        if v: s.ph=s.ph+v*sign*phi(); s.R+=v*sign*rhs
        return v
    def first(s,k,x,g):
        for kk in 'THVSs'[:'THVSs'.index(k)]: s.add(-1,*ck(kk,x,g))
        s.add(1,*ck(k,x,g))
def value(name,d,q,lam,mu,w):
    S=Sum(lam,mu,w); S.add(1,lambda:wk(0),A_,True); S.add(1,lambda:wk(d),A_,True); typ,ks=name.split('/')[0].split(':'); out=name.split('/')[1] if '/' in name else '..'
    for k in range(1,16): S.add(-1,lambda:wk(k*d/16),A_)
    if ks[0]!='.': S.first(ks[0],0,1)
    if ks[-1]!='.': S.first(ks[-1],d,-1)
    if typ=='W':
        for k in range(1,9): S.add(1,*ck(ks[0],k*d/8,1)); S.add(1,*ck(ks[1],d-k*d/8,-1))
    if typ=='R':
        x=q*d
        for fr in(.25,.5,.75): S.add(1,*ck(ks[0],fr*x,1)); S.add(1,*ck(ks[2],d-fr*x,-1))
        S.add(1,*ck(ks[0],x,1),True); S.add(1,*ck(ks[1],x,1)); S.add(1,*ck(ks[2],d-x,-1))
    if out[0]!='.': S.first(out[0],d,1)
    if out[1]!='.': S.first(out[1],0,-1)
    kp=(d/N)/sin(d/(2*N)); m0=S.add(-1,lambda:(2*be+2)*sum(wk((2*k+1)*d/(2*N)) for k in range(N)),kp*C_*(2*be+2)*N)
    for k in range(N):
        for sh,cj in((th,be),(-th,be),(ph,1.),(-ph,1.)): v=S.add(-1,lambda:cj*wk((2*k+1)*d/(2*N)+sh),kp*C_*cj); assert v<=m0,'a part of the fact M has more weight than M0'
    assert S.k==len(w),(name,S.k,len(w)); m=S.ph.max(); return S.R/m if m>0 else 9.
rng=np.random.default_rng(5); hi0=th
names=[('E:S.',hi0),('E:TH',hi0),('E:HV',hi0),('E:HH',th-pi/4),('W:TT',hi0),('W:TV',hi0),('W:VV',hi0)]+[('R:'+n,hi0) for n in('THT','TST','THV','TSV','VHT','VST','VHV','VSV')]+[('R:%s/%s.'%(n,o),hi0) for n in('TVT','TVV','VTT','VTV') for o in 'THVS']
tot=0; least=9; ONLY=sys.argv[2].split(',') if len(sys.argv)>2 else None            # a second argument: only these tables (for tests)
for name,hi in names:
    if ONLY and name not in ONLY: continue
    R=[l for l in L if l[0]==name]; assert R,'no rows for '+name; B=np.array([[float(x) for x in l[1:5]] for l in R]); low=9; n=0; lo=lo0
    if name[0]!='R':
        d=lo
        while d<=hi:
            r=[l for l in R if radians(float(l[1]))<=d+1e-12 and d<=radians(float(l[2]))+1e-12]; assert r,'%s: no row for s = %.4f'%(name,degrees(d))
            g=max(value(name,d,0.,float(x[5]),float(x[6]),list(map(float,x[7:]))) for x in r); assert g>1,'%s at %.4f: %.6f'%(name,degrees(d),g); low=min(low,g); n+=1; d+=radians(.05)
    else:
        for l in R:
            s0,s1_,q0,q1=float(l[1]),float(l[2]),float(l[3]),float(l[4]); w=list(map(float,l[7:]))
            for sd,q in(((s0+s1_)/2,(q0+q1)/2),(s0,q0),(s0,q1),(s1_,q0),(s1_,q1)):
                g=value(name,radians(sd),q,float(l[5]),float(l[6]),w); assert g>1,'%s at s %.4f q %.5f: %.6f'%(name,sd,q,g); low=min(low,g); n+=1
        ps=degrees(lo)+(degrees(hi)-degrees(lo))*rng.random(20000); pq=rng.random(20000)
        for i in range(0,20000,500):
            inb=(B[None,:,0]<=ps[i:i+500,None])&(ps[i:i+500,None]<=B[None,:,1])&(B[None,:,2]<=pq[i:i+500,None])&(pq[i:i+500,None]<=B[None,:,3]); assert inb.any(1).all(),'%s: a point with no row'%name
    print("%-9s %5d rows, %6d points, least length %.5f"%(name,len(R),n,low),flush=True); tot+=n; least=min(least,low)
print("all tables: %d points, least length %.5f"%(tot,least))
