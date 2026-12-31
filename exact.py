"""exact.py <tables>: checks ONEDIP.md: a x b with one corner cut at p and the allowance z(p) of ARCS.md exactly is a cover. Needs only Python.
File: 'P p half-dip theta_a sa sb', then rows 'D' and 'B' as in onedip.py. Dips from sa to sb (deg) have the closed-form weights of seven.py. The rows D cover the dips below sa and above sb.
The tables are checked at z(p) - 1e-9, which is a weaker fact, so the rounding of z(p) does no harm. Double precision; the closed forms are checked on a grid of 0.002 deg in the dip."""
import sys
from onedip import *
from onedip import facts,rows
from dips import long_facts,hand
import seven
STEP=.002; DOWN=1e-9
def psi_pieces(N,W):
    """Psi on 0..90 deg is K + A cos + B sin between its breaks: (from, to, K, the greatest Psi - 2M)"""
    p,sg,e1,e2,e3=(N[k] for k in('p','sg','e1','e2','e3')); q=pi/2; Psi=seven.build(N,W)[4]; M=W['M']; C,S=math.cos(p),math.sin(p); out=[]
    br=sorted({0,q,e3,e2,e1,q-e1,q-e2,q-e3,p-e1,p-e2,p-e3,p,sg,q-sg,p-sg}); assert br[0]==0 and br[-1]==q
    dens=lambda x:M/S*(-e1<x<-e2)+M/C*(-e3<x<0)
    for u,v in zip(br,br[1:]):
        if v-u<1e-12: continue
        m=(u+v)/2; K=2*sum(C*(dens(n)+dens(n-pi))+S*(dens(n-q)+dens(n+q))+dens(n-p)+dens(n-p-pi) for n in(m,-m)); f=Psi(m)-K; g=(Psi(m+(v-u)*.4)-Psi(m-(v-u)*.4))/(2*math.sin((v-u)*.4)); t=math.atan2(g,f)
        top=max(K+f*math.cos(y)+g*math.sin(y) for y in(u-m,v-m)); top=max(top,K+math.hypot(f,g)) if u-m<=t<=v-m else top; out.append((u,v,K,top-2*M))
    return out
def closed(p,sa,sb,say):
    """the dips from sa to sb: for each, the weights are right and give z <= z(p)"""
    form,N0=seven.worst(p); assert form=='B' and rad(sa)<2*N0['sg']<rad(sb); z=N0['z']; n=math.ceil((sb-sa)/STEP); gap=9.; jump=0.; last=None; over=-9.; low=9.
    for i in range(n+1):
        N=seven.curve(p,rad(sa+(sb-sa)*i/n)/2); assert N; W=seven.weights(N); M,e1,e2,e3=W['M'],N['e1'],N['e2'],N['e3']; low=min(low,M,W['l0'],e1-e2,e2-e3,e3,N['sg']-e1); g=9.; assert abs(W['zdual']-N['z'])<1e-12
        for u,v,K,top in psi_pieces(N,W):
            arc=[(0,e3),(pi/2-e1,pi/2-e2)]
            if (u,v) in arc: assert abs(K-2*M)<1e-12 and abs(top)<1e-12,'Psi is not 2M on an arc'
            elif any(abs(u-y)<1e-12 or abs(v-x)<1e-12 for x,y in arc): assert 0<=K+1e-15 and K<2*M*(1-1e-6) and top<1e-12,'the piece beside an arc'       # Psi = K + (2M - K) cos(distance to the arc), by hand
            else: g=min(g,-top)
        jump=max(jump,abs(g-last) if last is not None else 0); last=g; gap=min(gap,g); over=max(over,W['zdual']-z)
    assert low>1e-3,'a weight or a stretch is not over 0'; assert gap>20*jump and gap>1e-3,'Psi is over 2M, or the grid is too coarse'; assert over<1e-13,'z(p) is not the greatest value'
    return z,N0,gap,jump
def check(text,say=True,only=None):
    P,L=read(text); assert P[0]=='P'; p,d0,ta,sa,sb=rad(float(P[1])),rad(float(P[2])),*map(float,P[3:6]); form,N0=seven.worst(p); assert form=='B'; z=N0['z']; y=z-DOWN; H=hand(p,y,d0,ta); F,N=facts(p,y); G,Q=long_facts(p,y); D,E,B=[],[],[]
    for l in L:
        u,v=rad(float(l[1])),rad(float(l[2]))
        if l[0]=='D': w=[0.]*len(F); [w.__setitem__(int(q.split(':')[0]),float(q.split(':')[1])) for q in l[3:]]; (D if u<rad(sa) else E).append((u,v,w))
        else: assert l[0]=='B'; B.append((u,v,list(map(float,l[3:]))))
    k=lambda n:None if only is None else only-n
    d=rows(F,N,D,2*d0,rad(sa),'one dip',k(0)); e=rows(F,N,E,rad(sb),H['s1'],'one dip',k(len(D))); g=rows(G,Q,B,H['top']/2,H['top']+1e-9,'long curves',k(len(D)+len(E))); 
    if only is not None: return H
    z1,_,gap,jump=closed(p,sa,sb,say); assert z1==z; m=min(seven.check(N0,seven.weights(N0),4000).values()); assert m>-1e-12,'the curve that needs z(p)'
    if say: print("ACCEPTED: p = %s deg, z(p) = %.10f, area %.9f. Short dips up to %g deg. Closed form from %g to %g deg: least gap of Psi %.4f, at most %.1e from step to step. Tables: %d + %d rows, least length %.6f; long curves %d rows, %.6f. The curve that needs z(p): worst condition %.0e"%(P[1],z,seven.area(p,z),2*float(P[2]),sa,sb,gap,jump,d[0],e[0],min(d[2],e[2]),g[0],g[2],m))
    return H
if __name__=="__main__":
    for f in sys.argv[1:]: check(open(f).read())
