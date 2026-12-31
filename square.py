"""square.py [square.txt square.gz]: checks SQUARE.md: the rectangle a x b, a = 1/pi, b = sqrt(1/4 - 1/pi^2), with two opposite corners cut at 45 deg. Plain double precision, margin 1e-6. Needs numpy.
Shape 1: the first cut as deep as the circle allows. Shape 2: the least area. In both the second cut is as deep as the square of side 1/4 allows.
1. The square is exactly tight, and a second cut deeper by 1e-6 stops it.  2. The conditions on the constants that the proof by hand uses.
3. The tables for long curves, rigorous between grid points. After '@ shape', the rows 'case B0 B1 lam mu w1 w2 ..' (deg). The facts: w(90) >= b; w(B) = a; and at the turn B, mirror image: T (both trios >= t1), V (w(B - 45) >= a3) or S (a trio >= t2).
4. Shape 2 only: the tree in square.gz for a curve that the second cut stops at the turn 0 while w(0) <= a and w(0) + w(90) <= 2a. No unknown. 'B x g': a branch at the turn x and the sign g, with the kinds W T V S s. 'L lam mu i:w ..': a leaf."""
import sys,math,gzip,numpy as np
from twodips import maxphi,slope
pi=math.pi; rad=math.radians; q2=math.sqrt(2); a=1/pi; c=a/2; b=math.sqrt(.25-a*a); NEED=1+1e-6; B0,B1=22.18,55.65; X0=math.radians(12.985); XW=math.asin(16/pi**2-1)/2
def legs(n):
    if n==1: m=(4+2*q2)/pi; x=math.acos((2*m+math.sqrt(5-m*m))/5); return a+b-(2+q2)*c,math.sin(x)/4,x
    k=math.sqrt(1/32-1/(4*pi*pi)); return b-c-k,c-k,XW
def consts(r,s,x): return dict(r=r,s=s,x=x,t1=(a+b-r)/q2,t2=(a+b-s)/q2,a3=(a+b-r-s)/q2,area=a*b-r*r/2-s*s/2)
def square_room(C,y):
    """room of the square of side 1/4 at the turns y; no copy when it is under 0. It has a centre, so its two trios are equal"""
    f=lambda z:(np.abs(np.cos(z))+np.abs(np.sin(z)))/4; w=[f(y+j*pi/4) for j in(0,2,1,-1)]; t=(w[0]+w[1])/(2*q2)
    return np.minimum(np.minimum(a-w[0],b-w[1]),np.maximum(*(np.minimum(C['a3']-z,C['t1']-t-z/2) for z in w[2:])))
def constants(C):
    y=np.append(np.linspace(-pi/4,pi/4,100001),[C['x'],-C['x']]); g=float(square_room(C,y).max()); assert abs(g)<1e-12,'the square is not exactly tight: room %.2e'%g
    assert square_room(consts(C['r'],C['s']+1e-6,0),y).max()<0,'a deeper second cut must stop the square at all turns'
    z,v=C['t1']-c*(1+q2),C['a3']/2-c; assert z>=-1e-15,'the circle must fit'; assert v>0 and v>=z-1e-12 and C['t2']>C['t1'],'the order of the limits'
    x=C['x']; l=1/math.tan(x)-2; assert l>0; R=C['t1']+l*C['a3']/2; u=np.linspace(0,pi/2,100001); k=lambda t:(np.abs(np.cos(t))+np.abs(np.sin(t)))/8; G=float((q2*k(u)+(1+l)*k(u+pi/4)).max()); assert G<=R+1e-12 and abs(R-q2/8/math.sin(x))<1e-12,'the bound for one turn'
    return z,v
def wd(x,r=0.,co=1.): return [(x,r,co),(x+pi,r,co)]
def trio(x,g,e,r=0.,co=1.): return [(x+e*pi,r,co/q2),(x+e*pi+g*pi/2,r,co/q2),(x+(e+1)*pi+g*pi/4,r,co)]      # (h(x) + h(x + 90 g))/sqrt2 + h(x + 45 g + 180), or the same at x + 180
def kind(C,k,x,g,r=0.): return {'W':[(wd(x,r),a)],'T':[(trio(x,g,0,r),C['t1']),(trio(x,g,1,r),C['t1'])],'V':[(wd(x+g*pi/4,r),C['a3'])],'S':[(trio(x,g,0,r),C['t2'])],'s':[(trio(x,g,1,r),C['t2'])]}[k]
def bound(F,W,lam,mu,B=0.,hw=0.):
    """least |K| for all turns within hw of B: Phi is exact at B, and the terms that turn with B move it by at most their slope times hw"""
    for t,_ in F: assert math.hypot(sum(q*math.cos(x) for x,_,q in t),sum(q*math.sin(x) for x,_,q in t))<1e-12,'a fact that changes when K is moved'
    R=sum(v*f[1] for f,v in zip(F,W)); T=np.array([(x,r,v*q) for f,v in zip(F,W) for x,r,q in f[0] if v]); v=T[:,0]+T[:,1]*B; m=maxphi(v,T[:,2],lam,mu)
    if hw: i=T[:,1]!=0; m+=hw*slope(v[i],T[i,2])
    return R/m
def table(C,L):
    out={}
    for k in 'TVS':
        F=[(wd(pi/2),b),(wd(0.,1.),a)]+kind(C,k,0.,-1,1.); at=B0; low=9.; n=0; rows=[[float(y) for y in l.split()[1:]] for l in L if l[0]==k]
        for u,v,lam,mu,*W in rows:
            assert u<=at<v,'a gap at %.3f in %s'%(at,k); assert len(W)==len(F) and all(math.isfinite(x) and (x>=0 or i==1) for i,x in enumerate(W)),'a wrong sign'; at=v; N=math.ceil((v-u)/.01); h=(v-u)/N
            for i in range(N):
                B=u+(i+.5)*h; z=bound(F,W,lam,mu,rad(B),rad(h/2)*(1+1e-9)); assert z>NEED,'length %.6f in %s at B = %.3f'%(z,k,B); low=min(low,z); n+=1
        assert at>=B1,'the rows of %s end at %.3f'%(k,at); out[k]=(len(rows),n,low)
    return out
def tree(C,text):
    root=[(trio(0.,1,0),C['t2']),(wd(0.,0.,-1.),-a),(wd(0.,0.,-1.)+wd(pi/2,0.,-1.),-2*a)]; it=iter(text.split('\n')); st=[(root,0)]; n=deep=0; low=9.
    while st:
        F,d=st.pop(); l=next(it,'').split(); assert l,'the file ends inside the tree'
        if l[0]=='B': x,g=rad(int(l[1])),int(l[2]); assert g in(1,-1); st+=[(F+kind(C,k,x,g),d+1) for k in 'sSVTW']; continue
        assert l[0]=='L'; W=[0.]*len(F)
        for y in l[3:]: i,w=y.split(':'); assert W[int(i)]==0 and float(w)>=0 and math.isfinite(float(w)); W[int(i)]=float(w)
        z=bound(F,W,float(l[1]),float(l[2])); assert z>NEED,'length %.7f in leaf %d'%(z,n+1); low=min(low,z); n+=1; deep=max(deep,d)
    assert not next(it,'').strip(),'lines left over'; return n,deep,low
def split(text):
    S={}
    for l in text.split('\n'):
        if l.strip() and l[0]!='#':
            if l[0]=='@': L=S[int(l[1:])]=[]
            else: L.append(l)
    return S
def check(n,C,L,T=None,say=True):
    z,v=constants(C); R=table(C,L); S=b-a-C['s']>=0; D=None
    if not S: assert T,'the second cut is over b - a, so the tree is needed'; D=tree(C,T)
    if say:
        print("shape %d: legs %.10f and %.10f, area %.9f. The square is tight at %.6f deg. z = %.6f, v = %.6f"%(n,C['r'],C['s'],C['area'],math.degrees(C['x']),z,v)); print("  long curves: "+"; ".join("%s %d rows, %d parts, least length %.5f"%(k,*R[k]) for k in R))
        print("  the second cut stops a curve only where p > 0" if S else "  the tree: %d leaves, at most %d deep, least length %.6f"%D)
if __name__=="__main__":
    A=sys.argv[1:] or ['square.txt','square.gz']; S=split(open(A[0]).read()); T=gzip.open(A[1],'rt').read()
    for n in(1,2): check(n,consts(*legs(n)),S[n],T)
    print("ACCEPTED")
