"""pairs.py [n]: which pairs (side, cut) have no ripple that beats the circle? For PAIRS.md. Floating point, not a proof. Needs numpy and scipy.
Normals at 0 (the strip 1/pi wide), side = 180 t/n and cut = 180 k/n degrees. All pairs up to n (default 15), about 30 s with 4 processes."""
import sys,math,numpy as np
from math import gcd,sin,cos,pi,tan,radians as rad
from multiprocessing import Pool
a=1/pi; c=a/2; X=np.radians(np.arange(0,180,.05)); S=np.r_[0,np.linspace(.002,.25,120)]
def weights(th,ph): return sin(th-ph)/sin(th),sin(ph)/sin(th)
def least(q):                                  # least sum of f over the n places, |f| <= 1, where f >= 0 or both cut inequalities hold at each place
    from scipy.optimize import milp,LinearConstraint,Bounds
    n,t,k=q; al,be=weights(pi*t/n,pi*k/n); A=[];lo=[]
    for i in range(n):
        r=np.zeros(2*n); r[i]=1; r[n+i]=-1; A.append(r); lo.append(-1)
        for d in(1,-1): r=np.zeros(2*n); r[i]+=al; r[(i+d*t)%n]+=be; r[(i+d*k)%n]+=1; r[n+i]=al+be+1; A.append(r); lo.append(0)
    R=milp(np.r_[np.ones(n),np.zeros(n)],constraints=LinearConstraint(np.array(A),lo,np.inf),integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(np.r_[-np.ones(n),np.zeros(n)],np.ones(2*n)),options=dict(time_limit=10))
    return R.fun,R.status
def ripple(n,A,C):                             # the rule of PAIRS.md: some q puts qA and qC near half a turn
    d=sin(pi*(n-A-C)/2/n)/cos(pi*(A-C)/2/n); return 4*min(max(abs((q*A/n)%1-.5),abs((q*C/n)%1-.5)) for q in range(1,2*n))<1-d-1e-12
def need(th,ph):                               # least b that holds every rectangle of perimeter 1, with the cut touching the circle
    al,be=weights(th,ph); best=0
    for s in S:
        h=lambda x:(.5-s)/2*np.abs(np.cos(x))+s/2*np.abs(np.sin(x)); ok=(2*h(X)<=a+1e-6)&(al*h(X)+be*h(X+th)+h(X+ph)<=c*(1+al+be)+1e-6)
        if not ok.any(): return None
        best=max(best,2*h(X+th)[ok].min())
    return best
def area(th,ph,b): al,be=weights(th,ph); D=al*a+be*b-c*(1+al+be); return a*b/sin(th)-(D*D/2*(1/tan(ph)+1/tan(th-ph)) if D>0 else 0)
if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 15; J=[(n,n-C,A) for n in range(3,N+1) for A in range(1,n) for C in range(A,n-A) if gcd(gcd(A,C),n)==1]
    with Pool(4) as p: R=p.map(least,J,4)
    T=[q for q,(v,s) in zip(J,R) if v>-1e-4 and s==0]; wrong=[q for q in T if ripple(q[0],q[2],q[0]-q[1])]; miss=sum(v<=-1e-4 and not ripple(q[0],q[2],q[0]-q[1]) for q,(v,s) in zip(J,R))
    print('%d pairs up to order, %d with no ripple. The rule is wrong on %d of these, and misses %d of the others'%(len(J),len(T),len(wrong),miss)); out=[]
    for n,t,k in T:
        for A,C in {(k,n-t),(n-t,k)}:
            th,ph=pi*(n-C)/n,pi*A/n
            if 80<=math.degrees(th)<=100: b=need(th,ph); out.append((area(th,ph,b) if b else 9,math.degrees(th),math.degrees(ph),b))
    for o in sorted(out): print('area %.6f  side %6.2f  cut %5.2f  b %.5f'%o)
