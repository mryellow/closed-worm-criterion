"""dips_second.py <table> [step]: a second check of a table of DIPS.md, without the code of dips.py. It tests points of the one unknown, not the parts between them. Needs numpy."""
import sys,numpy as np
from math import pi,sqrt,sin,cos,asin,radians as r,degrees
from multiprocessing import Pool
a=1/pi;b=sqrt(.25-a*a);c=a/2; L=[l.split() for l in open(sys.argv[1]) if l[0]!='#']; H=L[0]; p,z,d0,ta=map(float,H[1:5]); rich='rich' in H; st=float(sys.argv[2]) if len(sys.argv)>2 else .05; C,S=cos(r(p)),sin(r(p)); t=c*(1+C+S)+z
def T(x,g): return [(C,x),(S,x+90),(1,x+g*p)],t
def dip(s):                                  # the dip is [0,s]: h = c at the ends, h <= c between, T all along
    F=[([(1,0)],c),([(1,s)],c)]
    for f in(0,1,.5,.25,.75): F+=[T(f*s,1),T(f*s,-1)]
    F+=[([(-1,1)],-c),([(-1,s-1)],-c),([(-1,s/2)],-c)]+[([(-1,x)],-c if s>=p else None) for x in(p,s-p)]
    if rich:
        for f in(.125,.375,.625,.875): F+=[T(f*s,1),T(f*s,-1)]
    return F,2
def long(s):                                 # the greatest width is over b at 90; the width is a at s, and under a from 0 to s
    F=[([(1,s)],c),T(s,1),T(s,-1)]+[([(1,y)],b/2*sin(r(y))) for y in(50,60,66,70,76,80,86,90,94,98,104,110,116,124,130)]+[([(1,90),(-1,y)],0) for y in(80,85,95,100)]+[([(-1,y)],-c) for y in(0,10,20,s-1)]; return F,1
U=np.radians(np.arange(0,180,.1))
def length(q):
    kind,s,w=q; F,free=(dip if kind=='D' else long)(s); assert len(F)==len(w); R=0;V=[]
    for i,((v,y),x) in enumerate(zip(F,w)):
        if x: assert (x>0 or i<free) and y is not None; R+=x*y; V+=[(x*k,r(u)) for k,u in v]
    X=np.concatenate([U]+[[u+pi/2] for _,u in V]); f=sum(k*np.abs(np.cos(X-u)) for k,u in V).max()+sum(abs(k) for k,_ in V)*r(.1)**2/8; assert R>0; return 4*R/f
if __name__=='__main__':
    m=90-2*degrees(asin(2*sqrt(2)*z/S)); J={'D':[],'B':[]}
    for l in L[1:]: J[l[0]]+=[(l[0],s,list(map(float,l[3:]))) for s in np.r_[np.arange(float(l[1]),float(l[2]),st),float(l[2])]]
    for k,lo,hi in(('D',2*d0,m),('B',degrees(asin(a/b))/2,degrees(asin(a/b)))):
        R=[(float(l[1]),float(l[2])) for l in L[1:] if l[0]==k]; at=lo
        for x,y in R: assert x<=at+1e-9; at=max(at,y)
        assert at>=hi
    tT=(1-2*ta)/(2*S+2);A=1-2*C*tT; d=np.radians(np.linspace(.01,d0,2000))      # short dips: the loss against the gain, for every slope kappa on a grid
    K=np.r_[np.linspace(0,3,6001)]; worst=max((2*A*c*(x-sin(x))+2*c*np.max(A*K*(1-cos(x))-2*ta*(K-np.arctan(K)))-4*tT*z*x)/x for x in d[::20])
    with Pool(4) as q: v={k:min(q.map(length,J[k],50)) for k in J}
    D=c*C+(b-c)*S-c-z; print('p %g z %g area %.7f; one dip %.5f, long curves %.5f, short dips: worst balance %.2e (must be < 0), longest dip %.3f'%(p,z,a*b-D*D/(2*S*C),v['D'],v['B'],worst,m)); sys.exit(not(min(v.values())>1 and worst<0))
