"""onedip_make.py <p deg> <z> <out>: makes a table for onedip.py by linear programs. Needs numpy and scipy. Under a minute. Nothing here is trusted."""
import sys,numpy as np
from scipy.optimize import linprog
from onedip import *
from dips import long_facts
def best_dip(p,z):
    """the longest short dip that pays for itself, a little less, and its theta_a"""
    b_=(0,0)
    for ta in np.arange(.04,.2,.004):
        for d in np.arange(8,16,.05):
            try: hand(p,z,rad(d),ta)
            except AssertionError: break
            b_=max(b_,(round(d,2),round(ta,3)))
    return b_
def lp(F,names,ss,nu=720):
    u=np.linspace(0,pi,nu,endpoint=False); use=[j for j,n in enumerate(names) if n[1]<=min(ss)]; r=lambda us,s:np.array([sum(q*np.abs(np.cos(us-x-k*s)) for x,k,q in F[j][0]) for j in use]).T; A=np.vstack([r(u,s) for s in ss])
    o=linprog(-np.array([F[j][1] for j in use]),A_ub=A,b_ub=np.ones(len(A)),bounds=[(-60,60) if names[j][2] else (0,60) for j in use],method='highs'); w=[0.]*len(F)
    for x,j in zip(o.x,use): w[j]=round(x,6) if abs(x)>1e-6 else 0.
    return w
def cover(F,names,lo,hi,width,sparse):
    out=[]; x=lo; h=width
    while x<hi-1e-12:
        h=min(width,2*h)
        while True:
            y=min(hi,x+h); w=lp(F,names,[x,(x+y)/2,y])
            try: row(F,w,x-1e-7,y+1e-7); break
            except AssertionError: h/=2
            if h<rad(.01): raise SystemExit('stuck at %.4f deg'%math.degrees(x))
        out.append("%s %.6f %.6f "%('D' if sparse else 'B',math.degrees(x)-1e-6,math.degrees(y)+1e-6)+' '.join(("%d:%g"%(i,v) if sparse else "%g"%v) for i,v in enumerate(w) if v or not sparse)); x=y
    return out
if __name__=="__main__":
    pd,z=sys.argv[1],float(sys.argv[2]); p=rad(float(pd)); d0,ta=best_dip(p,z); H=hand(p,z,rad(d0),ta); F,N=facts(p,z); L=["P %s %r %r %r"%(pd,z,float(d0),float(ta))]+cover(F,N,rad(2*d0),H['s1']+1e-4,rad(4),True)
    F,N=long_facts(p,z); L+=cover(F,N,H['top']/2-1e-4,H['top']+1e-4,rad(8),False); open(sys.argv[3],'w').write('\n'.join(L)+'\n')
