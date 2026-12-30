"""dips_make.py <p deg> <z> <half dip deg> <theta_a> <out> [rich]: makes a table for dips.py. Needs numpy and scipy. Nothing here is trusted."""
import sys,math,numpy as np
from scipy.optimize import linprog
from dips import *
from dips import dip_facts,long_facts
def weights(F,names,ss,nu=1440,cut=1e-5):
    us=np.linspace(0,pi,nu,endpoint=False); rows=[]; use=[j for j,(nm,lo,free) in enumerate(names) if lo<=min(ss)]
    for s in ss:
        M=np.zeros((nu,len(use)))
        for jj,j in enumerate(use):
            for base,rate,co in F[j][0]: M[:,jj]+=co*np.abs(np.cos(us-base-rate*s))
        rows.append(M)
    R=linprog(-np.array([F[j][1] for j in use]),A_ub=np.vstack(rows),b_ub=np.ones(nu*len(ss)),bounds=[(-200,200) if names[j][2] else (0,200) for j in use],method="highs")
    w=[0.]*len(F)
    if R.status!=0: return None
    for jj,j in enumerate(use): w[j]=round(R.x[jj],5) if abs(R.x[jj])>cut else 0.
    return w
def cover(F,names,lo,hi,width,parts,need,minwidth=1e-4,say=None):
    out=[]; x=lo
    while x<hi-1e-12:
        w_=width
        while True:
            y=min(hi,x+w_); w=weights(F,names,[x,(x+y)/2,y])
            if w is not None:
                n=max(1,math.ceil((y-x)/parts)); hw=(y-x)/n/2; g=min(bound(F,w,x+(2*i+1)*hw,hw) for i in range(n))
                if g>need: break
            w_/=2
            if w_<minwidth: raise SystemExit("stuck at %.4f deg"%math.degrees(x))
        out.append((x,y,w,g)); x=y
        if say: say(out[-1])
    return out
pd,z,d0,ta=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]); rich=len(sys.argv)>6; p=rad(float(pd)); S=math.sin(p)
s1=pi/2-2*math.asin(2*math.sqrt(2)*z/S); top=math.asin(a/b); out=[]
out.append("# p (deg), z, half length of a short dip (deg), theta_a; then rows D (one dip, by its length s) and B (long curves, by the turn s): from, to (deg), weights")
out.append("P %s %r %r %r%s"%(pd,z,d0,ta," rich" if rich else ""))
for kind,mod,lo,hi,width,need in(('D',dip_facts,rad(2*d0),s1+1e-4,rad(8.02),1.0008),('B',long_facts,top/2-1e-4,top+1e-4,rad(10),1.002)):
    F,names=mod(p,z,True) if (rich and kind=='D') else mod(p,z); out.append("# %s: %s"%(kind,' | '.join(n for n,_,_ in names)))
    for x,y,w,g in cover(F,names,lo,hi,width,rad(.02),need): out.append("%s %.6f %.6f "%(kind,math.degrees(x),math.degrees(y))+' '.join("%g"%v for v in w)); sys.stderr.write("%s %.3f-%.3f %.5f\n"%(kind,math.degrees(x),math.degrees(y),g))
open(sys.argv[5],'w').write('\n'.join(out)+'\n')
