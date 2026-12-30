"""tdips_make.py <th> <ph> <z> <half dip deg> <theta_a> <w2> <out> [need]: makes a table for tdips.py, three families at a time. Needs numpy and scipy. Nothing here is trusted.
need is the least length asked of the family T9i. The others are asked for 1.002."""
import sys,math,numpy as np
from multiprocessing import Pool
from scipy.optimize import linprog
from tdips import *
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
A=sys.argv[1:7]; thd,phd,z,d0,ta,w2=map(float,A); needT=float(sys.argv[8]) if len(sys.argv)>8 else 1.0008
fam=Fam(thd,phd,z,w2); s1d=math.degrees(hand(thd,phd,z,d0,ta,w2)['s1'])+1e-4
def one(q):
    name,lo,hi=q; lo,hi=rad(lo),rad(hi); need=needT if name=='T9i' else 1.002
    F,names=fam.family(name); out=["# %s: %s"%(name,' | '.join(n for n,_,_ in names))]
    x=lo; width=rad(8.02); low=9
    while x<hi-1e-12:
        w_=width
        while True:
            y=min(hi,x+w_); w=weights(F,names,[x,(x+y)/2,y])
            if w is not None:
                n=max(1,math.ceil((y-x)/rad(.02))); hw=(y-x)/n/2; g=min(tbound(F,w,x+(2*i+1)*hw,hw) for i in range(n))
                if g>need: break
            w_/=2
            if w_<1e-4: raise SystemExit("%s stuck at %.4f deg"%(name,math.degrees(x)))
        out.append("%s %.6f %.6f "%(name,math.degrees(x),math.degrees(y))+' '.join("%g"%v for v in w)); low=min(low,g); sys.stderr.write("%s %.3f-%.3f %.5f\n"%(name,math.degrees(x),math.degrees(y),g)); x=y
    sys.stderr.write("%s done: %d rows, least %.5f\n"%(name,len(out)-1,low))
    return out
if __name__=='__main__':
    with Pool(3) as p: R=p.map(one,cases(thd,s1d,d0),1)
    open(sys.argv[7],'w').write('\n'.join(['# th ph (deg), z, half length of a short dip (deg), theta_a, w2. Then the rows of each table: family, from, to (deg), weights','P '+' '.join(A)]+[l for r in R for l in r])+'\n')
