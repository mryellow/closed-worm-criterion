"""depth_make.py <th> <ph> <z> <half dip deg> <w2> <out> [what] : makes the tables for depth.py. Needs numpy and scipy. Nothing here is trusted.
what = short (the ten tables of the short-dip step), long (the ten tables of step 1b at this z), or both."""
import sys,os,math,numpy as np
from multiprocessing import Pool
from scipy.optimize import linprog
from depth import *
def weights(F,names,ss,nu=1440,cut=1e-5):
    us=np.linspace(0,pi,nu,endpoint=False); rows=[]; use=[j for j,(nm,lo,free) in enumerate(names) if lo<=min(ss)]
    for s in ss:
        M=np.zeros((nu,len(use)))
        for jj,j in enumerate(use):
            for base,rate,co_ in F[j][0]: M[:,jj]+=co_*np.abs(np.cos(us-base-rate*s))
        rows.append(M)
    R=linprog(-np.array([rhs(F[j],max(ss)) for j in use]),A_ub=np.vstack(rows),b_ub=np.ones(nu*len(ss)),bounds=[(-200,200) if names[j][2] else (0,200) for j in use],method="highs")
    w=[0.]*len(F)
    if R.status!=0: return None
    for jj,j in enumerate(use): w[j]=round(R.x[jj],5) if abs(R.x[jj])>cut else 0.
    return w
A=sys.argv[1:6]; thd,phd,z,d0,w2=map(float,A); what=sys.argv[7] if len(sys.argv)>7 else 'both'; WIN=(sys.argv[8],float(sys.argv[9]),float(sys.argv[10])) if len(sys.argv)>8 else None
fam=SFam(thd,phd,z,w2,d0); H=hand2(thd,phd,z,d0,w2); s1d=math.degrees(H['s1'])+1e-4; s0d=math.degrees(H['s0'])-1e-4
NEED={'T9i':float(os.environ.get('NEED_T','1.00015')),'T17i':float(os.environ.get('NEED_W','1.0001')),'T33i':float(os.environ.get('NEED_W','1.0001')),'sT9i':float(os.environ.get('NEED_S','1.002')),'B':1.0008}
def one(q):
    name,lo,hi=q; lo,hi=rad(lo),rad(hi); need=NEED.get(name,1.002)
    F,names=fam.family(name) if name[0]=='s' else lfamily(fam,name); fine=name in('T17i','T33i'); out=["# %s: %s"%(name,' | '.join(n for n,_,_ in names))]
    x=lo; width=rad(8.02); low=9
    while x<hi-1e-12:
        w_=min(width,rad(8.02))
        while True:
            y=min(hi,x+w_); w=weights(F,names,[x,(x+y)/2,y])
            if w is not None:
                n=max(1,math.ceil((y-x)/rad(.004 if fine else .02))); hw=(y-x)/n/2; g=min(sbound(F,w,x+(2*i+1)*hw,hw) for i in range(n))
                if g>need: break
            w_/=2
            if w_<1e-4: sys.stderr.write("%s stuck at %.4f deg\n"%(name,math.degrees(x))); return None
        out.append("%s %.6f %.6f "%(name,math.degrees(x),math.degrees(y))+' '.join("%g"%v for v in w)); low=min(low,g); sys.stderr.write("%s %.3f-%.3f %.5f\n"%(name,math.degrees(x),math.degrees(y),g)); x=y; width=2*w_
    sys.stderr.write("%s done: %d rows, least %.5f\n"%(name,len(out)-1,low))
    return out
if __name__=='__main__':
    J=[]
    if what in('short','both'): J+=scases(s0d,2*d0)
    if what in('long','both'): J+=lcases(thd,s1d,d0,WIN)
    if what=='window': J+=[q for q in lcases(thd,s1d,d0,WIN) if q[0]==WIN[0]]
    with Pool(4) as p: R=p.map(one,J,1)
    if any(r is None for r in R): raise SystemExit("stuck: no table written")
    open(sys.argv[6],'w').write('\n'.join(['# th ph (deg), z, half length of a short dip (deg), w2, and the window if there is one. Then the rows of each table: family, from, to (deg), weights','P '+' '.join(A+(list(sys.argv[8:11]) if WIN else []))]+[l for r in R for l in r])+'\n')
