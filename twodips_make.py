"""twodips_make.py <th> <ph> <z> <w2> <d2> <half dip> <theta_a> [processes] [need for R:V] > <table>: the rows of weights for twodips.py. A linear program proposes the weights; twodips.py decides. Needs scipy.
A row covers a block: s from..to (deg), q from..to (q = x/s; 0 0 for a family with one unknown), then lam, mu, and the weights of the facts."""
import sys,math,numpy as np
from scipy.optimize import linprog
from multiprocessing import Pool
from twodips import *
UG=np.linspace(0,TWO,720,endpoint=False)
def kern(terms,s,q,ug=None):
    ug=UG if ug is None else ug; out=np.zeros(len(ug))
    for base,rs,rx,co in terms: out+=co*gker(ug-(base+rs*s+rx*q*s))
    return out
def weights(F0,names0,pts,cap=200.,need=1.0005):
    """two linear programs. The first finds the most that the facts can give, R*. The second asks for less, 1 + 0.6 (R* - 1) (R* taken as at most 1.05), and makes
    the weights that move with s or x small, so that one row can serve a large block. Phi <= 1 is asked on a grid of directions; where the true greatest value is
    over 1, that direction is added and the program is solved again."""
    use=[j for j,n in enumerate(names0) if n[2]<=min(p[0] for p in pts)+1e-12]; F=[F0[j] for j in use]; names=[names0[j] for j in use]; nf=len(F); n=nf+2
    ugs=[UG for _ in pts]; rhs=np.array([f[1] for f in F]+[0.,0.]); bnd=[(-cap,cap) if nm[1] else (0,cap) for nm in names]+[(-cap,cap)]*2
    cost=np.array([sum(abs(co)*(abs(rs)+abs(rx)+.02) for _,rs,rx,co in f[0]) for f in F]+[.02,.02])
    def solve(Rt):
        for it in range(8):
            A=np.vstack([np.column_stack([kern(F[j][0],s,q,ug) for j in range(nf)]+[np.cos(ug),np.sin(ug)]) for (s,q),ug in zip(pts,ugs)])
            if Rt is None: R=linprog(-rhs,A_ub=A,b_ub=np.ones(len(A)),bounds=bnd,method='highs'); x=R.x if R.status==0 else None
            else:
                R=linprog(np.r_[cost,cost],A_ub=np.vstack([np.hstack([A,-A]),np.r_[-rhs,rhs][None,:]]),b_ub=np.r_[np.ones(len(A)),-Rt],bounds=[(0,max(0.,b[1])) for b in bnd]+[(0,max(0.,-b[0])) for b in bnd],method='highs')
                x=R.x[:n]-R.x[n:] if R.status==0 else None
            if x is None: return None
            bad=False
            for i,(s,q) in enumerate(pts):
                tv=[];tc=[]
                for j in range(nf):
                    if x[j]:
                        for base,rs,rx,co in F[j][0]: tv.append(base+rs*s+rx*q*s); tc.append(x[j]*co)
                if not tv: continue
                mx,ub=argmax(np.array(tv),np.array(tc),x[nf],x[nf+1])
                if mx>1+1e-5: ugs[i]=np.r_[ugs[i],ub,ub-2e-4,ub+2e-4]; bad=True
            if not bad: return x
        return x
    x=solve(None)
    if x is None or float(rhs@x)<=need+2e-4: return None
    Rs=float(rhs@x)
    if Rs>=1.008:
        x2=solve(1+.6*(min(Rs,1.05)-1)); x=x if x2 is None else x2
    x=np.round(x,5); w=[0.]*len(F0)
    for jj,j in enumerate(use): w[j]=float(x[jj])
    return w,float(x[nf]),float(x[nf+1])
def covered(F,w,lam,mu,blk,need,maxcells,mins=rad(.004),minq=1e-4):
    """the least bound over the block, by cells that are split until the bound is over need. None if that fails."""
    st=[blk]; low=9e9; n=0
    while st:
        s0,s1,q0,q1=st.pop(); n+=1
        if n>maxcells: return None
        hs,hq=(s1-s0)/2,(q1-q0)/2; b=bound(F,w,lam,mu,(s0+s1)/2,(q0+q1)/2,hs,hq)
        if b>need: low=min(low,b); continue
        if hs<mins and hq<=minq: return None
        if hq>minq and hq*(s0+s1)/2>hs: m=(q0+q1)/2; st+=[(s0,s1,q0,m),(s0,s1,m,q1)]
        else: m=(s0+s1)/2; st+=[(s0,m,q0,q1),(m,s1,q0,q1)]
    return low
def make(F,names,blk,need,out,two,maxcells=48,depth=0):
    s0,s1,q0,q1=blk; pts=[((s0+s1)/2,(q0+q1)/2),(s0,q0),(s1,q1)]+([(s0,q1),(s1,q0)] if two else []); r=weights(F,names,pts,need=need); low=None
    if r and bound(F,r[0],r[1],r[2],(s0+s1)/2,(q0+q1)/2)>need+1e-4: low=covered(F,r[0],r[1],r[2],blk,need,maxcells)
    if low is not None: out.append((blk,r,low)); return
    if depth>16: raise SystemExit("stuck at s %.4f..%.4f q %.4f..%.4f"%(math.degrees(s0),math.degrees(s1),q0,q1))
    if two and (q1-q0)*(s0+s1)/2>(s1-s0): m=(q0+q1)/2; make(F,names,(s0,s1,q0,m),need,out,two,maxcells,depth+1); make(F,names,(s0,s1,m,q1),need,out,two,maxcells,depth+1)
    else: m=(s0+s1)/2; make(F,names,(s0,m,q0,q1),need,out,two,maxcells,depth+1); make(F,names,(m,s1,q0,q1),need,out,two,maxcells,depth+1)
def job(j):
    par,name,lo,hi,need=j; F,names=Fam(*par).family(name); two=name[:2]=='R:'; out=[]; x=lo; L=["# %s: %s"%(name,' | '.join(n[0] for n in names))]
    while x<hi-1e-9:
        y=min(hi,x+4.)
        for k in range(8 if two else 1): make(F,names,(rad(x),rad(y),k/8 if two else 0.,(k+1)/8 if two else 0.),need,out,two)
        x=y
    return L+["%s %.7f %.7f %.6f %.6f %g %g "%(name,math.degrees(s0),math.degrees(s1),q0,q1,lam,mu)+' '.join("%g"%v for v in w) for (s0,s1,q0,q1),(w,lam,mu),low in out]
if __name__=="__main__":
    par=list(map(float,sys.argv[1:6])); d0,ta=map(float,sys.argv[6:8]); be=co(rad(par[0]),rad(par[1]))[1]; s1=par[0]-math.degrees(2*math.asin(2*par[2]/(be*math.cos(rad(par[0])/2)))); s1+=1e-6
    J=[]
    def add(name,cuts,need=1.0005,hi=s1): e=[2*d0]+[v for v in cuts if 2*d0<v<hi]+[hi]; J.extend((par,name,p,q,need) for p,q in zip(e,e[1:]))
    add('T9i',(24,30,38,46,54,58,61,64,70,76),1.0004); add('HH',(),hi=par[0]-45+1e-4)
    for n in('HT','VT','VH','VV','S.'): add(n,(52,))
    add('R:S',range(28,77,8)); add('R:H',range(24,81,4)); add('R:V',[24,28,32,36,40,44,48,50]+[51+k/2 for k in range(29)]+[66,68,72,76,80],float(sys.argv[9]) if len(sys.argv)>9 else 1.0002)
    with Pool(int(sys.argv[8]) if len(sys.argv)>8 else 4) as p: got=p.map(job,J,chunksize=1)
    print("# P: th ph (deg), z, w2, depth of the second cut, half length of a short dip (deg), theta_a. Rows: family, s from, s to (deg), q from, q to, lam, mu, weights")
    print("P",*sys.argv[1:8]); print('\n'.join(l for g in got for l in g))
