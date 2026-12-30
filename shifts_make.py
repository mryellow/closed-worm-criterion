"""shifts_make.py <th> <ph> <z> <w2> <d2> <s from> <out> [need] [processes]: all the tables for shifts.py. A linear program proposes the weights; shifts.py decides.
A row: family, s from, s to (deg), q from, q to (q = x/s; 0 0 for one unknown), lam, mu, then the weights of the facts in the order of Fam3.family."""
import sys,math,numpy as np
from scipy.optimize import linprog
from shifts import *
from shifts import cases
UG=np.linspace(0,TWO,180,endpoint=False)
def kern(terms,s,q,ug):
    T=np.array(terms); v=T[:,0]+T[:,1]*s+T[:,2]*q*s; return gker(ug[:,None]-v[None,:])@T[:,3]
def weights(F,pts,stop,cap=200.,need=1.0005):
    """two linear programs. The first finds the most that the facts can give, R*. The second asks for less, 1 + 0.6 (R* - 1) (R* taken as at most 1.6), and makes the weights
    that move with s or x small, so that one row can serve a large block. Phi <= 1 is asked on a grid of directions; where the true greatest value is over 1, that direction
    is added and the program is solved again. The right side of the fact M is taken at the top of the block."""
    nf=len(F); n=nf+2; k=kap(stop); rhs=np.array([f[2]*(k if f[3] in('M0','Mp') else 1.) for f in F]+[0.,0.]); bnd=[(-cap,cap) if f[3]=='eq' else (0,cap) for f in F]+[(-cap,cap)]*2
    i0=next(i for i,f in enumerate(F) if f[3]=='M0'); CP=np.zeros((sum(f[3]=='Mp' for f in F),n)); r=0
    for i,f in enumerate(F):
        if f[3]=='Mp': CP[r,i]=1.; CP[r,i0]=-1.; r+=1
    cost=np.array([sum(abs(co)*(abs(rs)+abs(rx)+.02) for _,rs,rx,co in f[1]) for f in F]+[.02,.02]); ugs=[UG for _ in pts]
    def solve(Rt):
        x=None
        for it in range(3):
            A=np.vstack([np.column_stack([kern(F[j][1],s,q,ug) for j in range(nf)]+[np.cos(ug),np.sin(ug)]) for (s,q),ug in zip(pts,ugs)])
            if Rt is None: R=linprog(-rhs,A_ub=np.vstack([A,CP]),b_ub=np.r_[np.ones(len(A)),np.zeros(len(CP))],bounds=bnd,method='highs-ds'); x=R.x if R.status==0 else None
            else:
                R=linprog(np.r_[cost,cost],A_ub=np.vstack([np.hstack([A,-A]),np.hstack([CP,-CP]),np.r_[-rhs,rhs][None,:]]),b_ub=np.r_[np.ones(len(A)),np.zeros(len(CP)),-Rt],bounds=[(0,max(0.,b[1])) for b in bnd]+[(0,max(0.,-b[0])) for b in bnd],method='highs-ds')
                x=R.x[:n]-R.x[n:] if R.status==0 else None
            if x is None: return None
            bad=False
            for i,(s,q) in enumerate(pts):
                T=np.array([(b,rs,rx,x[j]*co) for j in range(nf) if x[j] for b,rs,rx,co in F[j][1]])
                if not len(T): continue
                mx,ub=argmax(T[:,0]+T[:,1]*s+T[:,2]*q*s,T[:,3],x[nf],x[nf+1])
                if mx>1+1e-4: ugs[i]=np.r_[ugs[i],ub,ub-2e-4,ub+2e-4,ub-1e-3,ub+1e-3,ub-4e-3,ub+4e-3]; bad=True
            if not bad: return x
        return x
    x=solve(None)
    if x is None or float(rhs@x)<=need+2e-4: return None
    Rs=float(rhs@x)
    if Rs>=1.008:
        x2=solve(1+.6*(min(Rs,1.6)-1)); x=x if x2 is None else x2
    x=np.round(x,5)
    for i,f in enumerate(F):
        if f[3]=='Mp': x[i]=min(x[i],x[i0])
    return [float(v) for v in x[:nf]],float(x[nf]),float(x[nf+1])
def covers(row,blk,need,maxcells,mins=rad(.004),minq=1e-4):
    """the least bound over the block, by cells that are split until the bound is over need. None if that fails."""
    st=[blk]; low=9e9; n=0
    while st:
        s0,s1,q0,q1=st.pop(); n+=1
        if n>maxcells: return None
        hs,hq=(s1-s0)/2,(q1-q0)/2; b=row.bound((s0+s1)/2,(q0+q1)/2,hs,hq)
        if b>need: low=min(low,b); continue
        if hs<mins and hq<=minq: return None
        if hq>minq and hq*(s0+s1)/2>hs: m=(q0+q1)/2; st+=[(s0,s1,q0,m),(s0,s1,m,q1)]
        else: m=(s0+s1)/2; st+=[(s0,m,q0,q1),(m,s1,q0,q1)]
    return low
def make(F,blk,need,out,two,maxcells=200,depth=0):
    s0,s1,q0,q1=blk; pts=[((s0+s1)/2,(q0+q1)/2),(s0,q0),(s1,q1)]+([(s0,q1),(s1,q0)] if two else []); r=weights(F,pts,s1,need=need); low=None
    if r:
        row=Row(F,*r)
        if row.bound((s0+s1)/2,(q0+q1)/2)>need+1e-4: low=covers(row,blk,need,maxcells)
    if low is not None: out.append((blk,r,low)); return
    if depth>18: raise SystemExit("stuck at s %.4f..%.4f q %.4f..%.4f"%(math.degrees(s0),math.degrees(s1),q0,q1))
    if two and (q1-q0)*(s0+s1)/2>(s1-s0): m=(q0+q1)/2; make(F,(s0,s1,q0,m),need,out,two,maxcells,depth+1); make(F,(s0,s1,m,q1),need,out,two,maxcells,depth+1)
    else: m=(s0+s1)/2; make(F,(s0,m,q0,q1),need,out,two,maxcells,depth+1); make(F,(m,s1,q0,q1),need,out,two,maxcells,depth+1)
def table(j):
    """the rows of one family from lo to hi"""
    P,name,lo,hi,need=j; F=Fam3(*P).family(name); two=name[0]=='R'; out=[]; x=lo; lines=[]; NQ=4
    while x<hi-1e-9:
        y=min(hi,max(x*1.6,x+1.) if x<10 else x+8.)
        for k in range(NQ if two else 1): make(F,(rad(x),rad(y),k/NQ if two else 0.,(k+1)/NQ if two else 0.),need,out,two)
        x=y
    for (s0,s1,q0,q1),(w,lam,mu),low in out: lines.append("%s %.7f %.7f %.6f %.6f %g %g "%(name,math.degrees(s0),math.degrees(s1),q0,q1,lam,mu)+' '.join("%g"%v for v in w))
    sys.stderr.write("%s: %d rows, least %.5f\n"%(name,len(out),min(o[2] for o in out))); return name,lines
if __name__=="__main__":
    from multiprocessing import Pool
    A=sys.argv; P=list(map(float,A[1:6])); s0=float(A[6]); need=float(A[8]) if len(A)>8 else 1.0005; n=int(A[9]) if len(A)>9 else 4
    C=cases(P[0],s0); J=[(P,nm,lo,hi,need) for nm,lo,hi,two in C][::-1]                                         # the longest families are near the end of the list, so they start first
    with Pool(n) as p: D=dict(p.imap_unordered(table,J,chunksize=1))
    open(A[7],'w').write('P '+' '.join(A[1:7])+'\n'+''.join('\n'.join(D[nm])+'\n' for nm,*_ in C))
