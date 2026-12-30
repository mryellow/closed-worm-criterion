"""long_make.py 22.5 8 out.txt 22.5,35: finds the weights that long.py checks, for square cells of the given size, split in four where one set is not enough. Needs numpy and scipy. Nothing here is trusted."""
import sys, numpy as np, math
from scipy.optimize import linprog
from long import *
from long import facts,bound,meets,valid,S1,BMAX,base,rad
def phi_rows(F,names,A,B,us):
    M=np.zeros((len(us),len(names)))
    for j,k in enumerate(names):
        for co,(g,o) in F[k][0]: M[:,j]+=co*np.abs(np.cos(us-rad(base(g,A,B)+o)))
    return M
def usable(F,A,B): return list(F)
def find(case,A,B,p0,S,target=None,pen=0.002,nu=720):
    F=facts(case,p0,S); names=usable(F,A,B); us=np.linspace(0,pi,nu,endpoint=False)
    M=phi_rows(F,names,A,B,us); r=np.array([F[k][1] for k in names])
    bnds=[(None,None) if F[k][2]=='=' else (0,None) for k in names]
    # moving weight (a proxy for the slack between grid points)
    mov=np.array([sum(abs(co)*{'0':0,'B':1,'A':1,'X':.5}[g] for co,(g,o) in F[k][0]) for k in names])
    # variables: lam (n), absolute parts for free ones handled by splitting
    n=len(names); free=[j for j in range(n) if bnds[j][0] is None]
    # split free variables into plus and minus parts
    M2=np.hstack([M,-M[:,free]]); r2=np.concatenate([r,-r[free]]); mov2=np.concatenate([mov,mov[free]])
    res=linprog(-(r2-pen*mov2),A_ub=M2,b_ub=np.ones(len(us)),bounds=(0,None),method='highs')
    if res.status!=0: return None
    x=res.x; lam={}
    for j,k in enumerate(names):
        v=x[j]-(x[n+free.index(j)] if j in free else 0.)
        if abs(v)>1e-7: lam[k]=round(v,4)
    return lam
MARGIN=0.003
def sub(A,B,h,n):
    for x in range(n):
        for y in range(n):
            a2,b2=A-h+(2*x+1)*h/n,B-h+(2*y+1)*h/n
            if meets(a2,b2,h/n): yield a2,b2
def cell(case,A,B,h,p0,S,nmax=16):
    F=facts(case,p0,S); best=None
    # centre of the part of the cell inside the region, for the search
    pts=[(x,y) for x,y in sub(A,B,h,8)]
    if not pts: return []
    ca=sum(x for x,_ in pts)/len(pts); cb=sum(y for _,y in pts)/len(pts)
    for pen in (0.002,0.01,0.03):
        lam=find(case,ca,cb,p0,S,pen=pen)
        if lam is None: continue
        lam={k:round(v,3) for k,v in lam.items() if valid(k,A,B,h,p0) and round(v,3)!=0}
        n=1
        while n<=nmax:
            low=min(bound(F,lam,x,y,h/n)[0] for x,y in sub(A,B,h,n))
            if low>1+MARGIN: return [(case,A,B,h,n,lam,low)]
            n*=2
    if h<0.05: raise SystemExit('FAILED at %s %g %g %g'%(case,A,B,h))
    out=[]
    for dx in (-1,1):
        for dy in (-1,1):
            if meets(A+dx*h/2,B+dy*h/2,h/2): out+=cell(case,A+dx*h/2,B+dy*h/2,h/2,p0,S,nmax)
    return out
if __name__=="__main__":
    p0=float(sys.argv[1]); size=float(sys.argv[2]); S=tuple(map(float,sys.argv[4].split(',')))
    cases=sys.argv[5] if len(sys.argv)>5 else 'HW'
    with open(sys.argv[3],'w') as f:
        f.write('P %g %s\nG %g\n'%(p0,' '.join('%g'%s for s in S),size))
        for case in cases:
            A=size/2
            while A-size/2<=BMAX:
                B=size/2
                while B-size/2<=BMAX:
                    if meets(A,B,size/2):
                        for (c,A_,B_,h,n,lam,low) in cell(case,A,B,size/2,p0,S):
                            f.write('%s %.10g %.10g %.10g %d %s\n'%(c,A_,B_,h,n,' '.join('%s:%d'%(k,round(v*1000)) for k,v in lam.items()))); f.flush()
                            print(c,A_,B_,h,n,'%.4f'%low,flush=True)
                    B+=size
                A+=size
