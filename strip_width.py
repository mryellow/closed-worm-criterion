"""strip_width.py <proof or head files>: curves of constant width 1/pi that are blocked at one turn, for both signs and both half turns. If there is one, the shape is no cover: give the curve a very small dip at that turn, and it fits nowhere."""
import sys,itertools,math,numpy as np
from scipy.optimize import linprog
from strip import circuits,gker
pi=math.pi; a=1/pi
def blocked(u,b,h=3.,cut=-4e-4,most=12):
    """u, b: the sides in the frame of the strip (0:a, 180:0 first). Returns [(room t, kinds, curve)], t > cut: all four conditions hold with t to spare (t < 0: not blocked)"""
    C=circuits(list(u),list(b)); n=round(180/h); D=(np.arange(2*n)+.5)*pi/n; cell=pi/n; hv=lambda v:gker(D-v)                  # sides q_i a cell at i and (1-q_i) a cell at i+n
    R={}
    for g in(1,-1):
        for e in(0,1):
            for k,(x,r) in enumerate(C): f=sum(l*hv(pi*e+g*u[i]) for i,l in x); R[g,e,k]=((f[:n]-f[n:])*a*cell,r-f[n:].sum()*a*cell)
    E=np.array([(np.cos(D[:n])-np.cos(D[n:])),(np.sin(D[:n])-np.sin(D[n:]))]); Ed=-np.array([np.cos(D[n:]).sum(),np.sin(D[n:]).sum()]); nc=len(C); out=[]
    top={key:0 for key in R}; ok=[]
    for g in(1,-1):                                                                                                                     # first pairs for one sign, then pairs of pairs
        L=[]
        for k0 in range(nc):
            for k1 in range(nc):
                r=lp4([R[g,0,k0],R[g,1,k1]],E,Ed,n)
                if r[0]>cut: L.append((k0,k1))
        ok.append(L)
    for p in ok[0]:
        for q in ok[1]:
            r=lp4([R[1,0,p[0]],R[1,1,p[1]],R[-1,0,q[0]],R[-1,1,q[1]]],E,Ed,n)
            if r[0]>cut:
                y=r[1]; l=np.r_[y,1-y]*a*cell; keep=l>1e-9; d=np.c_[-np.sin(D),np.cos(D)]*l[:,None]; out.append((r[0],p+q,np.cumsum(d[keep],0)))
    out.sort(key=lambda x:-x[0]); return out[:most],ok
def lp4(L,E,Ed,n):
    A=np.array([np.r_[-f,1.] for f,r in L]); b=np.array([-r for f,r in L]); r=linprog(np.r_[np.zeros(n),-1.],A_ub=A,b_ub=b,A_eq=np.c_[E,np.zeros(2)],b_eq=Ed,bounds=[(0,1)]*n+[(-1,1)],method='highs'); return (-r.fun,r.x[:n]) if r.status==0 else (-9.,None)
if __name__=="__main__":
    import strip as sp,time
    for f in sys.argv[1:]:
        t=time.time(); S=sp.Shape(*sp.head([l for l in sp.load(f).split('\n') if l[:1] in('S','O','M')][:3])); o,ok=blocked(S.u,S.b); print(f,"area %.6f"%S.area,'pairs',len(ok[0]),len(ok[1]),'worst',[(round(x[0],6),x[1]) for x in o[:4]],'%.1f s'%(time.time()-t))
