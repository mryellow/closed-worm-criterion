"""square_make.py: makes square.txt and square.gz, the weights for square.py, by linear programs. Needs scipy. 20 seconds. square.py decides, and does not trust it."""
import gzip,numpy as np
from scipy.optimize import linprog
from twodips import gker,argmax
from square import *
U=np.arange(0,2*pi,rad(1)); V=np.arange(0,2*pi,rad(1.5)); STEP=2
def rows(C,k,lo,hi):
    F=[(wd(pi/2),b),(wd(0.,1.),a)]+kind(C,k,0.,-1,1.); A=np.vstack([np.c_[np.array([sum(q*gker(U-x-r*B) for x,r,q in t) for t,_ in F]).T,np.cos(U),np.sin(U)] for B in np.linspace(rad(lo),rad(hi),5)])
    o=linprog([-f[1] for f in F]+[0,0],A_ub=A,b_ub=np.ones(len(A)),bounds=[(None if i==1 else 0,None) for i in range(len(F))]+[(None,None)]*2,method='highs'); return -o.fun,o.x
def long_table(C):
    out=[]
    for k in 'TVS':
        x=22.1
        while x<55.7-1e-9:
            h=55.7-x
            while True:
                y=min(55.7,round(x+h,1)); v,W=rows(C,k,x,y)
                if v>1.003 or h<.3: break
                h*=.7
            out.append("%s %g %g %.5f %.5f "%(k,x,y,*W[-2:])+' '.join('%.5f'%(0. if abs(z)<1e-9 else z) for z in W[:-2])); x=y
    return out
def make_tree(C):
    root=[(trio(0.,1,0),C['t2']),(wd(0.,0.,-1.),-a),(wd(0.,0.,-1.)+wd(pi/2,0.,-1.),-2*a)]; row=lambda t:sum(q*gker(V-x) for x,_,q in t); P=[(d,g) for d in range(0,180,STEP) for g in(1,-1)]; K={p:[[(row(t),R) for t,R in kind(C,k,rad(p[0]),p[1])] for k in 'WTVSs'] for p in P}; out=[]
    def go(F,used):
        n=len(F); A=np.vstack([np.array([row(t) for t,_ in F]),np.cos(V),np.sin(V)]).T; more=[]
        for _ in range(12):
            o=linprog([-f[1] for f in F]+[0,0],A_ub=np.vstack([A]+more),b_ub=np.ones(len(A)+len(more)),bounds=[(0,60)]*n+[(None,None)]*2,method='highs'); x=[z for t,_ in F for z,_,_ in t]; q=[z*w for (t,_),w in zip(F,o.x) for _,_,z in t]; m,u=argmax(x,q,*o.x[n:])
            if -o.fun/m>1.0003 or -o.fun<1.0003: break
            more.append(np.r_[[sum(z*float(gker(u-y)) for y,_,z in t) for t,_ in F],math.cos(u),math.sin(u)])
        if -o.fun/m>1.00001: out.append('L %.6g %.6g '%tuple(o.x[n:])+' '.join('%d:%.6g'%(i,z) for i,z in enumerate(o.x[:n]) if z>1e-9)); return
        y=-o.ineqlin.marginals[:len(V)]; m,p=max((min(max(R-float(v@y) for v,R in k) for k in K[p]),p) for p in P if p not in used); assert m>1e-5,'stuck'; out.append('B %d %d'%p)
        for k in 'WTVSs': go(F+kind(C,k,rad(p[0]),p[1]),used|{p})
    go(root,frozenset()); return out
if __name__=="__main__":
    L=['# weights for square.py, made by square_make.py']
    for n in(1,2): L+=['@ %d'%n]+long_table(consts(*legs(n)))
    open('square.txt','w').write('\n'.join(L)+'\n'); T=make_tree(consts(*legs(2))); open('square.gz','wb').write(gzip.compress(('\n'.join(T)+'\n').encode(),9,mtime=0))
