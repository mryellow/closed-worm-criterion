"""cover_tree.py P Q m z out seconds: makes part 1 of a file for cover.py. Needs numpy and scipy. Not trusted. Used with 17 29 1 0.00207."""
import sys,math,time,numpy as np
from scipy.optimize import linprog
import scipy.sparse as sp
P,Q,m=map(int,sys.argv[1:4]); z=float(sys.argv[4]); out=sys.argv[5]; sec=float(sys.argv[6]); n=2*Q*m; q=Q*m; k=P*m; p=math.pi/2*P/Q; cp,s=math.cos(p),math.sin(p); c=.5/math.pi; t=c*(1+cp+s)+z; J=(1,2)
def row(kind,i,j=0):
    r=np.zeros(n)
    if kind=='W': r[i]=1; return r,c
    if kind=='T': r[i]+=cp; r[(i+q)%n]+=s; r[(i+j*k)%n]+=1; return r,t
    if kind=='C': r[(i+j)%n]+=1; r[(i-j)%n]+=1; r[i]-=2*math.cos(j*math.pi/n); return r,0.
    r[i]=1; r[0]-=1; return r,0.          # M: place 0 is the lowest
base=[('C',i,j) for i in range(n) for j in J]+[('M',i,0) for i in range(1,n)]; BA=np.array([row(*b)[0] for b in base]); o=[]; cnt=[0,0]; worst=9; end=time.time()+sec
def solve(ch):
    ex=[x for i,v in ch for x in ([('W',i,0)] if v=='W' else [('T',i,1),('T',i,-1)])]; A=np.vstack([BA]+[row(*x)[0] for x in ex]); r=np.r_[np.zeros(len(base)),[row(*x)[1] for x in ex]]
    R=linprog(np.ones(n),A_ub=-sp.csr_matrix(A),b_ub=-r,method='highs'); return R.fun/(n*c),R.x,-R.ineqlin.marginals,base+ex
def walk(ch,depth):
    global worst
    if time.time()>end: raise TimeoutError
    v,h,w,names=solve(ch)
    if v>1+2e-6:
        worst=min(worst,v); cnt[0]+=1; o.append("L "+" ".join("%s%d,%d:%d"%(*x,round(y*1e7)) for x,y in zip(names,w) if y>5e-8)); return
    done={i for i,_ in ch}; g=[(max(h[i]-c,min(cp*h[i]+s*h[(i+q)%n]+h[(i+k)%n],cp*h[i]+s*h[(i+q)%n]+h[(i-k)%n])-t),i) for i in range(n) if i not in done]; e,i=min(g)
    if e>-1e-9: raise ValueError("a curve is left, z too small: %.7f"%v)
    cnt[1]+=1; o.append("B %d"%i); walk(ch+[(i,'T')],depth+1); walk(ch+[(i,'W')],depth+1)
t0=time.time(); a=1/math.pi; b=math.sqrt(.25-a*a); d=a*cp+b*s-t; ar=a*b-d*d/(2*cp*s)
try: walk([(0,'T')],0); open(out,'w').write("P %d %d %d %.6f\n"%(P,Q,m,z)+"\n".join(o)+"\n"); print("p %.3f n %d z %.6f area %.6f: CLOSED leaves %d, least %.6f, %.0fs"%(90*P/Q,n,z,ar,cnt[0],worst,time.time()-t0),flush=True)
except (TimeoutError,ValueError) as e: print("p %.3f n %d z %.6f area %.6f: open %r after %d leaves"%(90*P/Q,n,z,ar,e,cnt[0]),flush=True)
