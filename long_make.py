"""long_make.py out.txt: finds sets of weights for long.py. Needs numpy and scipy. Nothing here is trusted. Each set is grown over as many points (A, B) as it can hold. Then the sets that are not needed are dropped."""
import numpy as np,sys
from long import facts,rad,base,check
from scipy.optimize import linprog
from multiprocessing import Pool
U=np.radians(np.arange(0,180,1.)); BM=55.65
class Case:
    def __init__(s,case,st):
        F=facts(case,22.5,(22.5,35.)); s.case=case; s.names=[k for k in F if k!='XW']+['XW']*(case=='W'); g=np.arange(0,BM,st)
        s.P=np.array(sorted({(round(A,6),round(B,6)) for B in np.r_[g,BM] for A in np.r_[g,44.3-B,90-B] if 0<=A<=B and 44.3-1e-9<=A+B<=90+1e-9}))
        s.M=np.array([[sum(c*np.abs(np.cos(U-rad(base(G,A,B)+o))) for c,(G,o) in F[k][0]) for k in s.names] for A,B in s.P]).transpose(0,2,1)
        s.R=np.array([F[k][1] for k in s.names]); s.free=np.array([F[k][2]=='=' for k in s.names]); s.xw=s.P[:,1]/2+s.P[:,0]>=22.5
    def solve(s,idx,xw):                         # greatest right side with Phi <= 1 at the points idx; rows are added when they are broken
        bd=[(-9,9) if f else (0,9) for f in s.free]; rows=[(idx[0],u) for u in range(0,180,6)]
        if s.case=='W' and not xw: bd[-1]=(0,0)
        while 1:
            A=np.array([s.M[i,u] for i,u in rows]); l=linprog(-s.R+1e-4*(~s.free),A_ub=A,b_ub=np.ones(len(A)),bounds=bd,method='highs').x; V=s.M[idx]@l
            new=[q for q in ((idx[i],int(np.argmax(V[i]))) for i in np.nonzero(V.max(1)>1.0003)[0]) if q not in rows]
            if not new: return 2*s.R@l/max(1,V.max()),l
            rows+=new[:60]
    def good(s,l,m): v=2*s.R@l/(s.M@l).max(1)>=m; return v&s.xw if s.case=='W' and l[-1]>0 else v
    def grow(s,i0,xw,asp,pool,goal):
        o=[i for i in np.argsort(np.hypot((s.P[:,0]-s.P[i0,0])*asp,s.P[:,1]-s.P[i0,1])) if pool[i] and (not xw or s.xw[i])]; lo,hi,best=0,len(o)+1,None
        while hi-lo>1:
            m=(lo+hi)//2; v,l=s.solve(np.array(o[:m]),xw)
            if v>=goal: lo,best=m,l
            else: hi=m
        return None if best is None else np.round(best,3)
def seed(q): return K.grow(*q)
def drop(L):
    try: check('\n'.join(L),False); return True
    except AssertionError: return False
if __name__=='__main__':
    out=['P 22.5 22.5 35']
    for case in 'HW':
        X=(0,1) if case=='W' else (0,); K=Case(case,2.5); al=np.ones(len(K.P),bool)
        with Pool(4) as p: C=[l for l in p.map(seed,[(i,x,s,al,1.006) for i in range(0,len(K.P),max(1,len(K.P)//70)) for x in X for s in(.6,1.6) if not x or K.xw[i]],2) if l is not None]
        S=[]; left=al.copy()
        while left.any() and C:
            l=max(C,key=lambda l:(K.good(l,1.0055)&left).sum()); n=K.good(l,1.0055)&left
            if not n.any(): break
            left&=~n; S.append(l)
        K=Case(case,.8); left=~np.any([K.good(l,1.0025) for l in S],0)      # a finer grid: more sets where these fail
        while left.any():
            i=np.nonzero(left)[0]; C=[l for l in (K.grow(j,x,1,left,1.004) for j in i[::max(1,len(i)//8)] for x in X if not x or K.xw[j]) if l is not None]; l=max(C,key=lambda l:(K.good(l,1.0025)&left).sum()); left&=~K.good(l,1.0025); S.append(l)
        out+=[case+' '+' '.join('%s:%d'%(k,round(1000*x)) for k,x in zip(K.names,l) if abs(x)>5e-4) for l in S]; print(case,len(S),'sets',flush=True)
    check('\n'.join(out))
    with Pool(4) as p:
        while 1:
            c=[i for i,x in enumerate(p.map(drop,[out[:i]+out[i+1:] for i in range(1,len(out))]),1) if x]
            if not c: break
            out.pop(c[-1])
    open(sys.argv[1],'w').write('\n'.join(out)+'\n'); check('\n'.join(out))
