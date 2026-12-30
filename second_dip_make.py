"""second_dip_make.py <th> <ph> <z> <w2> <d2> <from> <out> [need] [processes]: makes the trees for second_dip.py. Linear programs propose the branches and the weights; second_dip.py decides. Needs numpy and scipy.
Places and kinds are those of second_dip.py. Here the kinds are numbers: 0 T, 1 H, 2 V, 3 S, 4 s, 5 W."""
import sys,time,math,numpy as np
from scipy.optimize import linprog
import second_dip as sd
from shifts import *
from shifts_make import weights
def lp(*q,**k):
    for m in('highs','highs-ds','highs-ipm'):
        R=linprog(*q,method=m,**k)
        if R.status in(0,2,3): return R
    return R
UD=np.arange(0,360,1.); U=np.radians(UD); V0=rad(-.37); NEED=1.0004; NR=256; NW=16; NO=64; OUT=1000
def pos(j): return (0.,j/NR) if j<=NR else (pi*(j-OUT)/NO,1-(j-OUT)/NO)              # (base, rate): the turn is base + rate*s
def krow(v): v=np.asarray(v)%TWO; d=(U-V0)%TWO; return np.where(d<=(v[...,None]-V0)%TWO,np.sin(v[...,None]-U),0.)
class Dip:
    def __init__(o,fam,s):
        o.f=f=fam; o.s=s; nU=len(U); na=4*NM; d=s/NM; sd=math.sin(d/2); o.N=nU+na; w=lambda v:krow(v)+krow(np.asarray(v)+pi); z=lambda R:np.hstack([np.atleast_2d(R),np.zeros((len(np.atleast_2d(R)),na))])
        A=[z(w(np.arange(1,NW)*s/NW))]; b=[np.full(NW-1,a)]; m=(2*np.arange(NM)+1)*d/2; last=np.zeros(o.N); last[:nU]=(2*f.be+2)*sd*w(m).sum(0)
        for j,(sh,co) in enumerate(((f.th,f.be),(-f.th,f.be),(f.ph,1.),(-f.ph,1.))): Q=z(sd*w(m+sh)); Q[np.arange(NM),nU+j*NM+np.arange(NM)]=-1; A.append(Q); b.append(np.full(NM,c*d)); last[nU+j*NM:nU+(j+1)*NM]=co
        A.append(last[None]); b.append([(2*f.be+2)*c*s]); o.A=np.vstack(A); o.b=np.concatenate(b); o.E=np.vstack([z(np.cos(U)),z(np.sin(U)),z(w(0.)),z(w(s))]); o.e=np.array([0,0,a,a]); o.cost=np.r_[np.ones(nU),np.zeros(na)]
        o.J=np.r_[np.arange(NR+1),OUT+np.arange(1,NO)]; x=np.array([b+r*s for b,r in map(pos,o.J)]); o.at={int(j):i for i,j in enumerate(o.J)}; o.al={}
        for g in(1,-1):
            W0,WT,WP=w(x),w(x+g*f.th),w(x+g*f.ph); tr=f.al*krow(x)+f.be*krow(x+g*f.th)+krow(x+g*f.ph+pi); ts=f.al*krow(x+pi)+f.be*krow(x+pi+g*f.th)+krow(x+g*f.ph); o.al[g]=[(f.al*W0+f.be*WT+WP,2*f.t1),(WT,f.w2),(WP,f.a3),(tr,f.t2),(ts,f.t2),(W0,a)]
    def rows(o,pl):
        A=[];b=[]
        for j,g,k in pl:
            i=o.at[j]; before=[] if k==5 else ([5] if j>NR else [])+list(range(k))
            for kk in before: R,h=o.al[g][kk]; A.append(R[i]); b.append(h)
            R,h=o.al[g][k]; A.append(-R[i]); b.append(-h)
        return (np.hstack([np.array(A),np.zeros((len(A),o.N-len(U)))]),np.array(b)) if A else (np.zeros((0,o.N)),np.zeros(0))
    def least(o,pl):
        A,b=o.rows(pl); R=lp(o.cost,A_ub=np.vstack([o.A,A]),b_ub=np.r_[o.b,b],A_eq=o.E,b_eq=o.e); return (R.fun,R.x[:len(U)]) if R.status==0 else (9.,None)
    def worst(o,S):
        B=(1e9,)
        for g in(1,-1):
            V=[(R@S-h)/(2 if k==0 else 1) for k,(R,h) in enumerate(o.al[g])]; V[5]=np.where(o.J<=NR,-9,V[5]); v=np.max(V,0); i=int(np.argmin(v)); B=min(B,(v[i],int(o.J[i]),g))
        return B
def kids(q,j,g): return [q+[(j,g,k)] for k in (range(5) if j<=NR else (5,0,1,2,3,4))]
def lines_of(w,lam,mu): return "L %.6g %.6g "%(lam,mu)+' '.join("%d:%.6g"%(i,v) for i,v in enumerate(w) if v)
CG,SG=np.cos(U),np.sin(U); CS=np.c_[CG,SG]
def fast(D,q,F,M):
    """weights from the dual of the primal program at the middle, where the facts of the case may be broken at the price M each (this keeps the weights small)"""
    A,b=D.rows(q); nr=len(A); N=D.N; E=np.hstack([A,-np.eye(nr)]); R=lp(np.r_[D.cost,np.full(nr,M)],A_ub=np.vstack([np.hstack([D.A,np.zeros((len(D.A),nr))]),E]),b_ub=np.r_[D.b,b],A_eq=np.hstack([D.E,np.zeros((4,nr))]),b_eq=D.e)
    if R.status!=0 or R.fun<1.0004: return None
    y=np.maximum(-R.ineqlin.marginals,0); e=R.eqlin.marginals; k=NW-1; sd_=math.sin(D.s/NM/2); w=[e[2],e[3]]+list(y[:k]); m0=y[k+4*NM]*sd_; yp=y[k:k+4*NM].reshape(4,NM); cj=(D.f.be,D.f.be,1.,1.); n=0; pl=y[k+4*NM+1:]
    w+=[m0]+[min(m0,yp[j,i]*sd_/cj[j]) for i in range(NM) for j in range(4)]+list(pl); assert len(w)==len(F),(len(w),len(F))
    T=np.array([(b_+r*D.s,wt*co) for (_,t,_,_),wt in zip(F,w) if wt for b_,r,_,co in t]); ph=gker(U[:,None]-T[None,:,0])@T[:,1]; kr=krow(T[:,0]).T@T[:,1]; lin=np.linalg.lstsq(CS,ph-kr,rcond=None)[0]; lam,mu=-lin[0]+e[0],-lin[1]+e[1]
    return w,lam,mu
def tree(f,F0,s0d,s1d,need,cap,stat):
    """the lines of one range, or None"""
    s0,s1=rad(s0d),rad(s1d); D=Dip(f,(s0+s1)/2); out=[]; K='THVSsW'; st=[[(j,g,K.index(k)) for j,g,k in q] for q in sd.ends(f,s0d)][::-1]; n=0
    while st:
        q=st.pop(); v,S=D.least(q); n+=1
        if n>cap: return None
        if v>need:
            t=time.time(); F=sd.facts(F0,f,[(j,g,K[k]) for j,g,k in q]); ok=False
            for M in(1.,4.,16.,64.,0.):
                r=fast(D,q,F,M) if M else weights(F,[((s0+s1)/2,0.),(s0,0.),(s1,0.)],s1+1e-5,need=1.0001)
                if not r: continue
                r=([float('%.6g'%x) for x in r[0]],)+r[1:]; b,m=sd.covered(Row(F,*r),s0-1e-5,s1+1e-5,1.000002,60)
                if m>0: ok=True; break
            stat[0]+=time.time()-t; stat[1]+=1; stat[3]+=not M
            if ok: out.append(lines_of(*r)); continue
            stat[2]+=1
            if len(q)>40 or stat[2]>12: return None                       # too many fail: the range is too wide
        if S is None: j,g=next((j,g) for j in(128,64,192,32,96,160,224,16,48,80,112,144,176,208,240) for g in(1,-1) if (j,g) not in {x[:2] for x in q}); out.append("B %d %d"%(j,g)); st+=kids(q,j,g)[::-1]; continue
        room,j,g=D.worst(S)
        if room>-1e-5: return None
        out.append("B %d %d"%(j,g)); st+=kids(q,j,g)[::-1]
    return out
def make(f,F0,x,y,need,h0,log):
    h=h0; R=[]
    while x<y-1e-9:
        z=round(min(y,x+h),6); z=y if y-z<.02 else z; t=time.time(); stat=[0.,0,0,0]; L=tree(f,F0,x,z,need,1500,stat)
        log.write("%.4f %.4f: %s, %.1f s (weights %.1f s for %d, %d failed, %d slow)\n"%(x,z,'%d leaves'%sum(l[0]=='L' for l in L) if L else 'no',time.time()-t,*stat)); log.flush()
        if L is None:
            h=(z-x)/2
            if h<.004: raise SystemExit('stuck at %.4f'%x)
            continue
        R+=["D %r %r"%(x,z)]+L; x=z; h*=1.4
    return R
def piece(j):
    P,x,y,need,h=j; f=Fam3(*P); return x,make(f,sd.dip(f),x,y,need,h,sys.stderr)
if __name__=="__main__":
    from multiprocessing import Pool
    A=sys.argv; P=list(map(float,A[1:6])); s0=float(A[6]); need=float(A[8]) if len(A)>8 else 1.001; n=int(A[9]) if len(A)>9 else 4; X=[s0]+[x for x in list(np.arange(math.ceil(s0),20,1.))+list(np.arange(20,P[0],2.))+[P[0]-45,P[0]] if x>s0]; X=sorted(set(X))
    with Pool(n) as p: R=dict(p.imap_unordered(piece,[(P,x,y,need,.5) for x,y in zip(X,X[1:])],chunksize=1))
    open(A[7],'w').write('P '+' '.join(A[1:7])+'\n'+'\n'.join(l for x in X[:-1] for l in R[x])+'\n')
