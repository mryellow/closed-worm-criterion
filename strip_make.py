"""strip_make.py <head file> <s from> <s to> <out> [need 1.00003] [step] [most leaves] [look-ahead 4]: makes the trees of the dips from s to s (deg) for strip.py; "N" for the first s makes the tree N.
The head file has the lines S, O and M. Join the pieces in order, N last. strip.py decides. Needs scipy (its HiGHS). The proof in strip.xz took about one night on two computers.
One linear program for each range of dip lengths, in the weights: the most that the facts of a case can give, with Phi(u; s) <= 1. The rows (u, s) are added when they are broken, and serve all cases.
The row duals are a curve (or a mean of curves for a few s); the next question is asked where all the kinds are the most broken."""
import sys,time,math,numpy as np
import scipy.optimize._highspy._core as hc
from strip import *
from twodips import pieces
INF=float('inf')
def tops(v,q,lam,mu,k=3):
    """the k greatest local peaks of Phi: (value, direction)"""
    u0,u1,A,B=pieces(v,q,lam,mu); r=np.hypot(A,B); t=np.arctan2(B,A); t=t+TWO*np.ceil((u0-t)/TWO); ok=(t<=u1); e=A*np.cos(u0)+B*np.sin(u0); val=np.where(ok,r,e); d=np.where(ok,t,u0); n=len(val)
    pk=np.where((val>=np.roll(val,1)-1e-12)&(val>=np.roll(val,-1)-1e-12))[0]; pk=pk[np.argsort(-val[pk])[:k]]; return [(float(val[i]),float(d[i])%TWO) for i in pk]
class Rng:
    strong=0
    def quick(o,q):
        """the value of the program for the case, on the rows so far"""
        F=o.case(q); act=set(F); h=o.h; n0=o.nb+2; o.purge()
        for x in act-o.col.keys():
            c_,sg=x; n=len(o.rows); v=sg*o.C[c_,:n]; i=np.where(np.abs(v)>1e-13)[0]; m=o.col[x]=len(o.rid); o.rid.append(x); h.addRow(sg*float(o.crhs[c_]),INF,len(i),np.array(o.yc,dtype=np.int32)[i],v[i]); o.xc(o.big,np.array([m],dtype=np.int32),np.array([1.]),x); o.on.add(x)
        for x in o.on-act: h.changeRowBounds(o.col[x],-INF,INF)
        for x in act-o.on: h.changeRowBounds(o.col[x],x[1]*float(o.crhs[x[0]]),INF)
        o.on=set(act); o.start(q); h.run(); o.nlp+=1; return h.getInfo().objective_function_value if h.getModelStatus()==hc.HighsModelStatus.kOptimal else 1.
    def pick(o,sc,used,q,need,val):
        """tries the best few places, and takes the one with the least work left: the sum over its kinds of 2^(-gain), and nothing for a kind that is closed"""
        I=[i for i in np.argsort(-sc)[:4*o.strong+len(used)] if o.pl[i][0] not in used and sc[i]>1e-6]
        if not I: return('N','no place: %.2g, value %.5f'%(sc.max(),val))
        T=[]; 
        for i in I:
            p=o.pl[i][0]
            if all(p[1:]!=t[1:] or abs(p[0]-t[0])>12 for t in T): T.append(p)
            if len(T)==o.strong: break
        best=(1e9,None); gap=max(need-val,1e-5)
        for p in T:
            z=0.
            for k in kinds(o.S,q,*p):
                v=o.quick(q+(p+(k,),))
                if v<need+2e-5: z+=max(1.,1+(need-v)/.0015)**1.5
                if z>=best[0]: break
            else: best=(z,p)
        return('B',best[1],0.,val)
    def __init__(o,S,F0,s0,s1,step=2,big=300.):
        o.S=S; o.F0=F0; N=F0[0][2]=='le'; o.s0,o.s1=(s0,s1) if N else (max(0.,s0-EPS),s1+EPS); o.ss=[s0] if N else [o.s0,(s0+s1)/2,o.s1]; o.big=big; o.nb=len(F0); o.rows=[]; o.nlp=0; o.nthin=0
        J=[int(j) for j in np.r_[np.arange(0,NR+1,step),OUT+np.arange(2,NO,2)] if not (N and j>NR)]; o.key={}; T=[]; o.crhs=[]; o.pl=[]                       # all candidate facts
        for j in J:
            if j>NR: o.key[j,0,0,-1]=len(o.crhs); t,R=cond(S,-1,j,1,0); T.append(t); o.crhs.append(R)
            for g in(1,-1):
                for e in(0,1):
                    f=len(o.crhs); o.pl.append(((j,g,e),f,o.key.get((j,0,0,-1),-1)))
                    for k in range(S.nc): o.key[j,g,e,k]=len(o.crhs); t,R=cond(S,k,j,g,e); T.append(t); o.crhs.append(R)
        n3=max(map(len,T)); o.T=np.array([t+[(0.,0.,0.)]*(n3-len(t)) for t in T]); o.crhs=np.array(o.crhs); o.C=np.zeros((len(T),256)); o.pf=np.array([x[1] for x in o.pl]); o.pw=np.array([x[2] for x in o.pl])
        n3=max(len(f[0]) for f in F0); o.B=np.array([f[0]+[(0.,0.,0.)]*(n3-len(f[0])) for f in F0]); k=kap(o.s1); o.rb=np.array([f[1]*(k if f[2][0]=='M' else 1) for f in F0])
        o.h=h=hc._Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('threads',1); h.setOptionValue('presolve','off')
        # the program is solved turned round: unknowns: the side lengths y of a curve at the rows (u, s); one row for each fact; a fact may be broken at the price big; its weight is the row dual
        o.i0=next(i for i,f in enumerate(F0) if f[2]=='M0'); E=np.array([],dtype=np.int32); D0=np.array([])
        for f,R in zip(F0,o.rb): h.addRow(-INF if f[2]=='le' else float(R),INF if f[2]!='eq' and f[2]!='le' else float(R),0,E,D0)
        h.addRow(0.,0.,0,E,D0); h.addRow(0.,0.,0,E,D0); I=lambda *x:np.array(x,dtype=np.int32); V=lambda *x:np.array(x,float); o.nx=0; o.el=set(); o.nid=-1; o.ids=[]; o.last={}; o.cid=[]; o.rid=[-1-i for i in range(len(F0)+2)]
        def col(cost,i,v,z=None):
            if cost==big and z is None: o.el.add(-1-o.nx)
            h.addCol(float(cost),0.,INF,len(i),i,v); o.cid.append(-1-o.nx if z is None else z); o.nx+=1
        for i,f in enumerate(F0):
            if f[2]!='le': col(big,I(i),V(1.))
            if f[2] in('eq','le'): col(big,I(i),V(-1.))
            if f[2]=='Mp': col(0.,I(i,o.i0),V(1.,-1.))
        o.xc=col; o.col={}; o.on=set(); o.yc=[]; o.bas={}                                                       # (candidate, sign) -> row
        for s in o.ss:
            for u in np.arange(0,TWO,rad(7.5)): o.row(u,s)
    def row(o,u,s):
        n=len(o.rows)
        if n==o.C.shape[1]: o.C=np.hstack([o.C,np.zeros_like(o.C)])
        o.C[:,n]=(gker(u-o.T[:,:,0]-o.T[:,:,1]*s)*o.T[:,:,2]).sum(1); b=(gker(u-o.B[:,:,0]-o.B[:,:,1]*s)*o.B[:,:,2]).sum(1); o.rows.append((u,s)); o.nid+=1; o.ids.append(o.nid); o.last[o.nid]=o.nlp; v=np.r_[b,math.cos(u),math.sin(u),[sg*o.C[c,n] for (c,sg) in o.col]]
        i=np.where(np.abs(v)>1e-13)[0]; o.yc.append(o.nx); o.xc(1.,i.astype(np.int32),v[i],o.nid)
    def start(o,q):
        """start from the solved program of the case one question shorter"""
        b=o.bas.get(q) or o.bas.get(q[:-1])
        if b is None: return
        B=hc.HighsBasis(); St=hc.HighsBasisStatus; B.col_status=[b[0].get(z,St.kLower) for z in o.cid]; B.row_status=[b[1].get(z,St.kBasic) for z in o.rid]; B.valid=True; o.h.setBasis(B)
    def keep(o,q):
        b=o.h.getBasis(); K=hc.HighsBasisStatus.kBasic; o.bas[q]=({z:v for z,v in zip(o.cid,b.col_status) if v==K},{z:v for z,v in zip(o.rid,b.row_status) if v!=K})
    def purge(o,most=60):
        """drops the facts that are not in use"""
        o.thin(); off=[x for x in o.col if x not in o.on]
        if len(off)<most: return
        R=np.array(sorted(o.col[x] for x in off),dtype=np.int32); offs=set(off); C=np.array([i for i,z in enumerate(o.cid) if z in offs],dtype=np.int32); o.h.deleteCols(len(C),C); o.h.deleteRows(len(R),R)
        o.rid=[z for z in o.rid if z not in offs]; o.cid=[z for z in o.cid if z not in offs]; o.nx=len(o.cid); o.col={z:i for i,z in enumerate(o.rid) if type(z) is tuple}; o.yc=[i for i,z in enumerate(o.cid) if type(z) is int and z>=0]
    def thin(o,most=260,old=250):
        """drops the directions that no solved program has used for some time"""
        if len(o.rows)<most or o.nlp<o.nthin: return
        used={z for b in o.bas.values() for z in b[0]}; bad={z for z in o.ids if o.last[z]<o.nlp-old and z not in used}; o.nthin=o.nlp+60
        if len(bad)<40: return
        C=np.array([i for i,z in enumerate(o.cid) if z in bad],dtype=np.int32); o.h.deleteCols(len(C),C); o.cid=[z for z in o.cid if z not in bad]; o.nx=len(o.cid); keep=[i for i,z in enumerate(o.ids) if z not in bad]; m=len(keep); o.C[:,:m]=o.C[:,keep]; o.rows=[o.rows[i] for i in keep]; o.ids=[o.ids[i] for i in keep]; o.yc=[i for i,z in enumerate(o.cid) if type(z) is int and z>=0]
    def case(o,q):
        """the candidate facts (index, sign) of the case, in the order of facts()"""
        S=o.S; F=[]; K=lambda j,g,e,k:o.key[(j,0,0,-1) if k<0 else (j,g,e,k)]
        if q: F+=[(K(*p,k),-1) for p in ENDS for k in range(q[0][3])]
        for n,(j,g,e,k) in enumerate(q):
            for kk in kinds(S,q[:n],j,g,e):
                if kk==k: break
                F.append((K(j,g,e,kk),-1))
            F.append((K(j,g,e,k),1))
        return F
    def cap(o,v):
        """the price of a broken fact: no weight is over v"""
        C=[i for i,z in enumerate(o.cid) if type(z) is tuple or (z<0 and z in o.el)]; o.h.changeColsCost(len(C),np.array(C,dtype=np.int32),np.full(len(C),float(v)))
    def solve(o,q,need):
        r=o.solve1(q,need,40,False)
        if r[0]!='C': return r
        for v in(60.,20.,7.):
            o.cap(v); z=o.solve1(q,need,40,True)
            if z[0]=='L': break
        o.cap(o.big); return z if z[0]=='L' else r[1]
    def solve1(o,q,need,it,again):
        N=o.F0[0][2]=='le'
        """('L', weights, lam, mu) if the facts give a length over need on the whole range; else ('B', the place to ask) or ('N', why)"""
        F=o.case(q); act=set(F); h=o.h; n0=o.nb+2; o.purge()
        for x in act-o.col.keys():
            c_,sg=x; n=len(o.rows); v=sg*o.C[c_,:n]; i=np.where(np.abs(v)>1e-13)[0]; m=o.col[x]=len(o.rid); o.rid.append(x); h.addRow(sg*float(o.crhs[c_]),INF,len(i),np.array(o.yc,dtype=np.int32)[i],v[i]); o.xc(o.big,np.array([m],dtype=np.int32),np.array([1.]),x); o.on.add(x)
        for x in o.on-act: h.changeRowBounds(o.col[x],-INF,INF)
        for x in act-o.on: h.changeRowBounds(o.col[x],x[1]*float(o.crhs[x[0]]),INF)
        o.on=set(act); o.start(q); idx=[o.col[x] for x in F]
        if len(set(F))<len(F): idx=[(o.col[x] if x not in F[:i] else None) for i,x in enumerate(F)]
        cells=False
        for _ in range(it):
            h.run(); o.nlp+=1
            if h.getModelStatus()!=hc.HighsModelStatus.kOptimal:
                h.clearSolver(); h.run()
                if h.getModelStatus()!=hc.HighsModelStatus.kOptimal: return('N','status %s'%h.getModelStatus())
            val=h.getInfo().objective_function_value
            if val<=need:
                if again: return('no',)
                break
            x=h.getSolution().row_dual; w=[float('%.7g'%x[i]) for i in range(o.nb)]+[0. if i is None else float('%.7g'%x[i]) for i in idx]; lam,mu=float('%.7g'%x[o.nb]),float('%.7g'%x[o.nb+1])
            for i in range(o.nb+len(idx)):
                if i>=o.nb or o.F0[i][2] not in('eq','le'): w[i]=max(w[i],0.)
                elif o.F0[i][2]=='le': w[i]=min(w[i],0.)
                if i<o.nb and o.F0[i][2]=='Mp': w[i]=min(w[i],w[o.i0])
            fs=o.F0+[(None,)]*len(F); Tt=[(o.B[i],w[i]) for i in range(o.nb) if w[i]]+[(o.T[c_],sg*w[o.nb+i]) for i,(c_,sg) in enumerate(F) if w[o.nb+i]]; T=np.concatenate([t*[1,1,v] for t,v in Tt]); T=T[T[:,2]!=0]; bad=[]
            R=float(np.dot(w[:o.nb],o.rb)+sum(sg*o.crhs[c_]*w[o.nb+i] for i,(c_,sg) in enumerate(F)))
            for s in o.ss: bad+=[(m,u,s) for m,u in tops(T[:,0]+T[:,1]*s,T[:,2],lam,mu) if R/m<need]
            if not bad:
                row=Row([],[],lam,mu); row.b,row.r,row.q=T.T; row.g=[(abs(z),np.where(row.r==z)[0]) for z in set(row.r.tolist())]; Rm=sum(w[i]*f[1] for i,f in enumerate(o.F0) if f[2][0]=='M'); row.Rm=Rm; row.Rc=R-Rm*kap(o.s1)
                st=[] if N else [(o.s0,o.s1)]; n=0
                while st and not bad:
                    a0,a1=st.pop(); n+=1; m=(a0+a1)/2
                    if row.bound(m,(a1-a0)/2)>1.000002: continue
                    if n>150 or a1-a0<2e-5: cells=True; break
                    if row.bound(m,0.)<need-.5*(need-1.000002): bad+=[(z,u,m) for z,u in tops(T[:,0]+T[:,1]*m,T[:,2],lam,mu) if R/z<need]; break
                    st+=[(a0,m),(m,a1)]
                if cells and again: return('no',)
                if cells: break
                if not bad: return('L',w,lam,mu)
            for m,u,s in bad: o.row(u,s)
        else:
            if again: return('no',)
            cells=True
        o.keep(q); n=len(o.rows); y=np.maximum(np.array(h.getSolution().col_value)[o.yc],0)
        for i in np.where(y>1e-12)[0]: o.last[o.ids[i]]=o.nlp
        pr=o.crhs-o.C[:,:n]@y; nc=o.S.nc                 # how much each kind is broken by the curve y
        r=o.branch(q,need,val,y,pr,nc); return ('C',r) if cells else r
    def branch(o,q,need,val,y,pr,nc):
        used={x[:3] for x in q}; noW={x[0] for x in q if x[3]>=0}; lo=q[0][3] if q else 0; P=pr[o.pf[:,None]+np.arange(nc)]; sc=P.min(1); W=np.where(o.pw>=0,pr[np.maximum(o.pw,0)],INF)
        for i in np.where(o.pw>=0)[0]:
            if o.pl[i][0][0] in noW: W[i]=INF
        if lo:
            for i,(p,_,_) in enumerate(o.pl):
                if p in ENDS: sc[i]=P[i,lo:].min()
        sc=np.minimum(sc,W)
        if o.strong: return o.pick(sc,used,q,need,val)
        for i in np.argsort(-sc)[:len(used)+1]:
            if o.pl[i][0] not in used: return('B',o.pl[i][0],float(sc[i]),val) if sc[i]>1e-6 else ('N','no place: %.2g, value %.5f'%(sc[i],val))
def tree(S,F0,s0d,s1d,need,cap,stat):
    R=Rng(S,F0,rad(s0d),rad(s1d)); out=[]; st=[()]; n=0
    while st:
        q=st.pop(); n+=1
        for z in [z for z in R.bas if q[:len(z)]!=z]: del R.bas[z]
        if n>cap: stat[3]='cap'; return None
        r=R.solve(q,need) if q else ('B',ENDS[0]); stat[1]=R.nlp; stat[4]=len(R.rows)
        if r[0]=='L': out.append("L %.7g %.7g "%r[2:]+' '.join("%d:%.7g"%(i,v) for i,v in enumerate(r[1]) if v)); stat[0]+=1; stat[2]=max(stat[2],len(q)); continue
        if r[0]=='N': stat[3]=r[1]+' '+str(q); return None
        p=r[1]; out.append("B %d %d %d"%p); K=[q+(p+(k,),) for k in kinds(S,q,*p)]; st+=K[::-1]
    return out
def make(S,x,y,need,h,cap,log):
    F0=base(S); R=[]
    while x<y-1e-9:
        z=round(min(y,x+h),5); z=y if y-z<.02 else z; t=time.time(); stat=[0,0,0,'',0]; L=tree(S,F0,x,z,need,cap,stat); log.write("%.4f %.4f: %s, %.1f s, leaves %d, programs %d, depth %d %s rows %d\n"%(x,z,'ok' if L else 'NO',time.time()-t,*stat)); log.flush()
        if L is None:
            h=(z-x)/2
            if h<.01: raise SystemExit('stuck at %.4f'%x)
            continue
        R+=["D %r %r"%(x,z)]+L; x=z; h*=1.4
    return R
def narrow(S,need,cap,log):
    t=time.time(); stat=[0,0,0,'',0]; L=tree(S,base(S,True),180.,180.,need,cap,stat); log.write("N: %s, %.1f s, leaves %d, programs %d, depth %d %s rows %d\n"%('ok' if L else 'NO',time.time()-t,*stat)); return ['N']+L
if __name__=="__main__":
    A=sys.argv; Rng.strong=int(A[8]) if len(A)>8 else 0; S=Shape(*head(open(A[1]).read().strip().split('\n'))); need=float(A[5]) if len(A)>5 else 1.00005; R=narrow(S,need,20000,sys.stderr) if A[2]=='N' else make(S,float(A[2]),float(A[3]),need,float(A[6]) if len(A)>6 else .5,int(A[7]) if len(A)>7 else 4000,sys.stderr); open(A[4],'w').write('\n'.join(R)+'\n')
