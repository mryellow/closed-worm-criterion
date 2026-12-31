"""square_second.py: a second check of SQUARE.md. It shares no code with square.py, and it is not rigorous between points. Needs numpy. Half a minute.
It finds the shape from its corners, the facts of each kind from the six sides, and Phi by taking it at 7,200 directions. Then it tests the steps by hand on random curves."""
import gzip,math,sys,numpy as np
A=1/math.pi; B=math.sqrt(1/4-A*A); C=A/2; R2=2**.5; rng=np.random.default_rng(5); D=np.arange(7200)*math.pi/3600; dirs=np.stack([np.cos(D),np.sin(D)])
def shape(n):
    if n==2: k=math.sqrt(1/32-1/(4*math.pi**2)); r,s=B-C-k,C-k
    else:
        r=A+B-(2+R2)*C; lo,hi=0.,.5                       # the turn where the square meets the first cut, by halving
        for _ in range(80): m=(lo+hi)/2; lo,hi=(m,hi) if (2*math.cos(m)+math.sin(m))/4<A+B-r else (lo,m)
        s=math.sin(lo)/4
    P=np.array([(A,0),(A,B-r),(A-r,B),(0,B),(0,s),(s,0)]); x,y=P.T; area=abs(x@np.roll(y,-1)-y@np.roll(x,-1))/2; d=np.roll(P,-1,0)-P; N=np.stack([d[:,1],-d[:,0]],1)/np.hypot(*d.T)[:,None]; return P,N,(N*P).sum(1),area,r,s
def kernel(t): t=np.mod(t,2*math.pi); return (math.pi-t)*np.sin(t)/(2*math.pi)
def least(F,W,lam,mu):
    """R / greatest Phi. A fact is (list of (degrees, factor), right side)"""
    P=lam*dirs[0]+mu*dirs[1]; R=0.
    for (t,q),v in zip(F,W):
        if v: R+=v*q; P=P+v*sum(f*kernel(D-math.radians(x)) for x,f in t)
    return R/P.max()
def facts(n,x,g):
    """the ways to stop K at x and at x + 180, from the sides: sum l_i n_i = 0 gives sum l_i h(n_i) > sum l_i b_i"""
    P,N,b,_,r,s=S[n]; ang=np.degrees(np.arctan2(N[:,1],N[:,0])); at=lambda v:int(np.argmin(np.abs(np.mod(ang-v+180,360)-180))); i={v:at(v) for v in(0,45,90,180,225,270)}; assert all(abs((ang[i[v]]-v+180)%360-180)<1e-9 for v in i)
    H=lambda L,e:([(x+180*e+g*v,l) for v,l in L],sum(l*b[i[v]] for v,l in L)); W,V=[(0,1),(180,1)],[(45,1),(225,1)]; T1=[(45,1),(180,1/R2),(270,1/R2)]; T2=[(225,1),(0,1/R2),(90,1/R2)]
    return dict(W=[H(W,0)],T=[H(T1,1),H(T1,0)],V=[H(V,0)],S=[H(T2,0)],s=[H(T2,1)])
S={n:shape(n) for n in(1,2)}
def tables():
    n=0; low={}
    for l in open('square.txt'):
        if l[0]=='@': n=int(l[1:]); continue
        if l[0]=='#': continue
        k,u,v,lam,mu,*W=l.split(); 
        for t in np.linspace(float(u),float(v),60): F=[([(90,1),(270,1)],B),([(t,1),(t+180,1)],A)]+facts(n,t,-1)[k]; low[n,k]=min(low.get((n,k),9),least(F,map(float,W),float(lam),float(mu)))
    print('long curves:',{'%d%s'%k:round(v,5) for k,v in low.items()}); assert min(low.values())>1
def tree(text=None,say=True):
    L=(text or gzip.open('square.gz','rt').read()).split('\n'); p=0; low=9.; n=0; st=[facts(2,0,1)['S']+[([(0,-1),(180,-1)],-A),([(0,-1),(180,-1),(90,-1),(270,-1)],-2*A)]]
    while st:
        F=st.pop(); l=L[p].split(); p+=1
        if l[0]=='B': K=facts(2,int(l[1]),int(l[2])); st+=[F+K[k] for k in reversed('WTVSs')]
        else: W=[0]*len(F); [W.__setitem__(int(y.split(':')[0]),float(y.split(':')[1])) for y in l[3:]]; low=min(low,least(F,W,float(l[1]),float(l[2]))); n+=1
    assert p==len([l for l in L if l])
    if say: print('tree: %d leaves, least length %.6f'%(n,low)); assert low>1
    return low
def curves(m):
    """random convex curves as corners: polygons, boxes and lopsided ones"""
    k=rng.integers(3,14); t=np.sort(rng.random(k))*2*math.pi; r=1+rng.random()*rng.normal(size=k)*.3; P=np.stack([r*np.cos(t),r*np.sin(t)*rng.uniform(.3,1)],1); a=rng.random()*7; return P@np.array([[math.cos(a),-math.sin(a)],[math.sin(a),math.cos(a)]])
def length(P):
    from itertools import cycle
    h=(P@dirs).max(0); return h.mean()*2*math.pi            # Cauchy
def fits(P,N,b):
    """is there a move of P into the polygon N.x <= b: a corner of the feasible set"""
    q=b-(P@N.T).max(0); 
    for i in range(6):
        for j in range(i):
            d=N[i,0]*N[j,1]-N[i,1]*N[j,0]
            if abs(d)>1e-9:
                v=np.array([q[i]*N[j,1]-q[j]*N[i,1],N[i,0]*q[j]-N[j,0]*q[i]])/d
                if (N@v<=q+1e-12).all(): return True
    return False
def steps(M=12000):
    cnt=dict(blocked=0,U1=0,U2=0,U3=0,S=0); rot=np.array([[0,-1],[1,0]]); w45=1/R2; worst=9.
    for i in range(M):
        n=1+i%2; _,N,b,_,r,s=S[n]; P=curves(i); P=P/length(P)*rng.uniform(.93,1.12); t1=(A+B-r)/R2; t2=(A+B-s)/R2; a3=(A+B-r-s)/R2; h=lambda v:(P@np.array([math.cos(math.radians(v)),math.sin(math.radians(v))])).max(); w=lambda v:h(v)+h(v+180)
        H,H5=(w(0)+w(90))/4,(w(45)+w(135))/4; x=S[n][5]*4; x=math.asin(x); l=1/math.tan(x)-2; worst=min(worst,length(P)*(t1+l*a3/2)-(R2*H+(1+l)*H5))
        if max(w(0),w(90))>B: continue
        img=[Q for g in(1,-1) for e in range(4) for Q in [(P*[1,g])@np.linalg.matrix_power(rot,e).T]]
        if any(fits(Q,N,b) for Q in img): continue
        cnt['blocked']+=1; 
        if H>C: cnt['U1']+=1
        elif R2*H+H5>t1: cnt['U2']+=1
        elif H5>a3/2: cnt['U3']+=1
        else:
            tr=[(h(v)+h(v+90*g))/R2+h(v+45*g+180) for v in range(0,360,90) for g in(1,-1)]; assert max(tr)>t2,'a turn where no reason holds'; cnt['S']+=1; assert n==2,'shape 1 must not have this case'
    print('steps by hand on %d curves:'%M,cnt,'least slack of the bound for one turn %.2e'%worst); assert worst>-1e-6
if __name__=="__main__":
    for n in S: print('shape %d: area %.9f from its corners'%(n,S[n][3]))
    tables(); tree(); steps(); print('AGREES')
