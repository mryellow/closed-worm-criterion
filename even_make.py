"""even_make.py Q s0 out: finds the weights that even.py checks. Needs numpy and scipy. Nothing here is trusted. Used with (2, 20), (4, 10), (6, 10), (8, 10), (10, 10), (12, 8), (14, 8). The environment value GOAL is the length to reach."""
import sys,math,numpy as np
import even as E
from scipy.optimize import linprog
Q=int(sys.argv[1]); s0=float(sys.argv[2]); p=math.radians(90/Q); n=2*Q; c,s=math.cos(p),math.sin(p); o=["Q %d %g"%(Q,s0)]
for m in range(1,1<<n if Q in(4,6,8) else 1):      # the patterns are only a second check
    N=[i for i in range(n) if m>>i&1]
    if min(sum(1<<((g*i+k)%n) for i in N) for g in(1,-1) for k in range(n))!=m: continue
    T=[(i,d) for i in N for d in(1,-1)]; A=[];b=[]
    for j in range(n):
        co=np.array([c*(i==j)+s*((i+Q)%n==j)+((i+d)%n==j) for i,d in T]+[0.]); A.append(np.r_[-co[:-1],1] if j in N else np.r_[co[:-1],1]); b.append(-1 if j in N else 1)
    R=linprog(np.r_[np.zeros(len(T)),-1],A_ub=A,b_ub=b,bounds=[(0,50)]*len(T)+[(None,1)],method='highs'); o.append("M %s : %s"%(" ".join(map(str,N))," ".join(str(round(x*1000)) for x in R.x[:-1])))
G=np.radians(np.arange(0,180,.5))
def lp(kind,x):
    R=E.rows(kind,math.radians(x),p); r=linprog(np.full(len(G),4.),A_ub=-np.array([sum(np.abs(np.cos(G)*v[0]+np.sin(G)*v[1]) for v in vs) for vs,_,_ in R]),b_ub=[-y for _,y,_ in R],method='highs'); w=-r.ineqlin.marginals; return [max(0,round(z/w.max()*1000)) for z in w],r.fun
goal=float(__import__("os").environ.get("GOAL","1.0002"))      # a length to reach; closer to 1 for small angles
for kind,lo,hi in(('H',s0,2*math.degrees(math.asin(E.a/E.b))),('B',(E.NEAR-s0)/2,math.degrees(math.asin(E.a/E.b)))):
    at=math.floor(lo*100)/100; end=math.ceil(hi*100)/100
    while at<end:
        best=(at,None)
        for off in(0,.3,.7,1.2,2,3,4.5,6,8,10,13,16,20,25):
            w,v=lp(kind,min(at+off,end))
            if E.length(kind,at,at+.05,w,p)<=goal: continue
            l,h=at+.05,end
            if E.length(kind,at,h,w,p,.2)>goal: best=(h,w); break
            for _ in range(9):
                m=(l+h)/2
                if E.length(kind,at,m,w,p,.1)>goal: l=m
                else: h=m
            l=math.floor(l*100)/100
            if l>best[0]: best=(l,w)
        if best[1] is None: print("STUCK",Q,kind,at,lp(kind,at)[1]); sys.exit(1)
        o.append("%s %.2f %.2f %s"%(kind,at,best[0]," ".join(map(str,best[1])))); at=best[0]
open(sys.argv[3],'w').write("\n".join(o)+"\n"); print(Q,"written,",len(o),"lines")
