"""polygon.py <file.gz>: checks that a convex polygon holds a congruent copy of every closed curve of length 1, by the argument of TWO.md for any number of sides. 50 digits, own sine, margin 1e-20.
  P n F k:c ..   the sides: outward normal at k steps of 180/n degrees, offset c from the origin. Fine steps are F times smaller. Two of the sides must be parallel and at least 1/pi apart: the first such pair is the strip W
  B x s          a branch at the fine angles x, x+180 and sign s. Children: one for each parallel pair, then one for each two triangles (i, j): i stops K at x and j at x+180
  L i:w ..       a leaf: weights in 1e-8 for its rows: convexity at each angle used; width W at place j not under that at place 0, j = 1..n-1; the rows of the branches on the way
An obstruction is a smallest set of normals with a positive relation sum mu n = 0. It stops K when sum mu h > sum mu c. Each child also knows that the earlier obstructions, in order, do not stop K."""
import sys,gzip
from itertools import combinations
from decimal import Decimal as D, getcontext
getcontext().prec=50; PI=D('3.14159265358979323846264338327950288419716939937510582'); O=D(0)
def sine(x):
    if x>PI/2: x=PI-x
    s=u=x; k=1
    while abs(u)>D(10)**-48: u=-u*x*x/((k+1)*(k+2)); k+=2; s+=u
    return s
class Polygon:
    def __init__(o,l):
        n,F=int(l[1]),int(l[2]); o.n,o.F,o.h,o.N=n,F,n*F,2*n*F; o.S=[sine(PI*i/o.h) for i in range(o.h+1)]; o.side=[(int(a)*F,D(b)) for a,b in (x.split(':') for x in l[3:])]; k=[a for a,_ in o.side]; assert k==sorted(set(k)) and 0<=k[0] and k[-1]<o.N
        m=len(k); o.corner=[]
        for i in range(m):
            (a,c),(b,d)=o.side[i],o.side[(i+1)%m]; q=o.sin(b-a); assert 0<(b-a)%o.N<o.h; o.corner.append(((c*o.sin(b)-d*o.sin(a))/q,(d*o.cos(a)-c*o.cos(b))/q))
        assert all(o.cos(a)*x+o.sin(a)*y<=c+D(10)**-40 for a,c in o.side for x,y in o.corner); p=o.corner; o.area=sum(p[i-1][0]*p[i][1]-p[i][0]*p[i-1][1] for i in range(m))/2; assert o.area>0
        o.strip=[({a:D(1),b:D(1)},c+d) for (a,c),(b,d) in combinations(o.side,2) if b-a==o.h]; o.tri=[]
        for (a,c),(b,d),(e,f) in combinations(o.side,3):
            u,v,w=o.sin(e-b),o.sin(a-e),o.sin(b-a)
            if min(u,v,w)>D(10)**-30: t=max(u,v,w); o.tri.append(({a:u/t,b:v/t,e:w/t},(u*c+v*d+w*f)/t))
        assert o.strip and o.strip[0][1]>=1/PI
    def sin(o,i): i%=o.N; return o.S[i] if i<=o.h else -o.S[i-o.h]
    def cos(o,i): assert o.h%2==0; return o.sin(i+o.h//2)
    def children(o,x,s):
        put=lambda r,x:({(x+s*a)%o.N:u for a,u in r[0].items()},r[1]); no=lambda r:({a:-u for a,u in r[0].items()},-r[1]); W=[put(r,x) for r in o.strip]; A=[put(r,x) for r in o.tri]; B=[put(r,x+o.h) for r in o.tri]
        for i,r in enumerate(W): yield [r]+[no(q) for q in W[:i]]
        for i,a in enumerate(A):
            for j,b in enumerate(B): yield [a,b]+[no(q) for q in A[:i]+B[:j]+W]
def gap(o,rows,items):                                    # positive: the rows and 'sum of h over the 2n places <= n/pi' contradict each other. 0 <= h <= 1/2
    n,F,N,S=o.n,o.F,o.N,o.S; ang=sorted(set(range(0,N,F)).union(*(r for r,_ in rows))); m=len(ang); t=dict.fromkeys(ang,O); rhs=O
    for q in items:
        i,v=q.split(':'); i=int(i); v=D(int(v))/10**8; assert v>=0
        if i<m: y=ang[i]; u=ang[i-1] if i else ang[-1]-N; z=ang[i+1] if i<m-1 else ang[0]+N; t[u%N]+=v*S[z-y]; t[z%N]+=v*S[y-u]; t[y]-=v*S[z-u]
        elif i<m+n-1: j=(i-m+1)*F; t[j]+=v; t[j+o.h]+=v; t[0]-=v; t[o.h]-=v
        else:
            r,b=rows[i-m-n+1]; rhs+=v*b
            for y,g in r.items(): t[y]+=v*g
    big=max(O,max(v for y,v in t.items() if y%F==0)); return rhs-sum((v for y,v in t.items() if y%F and v>0),O)/2-big*n/PI
def check(lines,say=True):
    I=iter(lines); o=Polygon(next(I).split()); assert o.side[0][0]==0 and o.h in o.strip[0][0] and 0 in o.strip[0][0]; low=D(9); cnt=deep=0
    root=lambda s:list(o.children(0,s))[1:]                # at the place where the width W is least it does not stop K, or the mean is over 1/(2 pi) already
    for a in root(1):
        for b in root(-1):
            st=[(a+b,2)]
            while st:
                R,d=st.pop(); l=next(I).split(); deep=max(d,deep)
                if l[0]=='B': x,s=int(l[1]),int(l[2]); assert 0<=x<o.N and s in(1,-1); st+=[(R+r,d+1) for r in o.children(x,s)][::-1]
                else: assert l[0]=='L'; g=gap(o,R,l[1:]); assert g>D(10)**-20,'a leaf with gap %.2e'%g; low=min(low,g); cnt+=1
    assert next(I,None) is None,'lines left over'
    if say: print("ACCEPTED: %d sides, area %.9f, %d parallel pairs and %d triangles. %d leaves, at most %d deep, least gap %.2e"%(len(o.side),o.area,len(o.strip),len(o.tri),cnt,deep,low)); print("corners: "+" ".join("(%.6f, %.6f)"%p for p in o.corner))
if __name__=="__main__": check(l.rstrip('\n') for l in gzip.open(sys.argv[1],'rt'))
