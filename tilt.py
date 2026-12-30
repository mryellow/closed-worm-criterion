"""tilt.py <file.gz>: checks TILT.md, that a parallelogram with one corner cut holds every closed curve of length 1. Plain double precision, margin 1e-9, rounding under 1e-12.
  P n F kt kp w2 ex   steps of 180/n degrees, fine steps F times smaller; sides' normals kt steps apart, the cut's normal kp steps from the first; strips 1/pi and w2 wide; the cut is ex less deep than the circle allows
  B x s               a branch at the fine angle x and sign s. Three children: T, H, W
  L i:w ..            a leaf: weights in 1e-9 for its rows, in this order: convexity at each angle used, in order; place j is not lower than place 0, j = 1..n-1; the branches on the way, in order
The angles used are the n places and those that the branches on the way name. The first two levels are fixed: at place 0, T or H for each sign."""
import sys,math,gzip,bisect
from itertools import product
pi=math.pi; c=.5/pi; EPS=1e-9
class Shape:
    def __init__(o,l):
        n,F,kt,kp=map(int,l[1:5]); w2,ex=map(float,l[5:7]); assert 0<kp<kt<=n/2 and F>0; o.n,o.F,o.G=n,F,n*F; o.g=pi/n/F; o.KT,o.KP=kt*F,kp*F; th,ph=kt*pi/n,kp*pi/n; o.th,o.ph,o.w1,o.w2=th,ph,1/pi,w2
        o.al,o.be=math.sin(th-ph)/math.sin(th),math.sin(ph)/math.sin(th); o.t=c*(1+o.al+o.be)+ex; o.d=d=o.al*o.w1+o.be*w2-o.t; o.sides=(w2/math.sin(th),o.w1/math.sin(th)); o.legs=(d/math.sin(ph),d/math.sin(th-ph)); assert d>0 and all(x<y for x,y in zip(o.legs,o.sides))
        o.area=o.w1*w2/math.sin(th)-o.legs[0]*o.legs[1]*math.sin(th)/2
    def row(o,k,x,s):                                    # the angles with their factors, and the right side
        G=o.G; return ([(x%G,1.)],c) if k=='W' else ([((x+s*o.KT)%G,1.)],o.w2/2) if k=='H' else ([(x%G,o.al),((x+s*o.KT)%G,o.be),((x+s*o.KP)%G,1.)],o.t)
def leaf(o,have,items):                                  # sum over places of h, over n c, at least this
    n,F,G,g=o.n,o.F,o.G,o.g; R=[o.row(*x) for x in have]; Y=sorted({*range(0,G,F),*(y for r,_ in R for y,_ in r)}); m=len(Y); v=[0.]*m; r=0.; at={y:i for i,y in enumerate(Y)}
    for x in items:
        i,w=x.split(':'); i=int(i); w=int(w)*1e-9; assert w>=0 and 0<=i<m+n-1+len(R)
        if i<m: y=Y[i]; a=Y[i-1]-(G if i==0 else 0); b=Y[(i+1)%m]+(G if i==m-1 else 0); v[i-1]+=w*math.sin((b-y)*g); v[(i+1)%m]+=w*math.sin((y-a)*g); v[i]-=w*math.sin((b-a)*g)
        elif i<m+n-1: v[at[(i-m+1)*F]]+=w; v[0]-=w
        else:
            q,z=R[i-m-n+1]; r+=w*z
            for y,f in q: v[at[y]]+=w*f
    place=max(v[i] for i in range(m) if Y[i]%F==0); assert place>0; return (r-sum(max(0,v[i]) for i in range(m) if Y[i]%F)/4)/place/(n*c)     # 0 <= h <= 1/4
def check(L,say=True):
    I=iter(L); o=Shape(next(I).split()); low=9; cnt=0; deep=0
    for a,b in product('TH',repeat=2):
        st=[((a,0,1),(b,0,-1))]
        while st:
            h=st.pop(); l=next(I).split(); deep=max(deep,len(h))
            if l[0]=='B': x,s=int(l[1]),int(l[2]); assert 0<=x<o.G and s in(1,-1); st+=[h+((k,x,s),) for k in 'WHT']
            else: assert l[0]=='L'; z=leaf(o,h,l[1:]); assert z>1+EPS,'a leaf with mean %.7f'%z; low=min(low,z); cnt+=1
    assert next(I,None) is None,'lines left over'
    if say: print("ACCEPTED: sides %.6f and %.6f at %g degrees, legs %.6f and %.6f, area %.7f. %d leaves, at most %d branches deep, least mean %.7f"%(*o.sides,math.degrees(o.th),*o.legs,o.area,cnt,deep,low))
if __name__=="__main__": check(gzip.open(sys.argv[1],'rt').read().strip().split('\n'))
