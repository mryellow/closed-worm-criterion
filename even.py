"""even.py <file>..: checks the two lists of EVEN.md for the cut angle p = 90/Q degrees. Plain double precision, with a margin 1e-9 where the rounding is under 1e-13.
  Q q s0        the cut is at 90/q degrees; two heights are 'far apart' from s0 degrees on
  M N.. : w..   part 1: the places N with f <= 0, and a weight for each T there, sign + then -, in 1/1000
  H lo hi w..   part 2, two heights: s from lo to hi degrees. Rows: height at 0, height at s, T at 0 (+, -), T at s (+, -)
  B lo hi w..   part 2, height and width: s from lo to hi. Rows: height at 0, width at s, T at 0, T at s, T at s/2 (+, -)"""
import sys,math
pi=math.pi; a=1/pi; b=math.sqrt(.25-a*a); c=a/2; EPS=1e-9; rad=math.radians; e=lambda x:(math.cos(x),math.sin(x))
NEAR=44.35                                               # degrees: A + B up to this is case 1 of EVEN.md, by hand
def rows(kind,s,p):                                      # (vectors, right side, does it turn with s)
    t=c*(1+math.cos(p)+math.sin(p)); T=lambda x,m:[([(math.cos(p)*e(x)[0],math.cos(p)*e(x)[1]),(math.sin(p)*e(x+pi/2)[0],math.sin(p)*e(x+pi/2)[1]),e(x+g)],t,m) for g in(p,-p)]
    if kind=='H': return [([e(pi/2)],b/2,0),([e(s+pi/2)],b/2,1)]+T(0,0)+T(s,1)
    return [([e(pi/2)],b/2,0),([e(s)],c,1)]+T(0,0)+T(s,1)+T(s/2,.5)
def widest(v):                                           # max |sum +-v|: the farthest corner of a zonogon
    v=sorted(((x,y) if y>0 or (y==0 and x>0) else (-x,-y) for x,y in v),key=lambda q:math.atan2(q[1],q[0])); x=sum(q[0] for q in v); y=sum(q[1] for q in v); m=math.hypot(x,y)
    for q in v: x-=2*q[0]; y-=2*q[1]; m=max(m,math.hypot(x,y))
    return m
def length(kind,lo,hi,w,p,cell=.05):                     # least length the weights force for s in [lo, hi] degrees
    n=max(1,math.ceil((hi-lo)/cell)); d=rad(hi-lo)/n/2; low=9
    for i in range(n):
        R=rows(kind,rad(lo)+(2*i+1)*d,p); m=widest([(x*k,y*k) for k,(vs,_,_) in zip(w,R) for x,y in vs]); m+=d*sum(k*g*sum(math.hypot(*v) for v in vs) for k,(vs,_,g) in zip(w,R)); low=min(low,4*sum(k*r for k,(_,r,_) in zip(w,R))/m)
    return low
def pattern(Q,N,w):                                      # sum f = sum w T + sum r f, r > 0 where f > 0 and r < 0 where f <= 0. Returns the least |r|
    n=2*Q; co,si=math.cos(rad(90/Q)),math.sin(rad(90/Q)); r=[1.]*n
    for k,i in enumerate(N):
        for x,d in zip(w[2*k:2*k+2],(1,-1)): r[i]-=co*x; r[(i+Q)%n]-=si*x; r[(i+d)%n]-=x
    return min(-r[j] if j in N else r[j] for j in range(n))
def check(text,say=True):
    L=[l.split() for l in text.strip().split('\n')]; assert L[0][0]=='Q'; Q,s0=int(L[0][1]),float(L[0][2]); assert Q%2==0; p=rad(90/Q); n=2*Q; seen=set(); m1=9
    for l in L[1:]:
        if l[0]!='M': continue
        k=l.index(':'); N=list(map(int,l[1:k])); w=[int(x)/1000 for x in l[k+1:]]; assert len(w)==2*len(N) and min(w)>=0 and max(w)>0; r=pattern(Q,N,w); assert r>EPS,'pattern %s: %.4f'%(N,r); m1=min(m1,r)
        for g in(1,-1):
            for z in range(n): seen.add(sum(1<<(g*i+z)%n for i in N))
    assert not seen or len(seen)==(1<<n)-1,'%d patterns missing'%((1<<n)-1-len(seen))      # a file may have none: EVEN.md proves part 1 by hand for every even Q. Then they are a second check
    out=[]
    for kind,lo,hi in(('H',s0,2*math.degrees(math.asin(a/b))),('B',(NEAR-s0)/2,math.degrees(math.asin(a/b)))):
        at=lo+EPS; low=9; k=0
        for l in L[1:]:
            if l[0]!=kind: continue
            u,v=float(l[1]),float(l[2]); w=list(map(int,l[3:])); assert u<=at,'%s: a gap at %.3f'%(kind,at); assert len(w)==(6 if kind=='H' else 8) and min(w)>=0 and max(w)>0; z=length(kind,u,v,w,p); assert z>1+EPS,'%s %g-%g: length %.5f'%(kind,u,v,z); low=min(low,z); at=max(at,v); k+=1
        assert at>=hi,'%s: ends at %.3f'%(kind,at); out.append((k,low))
    if say: print("p = %g: ACCEPTED. Part 1: %s. Part 2: two heights, %d weights, least length %.4f; height and width, %d weights, %.4f"%(90/Q,'least margin %.4f over %d patterns'%(m1,len(seen)) if seen else 'by hand',*out[0],*out[1]))
if __name__=="__main__":
    for f in sys.argv[1:]: check(open(f).read())
