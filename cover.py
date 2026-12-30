"""cover.py <file>: checks COVER.md, that a rectangle with one corner cut holds every closed curve of length 1. Plain double precision, margin 1e-9, rounding under 1e-12.
  P p q m z       the cut is at 90p/q degrees and z less deep than the circle allows. Part 1 uses n = 2qm places, 180/n degrees apart
  B i | L row:w   part 1, a tree: at place i the cut blocks (first child) or the width does (second). A leaf has weights, in 1e-7, for rows 'row . h >= right side':
                  Wi: h(i) >= c.  Ti,j: cos h(i) + sin h(i+90) + h(i + j p) >= t.  Ci,j: h(i+j) + h(i-j) - 2 cos(j step) h(i) >= 0.  Mi: h(i) >= h(0)
  E s0 v0         part 2: two heights from s0 on, height and width from v0 on, and the pocket below both
  H, V lo hi w..  one angle, as H and B of even.py
  X u v s d w..   the pocket, a cube with side d from (u, v, s). Rows: height at 0 and s, width at -u and s+v, T at 0, s, -u, s+v (+, -)"""
import sys,math,re
from even import a,b,c,e,rad,widest,EPS,pi
def setup(l):
    P,Q,m=map(int,l[1:4]); z=float(l[4]); p=pi/2*P/Q; co,si=math.cos(p),math.sin(p); t=c*(1+co+si)+z; d=a*co+b*si-t; assert z>=0 and d/co<=a and d/si<=b; return P,Q,m,p,co,si,t,a*b-d*d/(2*co*si),(d/co,d/si)
def part1(L,P,Q,m,co,si,t):
    n=2*Q*m; q=Q*m; k=P*m; I=iter(L); low=[9.]; cnt=[0]
    def leaf(items,have):
        v=[0.]*n; r=0.
        for x in items:
            g=re.fullmatch(r'([WTCM])(\d+),(-?\d+):(\d+)',x); K,i,j,w=g[1],int(g[2]),int(g[3]),int(g[4])*1e-7; assert i<n
            if K=='W': assert (i,'W') in have; v[i]+=w; r+=w*c
            elif K=='T': assert (i,'T') in have and j in(1,-1); v[i]+=w*co; v[(i+q)%n]+=w*si; v[(i+j*k)%n]+=w; r+=w*t
            elif K=='C': assert 0<j<q; v[(i+j)%n]+=w; v[(i-j)%n]+=w; v[i]-=2*w*math.cos(j*pi/n)
            else: v[i]+=w; v[0]-=w
        x=r/max(v)/(n*c); assert max(v)>0 and x>1+EPS,'a leaf of part 1 with mean %.7f'%x; low[0]=min(low[0],x); cnt[0]+=1       # h >= 0, so sum h >= sum v h / max v >= r / max v
    def walk(have):
        l=next(I)
        if l[0]=='L': leaf(l[1:],have)
        else: assert l[0]=='B'; i=int(l[1]); assert 0<=i<n; walk(have|{(i,'T')}); walk(have|{(i,'W')})
    walk({(0,'T')}); assert next(I,None) is None; return cnt[0],low[0]
def T(x,p,t,m): co,si=math.cos(p),math.sin(p); f,g=e(x),e(x+pi/2); return [([(co*f[0],co*f[1]),(si*g[0],si*g[1]),e(x+y)],t,m) for y in(p,-p)]
def rows1(kind,s,p,t):
    if kind=='H': return [([e(pi/2)],b/2,0),([e(s+pi/2)],b/2,1)]+T(0,p,t,0)+T(s,p,t,1)
    return [([e(pi/2)],b/2,0),([e(s)],c,1)]+T(0,p,t,0)+T(s,p,t,1)+T(s/2,p,t,.5)
def rowsX(u,v,s,p,t): return [([e(pi/2)],b/2,0),([e(s+pi/2)],b/2,1),([e(-u)],c,1),([e(s+v)],c,2)]+T(0,p,t,0)+T(s,p,t,1)+T(-u,p,t,1)+T(s+v,p,t,2)
def bound(R,w,d):                                        # least length for all angles within d of these: a row turns by at most (its number) * d
    m=widest([(x*k,y*k) for k,(vs,_,_) in zip(w,R) if k for x,y in vs])+d*sum(k*g*sum(math.hypot(*v) for v in vs) for k,(vs,_,g) in zip(w,R)); return 4*sum(k*r for k,(_,r,_) in zip(w,R))/m
def line(kind,lo,hi,w,p,t,cell=.05): n=max(1,math.ceil((hi-lo)/cell)); d=rad(hi-lo)/n/2; return min(bound(rows1(kind,rad(lo)+(2*i+1)*d,p,t),w,d) for i in range(n))
TH=math.degrees(math.atan(a/b)); TOP=math.degrees(math.asin(a/b))
def cube(u,v,s,d,w,p,t,parts=4):                         # sub-cubes that lie in u+v+s < TH, or in u > v (the mirror), are not needed
    h=d/parts; low=9
    for i in range(parts):
        for j in range(parts):
            for k in range(parts):
                x,y,q=u+i*h,v+j*h,s+k*h
                if x+y+q+3*h<TH-EPS or x>=y+h: continue
                low=min(low,bound(rowsX(rad(x+h/2),rad(y+h/2),rad(q+h/2),p,t),w,rad(h/2)))
    return low
def check(text,say=True):
    L=[l.split() for l in text.strip().split('\n')]; P,Q,m,p,co,si,t,area,legs=setup(L[0]); i=next(k for k,l in enumerate(L) if l[0]=='E'); n1,l1=part1(L[1:i],P,Q,m,co,si,t); s0,v0=map(float,L[i][1:3]); out=[]; ok=lambda w,n:len(w)==n and min(w)>=0 and max(w)>0
    for kind,lo,hi in(('H',s0,2*TOP),('V',v0,TOP)):
        at=lo+EPS; low=9; k=0
        for l in L[i+1:]:
            if l[0]!=kind: continue
            x,y=float(l[1]),float(l[2]); w=list(map(int,l[3:])); assert x<=at,'%s: a gap at %.3f'%(kind,at); assert ok(w,6 if kind=='H' else 8); g=line(kind,x,y,w,p,t); assert g>1+EPS,'%s %g-%g: length %.5f'%(kind,x,y,g); low=min(low,g); at=max(at,y); k+=1
        assert at>=hi,'%s: ends at %.3f'%(kind,at); out+=[k,low]
    unit=.25; have=set(); low=9; k=0
    for l in L[i+1:]:
        if l[0]!='X': continue
        x=list(map(float,l[1:5])); w=list(map(int,l[5:])); assert ok(w,12) and all((y/unit)%1==0 for y in x) and x[3]>0; g=cube(*x,w,p,t); assert g>1+EPS,'cube %s: length %.5f'%(x,g); low=min(low,g); k+=1; z=[int(y/unit) for y in x]
        have.update((A,B,C) for A in range(z[0],z[0]+z[3]) for B in range(z[1],z[1]+z[3]) for C in range(z[2],z[2]+z[3]))
    for A in range(math.ceil(v0/unit)):
        for B in range(A,math.ceil(v0/unit)):
            for C in range(max(0,math.floor(TH/unit)-A-B-3),math.ceil(s0/unit)): assert (A,B,C) in have,'the pocket has a hole at %g %g %g'%(A*unit,B*unit,C*unit)
    if say: print("ACCEPTED: p = %.4f, legs %.6f and %.6f, area %.7f. Part 1: %d leaves, least mean %.6f. Part 2: %d + %d ranges, least length %.4f and %.4f; pocket %d cubes, %.4f"%(math.degrees(p),*legs,area,n1,l1,out[0],out[2],out[1],out[3],k,low))
if __name__=="__main__": check(open(sys.argv[1]).read())
