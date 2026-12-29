"""certificate.py make <raw> <out> | check <file>: the finite part of ARGUMENT.md, in exact fractions.

A curve K with a centre, length 1, width exactly a at angle 0, longer than b in a direction p from acos(a/b) to 90 degrees, and with no copy. In K's own frame, with h its support function:
  root   h(1,0) >= a/2;  h(1,0) + h(0,1) + h(1,1) >= t;  h(1,0) + h(0,1) + h(1,-1) >= t, with t = (2 + sqrt2)/(2 pi) = a + b - s
  slice  h(u) >= (b/2) u.v for the ends u, v of the slice, and h(m) >= (b/2) min(m.u, m.v) for m between
  B      a turn (x, y): W h(x,y) >= a/2;  H h(-y,x) >= b/2;  T as the root, turned. One child for each.
  L      weights w >= 0 for the inequalities so far. Lemma: 4 sum w h(v) <= length * max |sum +-w v|. So a leaf shows length > 1 when 16 (sum w r)^2 > max^2.
The right sides only enter as lower bounds, from 3.14159265358979 < pi < 3.14159265358980. The file has whole numbers only."""
import sys,math
from fractions import Fraction as F
def bounds():
    p,q=F(314159265358979,10**14),F(314159265358980,10**14); D=10**15; down=lambda x:F(math.isqrt(x.numerator*D*D//x.denominator),D)      # root rounded down
    c=1/(2*q); b=down(F(1,4)-1/p**2); assert b*b<=F(1,4)-1/p**2; r2=down(F(2)); bh=down(F(1,4)-1/q**2)+F(1,D)
    return c,b/2,(2+r2)*c,(1/p)/b            # a/2, b/2, t from below; a/b from above
def dirs(t):                                 # whole t/8192 = tangent of half the angle
    n=8192**2+t*t; return F(8192**2-t*t,n),F(2*8192*t,n)
dot=lambda u,v:u[0]*v[0]+u[1]*v[1]
def widest2(v):                              # max |sum +-v|^2: the farthest corner of a zonogon, by turning through its edges
    v=[(x,y) if y>0 or (y==0 and x>0) else (-x,-y) for x,y in v if (x,y)!=(0,0)]
    if not v: return F(0)
    from functools import cmp_to_key; v.sort(key=cmp_to_key(lambda a,b:-1 if a[0]*b[1]-a[1]*b[0]>0 else (1 if a[0]*b[1]-a[1]*b[0]<0 else 0)))
    p=[sum(x for x,_ in v),sum(y for _,y in v)]; best=dot(p,p)
    for x,y in v: p=[p[0]-2*x,p[1]-2*y]; best=max(best,dot(p,p))
    return best
def three(e,t): n=(-e[1],e[0]); return [([e,n,(e[0]+n[0],e[1]+n[1])],t),([e,n,(e[0]-n[0],e[1]-n[1])],t)]
def child(r,e,c,h,t): return [([e],c)] if r==0 else [([(-e[1],e[0])],h)] if r==1 else three(e,t)
def leaf2(rows,w):
    assert len(w)==len(rows) and min(w)>=0 and max(w)>0; return 16*sum(x*r for x,(_,r) in zip(w,rows))**2/widest2([(x*v[0],x*v[1]) for x,(vs,_) in zip(w,rows) for v in vs])
def check(lines,say=True,over=None):
    c,h,t,ab=over or bounds(); L=iter(lines); slices=[]; low=[F(99)]; count=[0,0]
    def walk(rows):
        k,*x=next(L).split(); x=list(map(int,x))
        if k=='L':
            v=leaf2(rows,x); assert v>1,'a leaf with length^2 %.6f'%v; low[0]=min(low[0],v); count[0]+=1
        else:
            assert k=='B' and len(x)==1; count[1]+=1; e=dirs(x[0])
            for r in range(3): walk(rows+child(r,e,c,h,t))
    for l in L:
        k,*x=l.split(); assert k=='S'; u,m,v=map(dirs,map(int,x)); assert u[0]>m[0]>v[0] and min(u[1],m[1],v[1])>0      # all in the upper half plane, in order
        assert dot(u,v)>0; slices.append((u,v)); walk([([(F(1),F(0))],c)]+three((F(1),F(0)),t)+[([u],h*dot(u,v)),([v],h*dot(u,v)),([m],h*min(dot(m,u),dot(m,v)))])
    assert slices[0][0][0]>=ab and slices[-1][1][0]<=0 and all(p[1]==q[0] for p,q in zip(slices,slices[1:])),'the slices leave a gap'
    if say: print('ACCEPTED: %d slices, %d leaves, %d branches. Least length %.6f'%(len(slices),*count,math.sqrt(low[0])))
def make(raw,out):
    c,h,t,_=bounds(); L=iter(open(raw).read().split('\n')[:-1]); o=[]; half=lambda d:round(math.tan(math.radians(d)/2)*8192); k3=1/(2+math.sqrt(2))
    def walk(kinds,first):
        k,*x=next(L).split()
        if k=='B':                          # Rust turns K by th, so its x axis is the direction -th of K. A half turn changes nothing
            th=(-float(x[0])+math.pi/2)%math.pi-math.pi/2; o.append('B %d'%round(math.tan(th/2)*8192)); [walk(kinds+[r],False) for r in range(3)]
        else:                               # weights: steps in order (W and H one each, T two), then the slice's three. Those of T are for its mean
            w=list(map(float,x)); n=sum(2 if r==2 else 1 for r in kinds); s=w[n:]; q=[]; i=0
            for r in kinds:
                if r==2: q+=[w[i]*k3,w[i+1]*k3]; i+=2
                else: q.append(w[i]); i+=1
            q=q[:3]+[s[0],s[1],s[2]]+q[3:]; o.append('L '+' '.join(str(round(z*10000)) for z in q))
    for l in L:
        _,a,b=l.split(); a,b=float(a),float(b); o.append('S %d %d %d'%(half(a),half((a+b)/2),half(b))); walk([0,2],True)
    open(out,'w').write('\n'.join(o)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='make': make(*sys.argv[2:])
    else: check(open(sys.argv[2]).read().split('\n')[:-1])
