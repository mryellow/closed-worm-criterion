"""two.py <file.gz>: checks TWO.md, that a parallelogram with two opposite corners cut holds every closed curve of length 1. Plain double precision, margin 1e-9, rounding under 1e-12.
  P n F kt kp w2 ex d2   steps of 180/n degrees, fine steps F times smaller; the sides' normals kt steps apart, the cuts' kp steps from the first; strips 1/pi and w2 wide; first cut ex less deep than the circle allows, second d2 deep
  B x s                  a branch at the fine angles x, x+180 and sign s, with six children W, H, V, D, X, Y
  L i:w ..               a leaf: weights in 1e-8 for its rows, in this order: convexity at each angle used; width at place j not under that at place 0, j = 1..n-1; the rows of the branches on the way
Here h is the support function on 360 degrees, with no centre assumed. The angles used are the 2n places and those that the branches name. The first two levels are fixed: place 0, both signs, not W."""
import sys,math,gzip
pi=math.pi; c=.5/pi; EPS=1e-9; KINDS='WHVDXY'
class Shape:
    def __init__(o,l):
        n,F,kt,kp=map(int,l[1:5]); w2,ex,d2=map(float,l[5:8]); assert 0<kp<kt<=n/2 and F>0; o.n,o.F,o.H,o.G=n,F,n*F,2*n*F; o.KT,o.KP=kt*F,kp*F; o.S=[math.sin(pi*i/o.H) for i in range(o.H+1)]; th,ph=kt*pi/n,kp*pi/n; w1=1/pi; o.th=th; o.w2=w2
        o.al,o.be=math.sin(th-ph)/math.sin(th),math.sin(ph)/math.sin(th); full=o.al*w1+o.be*w2; o.t1=c*(1+o.al+o.be)+ex; d1=full-o.t1; o.t2=full-d2; o.a3=full-d1-d2; assert 0<d2<=d1
        o.sides=(w2/math.sin(th),w1/math.sin(th)); o.legs=[(d/math.sin(ph),d/math.sin(th-ph)) for d in(d1,d2)]; assert all(p<q for p,q in zip(o.legs[0],o.sides)); o.area=w1*w2/math.sin(th)-sum(p*q for p,q in o.legs)*math.sin(th)/2
    def rows(o,k,x,s):                                    # what child k knows: its own condition, and that the earlier ones fail. (angles with factors, right side): sum >= right side
        t,p,H=x+s*o.KT,x+s*o.KP,o.H; W=([(x,1),(x+H,1)],2*c); Hh=([(t,1),(t+H,1)],o.w2); V=([(p,1),(p+H,1)],o.a3); e=[(p,1),(x+H,o.al),(t+H,o.be)]; f=[(p+H,1),(x,o.al),(t,o.be)]; no=lambda r:([(y,-z) for y,z in r[0]],-r[1])
        if k=='W': return [W]
        if k=='H': return [Hh,no(W)]
        if k=='V': return [V,no(W),no(Hh)]
        if k=='D': return [(e,o.t1),(f,o.t1),no(W),no(Hh),no(V)]
        g,i=(e,f) if k=='X' else (f,e); return [(g,o.t2),no((i,o.t1)),no(W),no(Hh),no(V)]
def leaf(o,rows,items):                                   # if the sum of h over the 2n places is at most 2n c, the weighted rows give right side <= left side. The gap must be positive
    n,F,G,S=o.n,o.F,o.G,o.S; Y=sorted({*range(0,G,F),*(y%G for r,_ in rows for y,_ in r)}); m=len(Y); v=[0.]*m; r=0.; at={y:i for i,y in enumerate(Y)}
    for x in items:
        i,w=x.split(':'); i=int(i); w=int(w)*1e-8; assert w>=0 and 0<=i<m+n-1+len(rows)
        if i<m: y=Y[i]; a=Y[i-1]-(G if i==0 else 0); b=Y[(i+1)%m]+(G if i==m-1 else 0); v[i-1]+=w*S[b-y]; v[(i+1)%m]+=w*S[y-a]; v[i]-=w*S[b-a]
        elif i<m+n-1: j=(i-m+1)*F; v[at[j]]+=w; v[at[j+o.H]]+=w; v[0]-=w; v[at[o.H]]-=w
        else:
            q,z=rows[i-m-n+1]; r+=w*z
            for y,f in q: v[at[y%G]]+=w*f
    place=max(0.,max(v[i] for i in range(m) if Y[i]%F==0)); return (r-sum(max(0.,v[i]) for i in range(m) if Y[i]%F)/2)-place*2*n*c      # 0 <= h <= 1/2
def check(L,say=True):
    I=iter(L); o=Shape(next(I).split()); low=9; cnt=0; deep=0
    for a in KINDS[1:]:
        for b in KINDS[1:]:
            st=[(o.rows(a,0,1)+o.rows(b,0,-1),2)]
            while st:
                R,d=st.pop(); l=next(I).split(); deep=max(deep,d)
                if l[0]=='B': x,s=int(l[1]),int(l[2]); assert 0<=x<o.G and s in(1,-1); st+=[(R+o.rows(k,x,s),d+1) for k in KINDS[::-1]]
                else: assert l[0]=='L'; z=leaf(o,R,l[1:]); assert z>EPS,'a leaf with gap %.2e'%z; low=min(low,z); cnt+=1
    assert next(I,None) is None,'lines left over'
    if say: print("ACCEPTED: sides %.6f and %.6f at %g degrees, legs %.6f and %.6f, %.6f and %.6f, area %.7f. %d leaves, at most %d branches deep, least gap %.2e"%(*o.sides,math.degrees(o.th),*o.legs[0],*o.legs[1],o.area,cnt,deep,low))
if __name__=="__main__": check(gzip.open(sys.argv[1],'rt').read().strip().split('\n'))
