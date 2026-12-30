"""long.py long.txt: checks a list of weights for LONG.md.  Plain double precision; the least margin asked is 1e-6, the rounding is under 1e-12.

File:  P p0 s1 s2 ..     the cut angle is at most p0 degrees; the turned steps s_i >= p0
       G size            the squares of this size (degrees) that meet the region are the top cells, on the lattice from 0
       c A B h n k:w ..  case c (H or W), a square cell with centre (A, B) and half width h, cut in n x n equal parts; weight w/1000 for the fact k
For each part the weights give |K| > 1 by the lemma, for every (A, B) in the part.  The cells must cover the region
0 <= A <= B <= 55.65, 44.3 <= A + B <= 90, for both cases.

A fact is (terms, rhs, kind): sum of coef * w(angle) >= rhs (kind '>') or == rhs (kind '=').
An angle is (group, offset in degrees): group 'B' turns with B, 'A' with -A, 'X' with x0 = B/2, '0' is fixed."""
import sys,math
pi=math.pi; a=1/pi; b=math.sqrt(.25-a*a); rad=math.radians
GROUPS=('0','B','A','X')
def base(group,A,B): return {'0':0.,'B':B,'A':-A,'X':B/2}[group]
def Tstar(g,sg,s):                     # w(x + sg s) + sin s * w(x + 90) >= a (cos s + sin s)
    return ([(1.,(g,sg*s)),(math.sin(rad(s)),(g,90.))], a*(math.cos(rad(s))+math.sin(rad(s))), '>')
def facts(case,p0,S):
    """All facts by name, for the case 'H' or 'W'. LONG.md proves them for every cut angle p <= p0, where p0 <= min S."""
    assert 0<p0<=min(S) and max(S)<180
    F={}; t0=math.tan(rad(p0))
    F['EB']=([(1.,('B',0.))],a,'='); F['EA']=([(1.,('A',0.))],a,'=')                     # fact 1: the widths at B and -A are a
    for y in range(20,161,5): F['C%d'%y]=([(1.,('0',float(y)))],b*math.sin(rad(y)),'>')    # fact 2: the chord, w(y) >= b sin y
    for d in (1,2,5,10,20,30,45):                                                         # fact 3: the greatest width, w(90) - w(90 +- d) >= 0
        for sg in (1,-1): F['D%+d'%(sg*d)]=([(1.,('0',90.)),(-1.,('0',90.+sg*d))],0.,'>')
    for s in S: F['TB%g'%s]=Tstar('B',-1,s); F['TA%g'%s]=Tstar('A',1,s)                    # fact 4: T* at the two ends, inwards
    F['HB']=([(1.,('B',90.))],a,'>'); F['HA']=([(1.,('A',90.))],a,'>')                    # fact 5: the heights at the ends are over a
    if case=='H': F['XH']=([(1.,('X',90.))],b,'>')                                        # case H: the height at x0 is over b
    else:
        F['XW']=([(1.,('X',0.)),(t0,('X',90.))],a*(1+t0),'>')                             # case W, fact 6: w(x0) + tan p0 * h(x0) >= a (1 + tan p0)
        for s in S: F['XT%g'%s]=Tstar('X',-1,s)                                           #         fact 7: T* at x0, towards -A
    return F
def combine(F,lam):
    """Net coefficient for each (group, offset), and the right side."""
    c={}; R=0.
    for k,l in lam.items():
        terms,r,kind=F[k]; assert kind=='=' or l>=0, k
        R+=l*r
        for co,(g,o) in terms: c[(g,o%180.)]=c.get((g,o%180.),0.)+l*co
    return c,R
def piecewise(dirs):
    """dirs: list of (coef, angle in radians). Phi(u) = sum coef |cos(u - angle)| on [0, pi). Returns (max Phi, max |Phi'|), exact up to rounding."""
    dirs=[(c,t%pi) for c,t in dirs if c!=0.]
    if not dirs: return 0.,0.
    kinks=sorted(set([(t+pi/2)%pi for _,t in dirs]+[0.])); kinks.append(pi)
    mx=-1e9; ml=0.
    for i in range(len(kinks)-1):
        lo,hi=kinks[i],kinks[i+1]
        if hi-lo<1e-15: continue
        m=(lo+hi)/2; vx=vy=0.
        for c,t in dirs:
            sg=1. if math.cos(m-t)>0 else -1.
            vx+=c*sg*math.cos(t); vy+=c*sg*math.sin(t)
        n=math.hypot(vx,vy); ang=math.atan2(vy,vx)
        f=lambda u:vx*math.cos(u)+vy*math.sin(u); g=lambda u:abs(-vx*math.sin(u)+vy*math.cos(u))
        mx=max(mx,f(lo),f(hi)); ml=max(ml,g(lo),g(hi))
        for k in (-2,-1,0,1,2):
            if lo<=ang+k*pi<=hi and f(ang+k*pi)>0: mx=max(mx,n)
            if lo<=ang+pi/2+k*pi<=hi: ml=max(ml,n)
    return mx,ml
def bound(F,lam,A,B,half):
    """Least length that the weights force for every (A', B') with |A'-A|, |B'-B| <= half (degrees). Returns (bound, R, max Phi, slack per degree)."""
    c,R=combine(F,lam)
    alld=[(co,rad(base(g,A,B)+o)) for (g,o),co in c.items()]
    mx,_=piecewise(alld)
    lip={}
    for G in ('B','A','X'):
        _,lip[G]=piecewise([(co,rad(o)) for (g,o),co in c.items() if g==G])
    sens=(lip['B']+lip['A']+lip['X']/2)*rad(half)
    return (2*R/(mx+sens) if mx+sens>0 else float('inf')),R,mx,sens
S1=44.3; BMAX=55.65; EPS=1e-6
def meets(A,B,h):                 # the square meets the region: no side of either separates them
    return A+h>=0 and A-h<=45 and B+h>=S1/2 and B-h<=BMAX and A-h<=B+h and A+B+2*h>=S1 and A+B-2*h<=90
def valid(k,A,B,h,p0):            # is the fact proved for every point of the cell in the region? Only fact 6 has a condition: p <= B/2 + A
    return k!='XW' or p0<=max((B-h)/2+max(0,A-h), S1-(B+h)/2)
def parts(A,B,h,n):
    for x in range(n):
        for y in range(n):
            a2,b2=A-h+(2*x+1)*h/n,B-h+(2*y+1)*h/n
            if meets(a2,b2,h/n): yield a2,b2
def covered(done,c,A,B,h):
    if not meets(A,B,h) or (c,round(A,9),round(B,9),round(h,9)) in done: return True
    return h>1e-3 and all(covered(done,c,A+dx*h/2,B+dy*h/2,h/2) for dx in(-1,1) for dy in(-1,1))
def check(text,say=True):
    L=[l.split() for l in text.strip().split('\n')]; assert L[0][0]=='P' and L[1][0]=='G'
    p0=float(L[0][1]); S=tuple(map(float,L[0][2:])); size=float(L[1][1]); assert p0<=S1
    F={c:facts(c,p0,S) for c in 'HW'}; done=set(); low=9; n_parts=0
    for l in L[2:]:
        c,A,B,h,n=l[0],float(l[1]),float(l[2]),float(l[3]),int(l[4]); assert c in 'HW' and h>0 and n>=1
        lam={x.split(':')[0]:int(x.split(':')[1])/1000 for x in l[5:]}
        for k,v in lam.items():
            assert k in F[c],'unknown fact %s'%k; assert F[c][k][2]=='=' or v>=0,'negative weight for %s'%k; assert valid(k,A,B,h,p0),'%s is not valid on the cell %s %g %g %g'%(k,c,A,B,h)
        for a2,b2 in parts(A,B,h,n):
            v,R,_,_=bound(F[c],lam,a2,b2,h/n); assert R>0 and v>1+EPS,'cell %s %g %g %g, part at %g %g: length %.6f'%(c,A,B,h,a2,b2,v); low=min(low,v); n_parts+=1
        done.add((c,round(A,9),round(B,9),round(h,9)))
    k=0
    while k*size<=BMAX:
        j=0
        while j*size<=BMAX:
            for c in 'HW': assert covered(done,c,(k+.5)*size,(j+.5)*size,size/2),'not covered: case %s near A = %g, B = %g'%(c,(k+.5)*size,(j+.5)*size)
            j+=1
        k+=1
    if say: print('p <= %g: ACCEPTED. %d cells, %d parts, least length %.4f'%(p0,len(L)-2,n_parts,low))
    return low
if __name__=="__main__":
    for f in sys.argv[1:]: check(open(f).read())
