"""two_second.py <file.gz>: a second check of TWO.md, written apart from two.py, in 50 digits with its own sine. The margin asked for is 1e-20."""
import sys,gzip
from decimal import Decimal as D, getcontext
getcontext().prec=50; PI=D('3.14159265358979323846264338327950288419716939937510582'); O=D(0); I=D(1)
def sine(x):
    if x>PI/2: x=PI-x
    s=u=x; k=1
    while abs(u)>D(10)**-48: u=-u*x*x/((k+1)*(k+2)); k+=2; s+=u
    return s
def main(name):
    L=[l.split() for l in gzip.open(name,'rt')]; n,F,kt,kp=map(int,L[0][1:5]); w2,ex,d2=map(D,L[0][5:8]); h=n*F; N=2*h; S=[sine(PI*i/h) for i in range(h+1)]; st,sp,sd=S[kt*F],S[kp*F],S[(kt-kp)*F]; al,be=sd/st,sp/st; w1=1/PI
    support=al*w1+be*w2; d1=support-(w1/2*(1+al+be)+ex); assert 0<d2<=d1 and d1/sp<w2/st and d1/sd<w1/st; area=w1*w2/st-(d1*d1+d2*d2)*st/(2*sp*sd)
    # the shape by its six edges: direction (in fine steps) and greatest value of 'direction . point', from the middle of the parallelogram
    edge={'a':(0,w1/2),'b':(kt*F,w2/2),'A':(h,w1/2),'B':(h+kt*F,w2/2),'n':(kp*F,support/2-d1),'N':(h+kp*F,support/2-d2)}
    rel={'aA':(I,I),'bB':(I,I),'nN':(I,I),'nAB':(I,al,be),'Nab':(I,al,be)}                         # positive relations between the normals
    need={k:sum(f*edge[e][1] for e,f in zip(k,v)) for k,v in rel.items()}
    def over(k,x,s,limit=None,sign=1): return {(x+s*edge[e][0])%N:sign*f for e,f in zip(k,rel[k])},sign*(need[k] if limit is None else limit)
    def child(c,x,s):                                    # what holds in a child: the first of W, H, V, D, X, Y that stops K at both x and the half turn y
        y=x+h; un=lambda *a:over(*a,sign=-1); first=[('aA',x,s),('bB',x,s),('nN',x,s)]
        if c in 'WHV': i='WHV'.index(c); return [over(*first[i])]+[un(*q) for q in first[:i]]
        no=[un(*q) for q in first]; t1=need['nAB']; assert t1<=need['Nab']
        if c=='D': return [over('nAB',x,s),over('nAB',y,s)]+no
        # X: the second cut stops K at y. In the turn y, 'Nab' has the same three angles as 'nAB' at x. And 'nAB' does not stop K at y
        g,k=(y,y) if c=='X' else (x,x); return [over('Nab',g,s),over('nAB',k,s,sign=-1)]+no
    def gap(rows,w):
        used=set(range(0,N,F)).union(*(r for r,_ in rows)); ang=sorted(used); m=len(ang); tot=dict.fromkeys(ang,O); rhs=O
        for i,v in w:
            assert v>=0
            if i<m: y=ang[i]; u=ang[i-1] if i else ang[-1]-N; z=ang[i+1] if i<m-1 else ang[0]+N; assert u<y<z; tot[u%N]+=v*S[z-y]; tot[z%N]+=v*S[y-u]; tot[y]-=v*S[z-u]
            elif i<m+n-1: j=(i-m+1)*F; tot[j]+=v; tot[j+h]+=v; tot[0]-=v; tot[h]-=v
            else:
                r,b=rows[i-m-n+1]; rhs+=v*b
                for y,g in r.items(): tot[y]+=v*g
        big=max([O]+[v for y,v in tot.items() if y%F==0]); return rhs-sum((v for y,v in tot.items() if y%F and v>0),O)/2-big*n*w1
    pos=0; leaves=0; least=D(9)
    def tree(rows):
        nonlocal pos,leaves,least
        pos+=1; l=L[pos]
        if l[0]=='L': z=gap(rows,[(int(a),D(int(b))/10**8) for a,b in (q.split(':') for q in l[1:])]); assert z>D(10)**-20,(pos,z); leaves+=1; least=min(least,z)
        else:
            assert l[0]=='B' and l[2] in('1','-1')
            for c in 'WHVDXY': tree(rows+child(c,int(l[1]),int(l[2])))
    for p in 'HVDXY':
        for q in 'HVDXY': tree(child(p,0,1)+child(q,0,-1))
    assert pos==len(L)-1; print("ACCEPTED in 50 digits: area %.12f, %d leaves, least gap %.3e"%(area,leaves,least))
main(sys.argv[1])
