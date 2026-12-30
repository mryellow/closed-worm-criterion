"""tilt_second.py <file.gz>: a second check of TILT.md, written apart from tilt.py, in 50 digits with its own sine. The rounding is under 1e-40 and the margin asked for is 1e-20."""
import sys,gzip
from decimal import Decimal as D, getcontext
getcontext().prec=50; PI=D('3.14159265358979323846264338327950288419716939937510582')
def sine(x):                                             # Taylor, 0 <= x <= pi
    if x>PI/2: x=PI-x
    s=u=x; k=1
    while abs(u)>D(10)**-48: u=-u*x*x/((k+1)*(k+2)); k+=2; s+=u
    return s
def main(f):
    L=[l.split() for l in gzip.open(f,'rt')]; n,F,kt,kp=map(int,L[0][1:5]); w2,ex=D(L[0][5]),D(L[0][6]); N=n*F; S=[sine(PI*i/N) for i in range(N+1)]
    q=1/(2*PI); al,be=S[(kt-kp)*F]/S[kt*F],S[kp*F]/S[kt*F]; t=q*(1+al+be)+ex; d=2*q*al+w2*be-t; area=(2*q*w2-d*d*S[kt*F]**2/(2*S[kp*F]*S[(kt-kp)*F]))/S[kt*F]; pos=0; leaves=0; least=D(9)
    def show(path,w):                                    # adds the weighted inequalities 'factors . h >= r' and compares with the sum over the places
        rows=[]
        for k,x,s in path:
            a,b,c=x%N,(x+s*kt*F)%N,(x+s*kp*F)%N; rows.append(({a:D(1)},q) if k=='W' else ({b:D(1)},w2/2) if k=='H' else ({a:al,b:be,c:D(1)},t))
        ang=sorted(set(range(0,N,F)).union(*(r for r,_ in rows))); m=len(ang); tot={}; rhs=D(0); add=lambda y,v:tot.__setitem__(y,tot.get(y,D(0))+v)
        for i,v in w:
            assert v>=0
            if i<m:
                y=ang[i]; u=ang[i-1] if i else ang[-1]-N; z=ang[i+1] if i<m-1 else ang[0]+N; assert u<y<z; add(u%N,v*S[z-y]); add(z%N,v*S[y-u]); add(y,-v*S[z-u])
            elif i<m+n-1: add((i-m+1)*F,v); add(0,-v)
            else:
                r,b=rows[i-m-n+1]; rhs+=v*b
                for y,g in r.items(): add(y,v*g)
        big=max(v for y,v in tot.items() if y%F==0); spill=sum((v for y,v in tot.items() if y%F and v>0),D(0)); return (rhs-spill/4)/(big*n*q)      # h <= 1/4
    def tree(path):
        nonlocal pos,leaves,least
        pos+=1; l=L[pos]
        if l[0]=='L':
            z=show(path,[(int(a),D(int(b))/10**9) for a,b in (x.split(':') for x in l[1:])]); assert z>1+D(10)**-20,(pos,z); leaves+=1; least=min(least,z)
        else:
            assert l[0]=='B' and l[2] in('1','-1')
            for k in 'THW': tree(path+[(k,int(l[1]),int(l[2]))])
    for a in 'TH':
        for b in 'TH': tree([(a,0,1),(b,0,-1)])
    assert pos==len(L)-1; print("ACCEPTED in 50 digits: area %.12f, %d leaves, least mean %.12f"%(area,leaves,least))
main(sys.argv[1])
