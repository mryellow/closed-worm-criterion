"""depth_second.py <table> [points per row]: a second check of a table of DEPTH.md, without the code of depth.py. The facts are read from the names in the table's headings.
The greatest value of Phi is exact at each point tested (arcs between its corners), but only random points and the ends of each row are tested. Needs numpy."""
import sys,re,numpy as np
from math import pi,sqrt,sin,cos,asin,radians as r,degrees
from multiprocessing import Pool
a=1/pi;c=a/2; X=[l.strip() for l in open(sys.argv[1]) if l.strip()]; P=next(l.split() for l in X if l[:2]=='P '); th,ph,z,d0,w2=map(float,P[1:6]); N=int(sys.argv[2]) if len(sys.argv)>2 else 100
al,be=sin(r(th-ph))/sin(r(th)),sin(r(ph))/sin(r(th)); t=c*(1+al+be)+z; k=sqrt(1/16-c*c)
F=c*(1-cos(r(d0)))+k*sin(r(d0)); al1=min(al,(be*(w2/2-c)-z)/F); rho=z/(1+be-al1); deep=lambda s:(c*(r(s)/2-sin(r(s)/2))+k*(1-cos(r(s)/2)))/(r(s)/2)
head={}
for l in X:
    m=re.match(r'# (\S+): (h\(0\)=c.*)',l)
    if m: assert head.setdefault(m[1],m[2].split(' | '))==m[2].split(' | ')
def fact(n,s):                               # (terms, y, either sign): sum of m h(v) >= y
    at=lambda q:s*float(q[:-1] or 1) if q[-1]=='s' else float(q)
    if n=='h(0)=c': return [(1,0)],c,True
    if n=='h(s)=c': return [(1,s)],c,True
    if n=='depth': return [(-1,(2*j+1)*s/16) for j in range(8)],-(c-rho)*r(s)/(2*sin(r(s)/16)),False
    m=re.fullmatch(r'h\((.*)\)<=c',n)
    if m:
        q=m[1]; v={'1':1,'s-1':s-1,'s/2':s/2,'s/4':s/4,'3s/4':.75*s,'ph':ph,'s-ph':s-ph}[q]; assert 0<=v<=s,(n,s); return [(-1,v)],-c,False
    m=re.fullmatch(r'([THN])([+-])\((.*)\)',n); x=at(m[3]); g=1 if m[2]=='+' else -1; assert 0<=x<=s+1e-9
    if m[1]=='H': return [(1,x+g*th)],w2/2,False
    q=1 if m[1]=='T' else -1; return [(q*al,x),(q*be,x+g*th),(q,x+g*ph)],q*t,False
def length(j):
    name,s,w=j; H=head[name]; assert len(H)==len(w); M=[];A=[];R=0
    for n,y in zip(H,w):
        if y: T,v,free=fact(n,s); assert y>0 or free; R+=y*v; M+=[y*m for m,_ in T]; A+=[r(u) for _,u in T]
    M=np.array(M);A=np.array(A); B=np.unique((A+pi/2)%pi); B=np.r_[B,B[0]+pi]; mid=(B[1:]+B[:-1])/2; S=np.sign(np.cos(mid[:,None]-A)); p=(S*M*np.cos(A)).sum(1);q=(S*M*np.sin(A)).sum(1)
    e=np.maximum(p*np.cos(B[:-1])+q*np.sin(B[:-1]),p*np.cos(B[1:])+q*np.sin(B[1:])); top=np.arctan2(q,p); top+=2*pi*np.ceil((B[:-1]-top)/(2*pi)); m=np.where(top<=B[1:],np.hypot(p,q),e).max(); assert R>0; return 4*R/m if m>0 else 9.
if __name__=='__main__':
    s1=th-2*degrees(asin(2*z/(be*cos(r(th/2))))); u,v=.01,2*d0; assert deep(u)<rho<deep(v)
    for _ in range(60): m=(u+v)/2; u,v=(m,v) if deep(m)<=rho else (u,m)
    s0=u; E=['%g'%(i/8) for i in range(1,8)]; D=2*d0
    # which facts each case may use: the dip (always), and what its name says
    T16={'T+(0s)','T-(1s)'}|{'T%s(%ss)'%(g,q) for g in '+-' for q in E}; ok={'T9i':T16,'A':{'H+(0s)','N+(0s)','H-(1s)','N-(1s)'},'B':{'H+(0s)','N+(0s)','T-(1s)'}}
    want=[('s'+n,s0,D) for n in['T9i','A','B']+['C:%s:+'%q for q in E]]+[('A',D,th-45),('B',D,s1)]+[('C:%s:+'%q,D,s1) for q in E]
    if len(P)>6:
        n,x,y=P[6],float(P[7]),float(P[8]); q={'T17i':16,'T33i':32}[n]; ok[n]=T16|{'T%s(%gs)'%(g,j/q) for g in '+-' for j in range(1,q)}; want+=[('T9i',D,x),(n,x,y),('T9i',y,s1)]+[('C:%g:+'%(j/q),x,y) for j in range(1,q) if j*8%q]
    else: want+=[('T9i',D,s1)]
    rows=[l.split() for l in X if l[0]!='#' and l[:2]!='P ']; assert {l[0] for l in rows}=={n for n,_,_ in want}; R=np.random.default_rng(4); J=[]; tag=[]
    for i,(n,lo,hi) in enumerate(want):
        n0=n.lstrip('s'); f=ok.get(n0) or {'T+(0s)','T-(1s)','H+(%ss)'%n0.split(':')[1],'N+(%ss)'%n0.split(':')[1]}
        for x in head[n]: assert x[0]=='h' or x in f or (x=='depth' and n[0]=='s'),(n,x)
        at=lo
        for l in rows:
            if l[0]==n:
                x,y=max(lo,float(l[1])),min(hi,float(l[2]))
                if x<y: assert x<=at+1e-9,n; at=max(at,y); J+=[(n,s,list(map(float,l[3:]))) for s in [x,y,*(x+(y-x)*R.random(N))]]; tag+=[i]*(N+2)
        assert at>=hi-1e-9,n
    with Pool(4) as p: g=np.array(p.map(length,J,200))
    tag=np.array(tag); best={}
    for i,(n,_,_) in enumerate(want): b='sC' if n[:2]=='sC' else 'C' if n[0]=='C' else n; best[b]=min(best.get(b,9),g[tag==i].min())
    q=al*a+be*w2-t; area=a*w2/sin(r(th))-q*q/2*(1/np.tan(r(ph))+1/np.tan(r(th-ph)))
    print('%d points, least lengths:'%len(J),', '.join('%s %.5f'%x for x in best.items())); print('area %.7f, rho0 %.6f, s0 %.3f, s1 %.3f'%(area,rho,s0,s1)); sys.exit(not g.min()>1)
