"""twodips_second.py <table> [points per row]: a second check of a table of TWODIPS.md, without the code of twodips.py. It tests random points and the corners of each row, not all between them. Needs numpy."""
import sys,numpy as np
from math import pi,sqrt,sin,cos,asin,radians as r,degrees
from multiprocessing import Pool
a=1/pi;c=a/2;tau=2*pi; L=[l.split() for l in open(sys.argv[1]) if l[0]!='#']; th,ph,z,w2,d2,d0,ta=map(float,L[0][1:8]); N=int(sys.argv[2]) if len(sys.argv)>2 else 6
al,be=sin(r(th-ph))/sin(r(th)),sin(r(ph))/sin(r(th)); t1=c*(1+al+be)+z; t2=al*a+be*w2-d2; a3=t1-d2; eta=w2/2-c; etaV=a3/2-c
# a fact is (terms, y): sum of m h(v) >= y. Angles in degrees
W=lambda v,m=1:[(m,v),(m,v+180)]; no=lambda F:([(-m,v) for m,v in F[0]],-F[1])
T=lambda x,g:(W(x,al)+W(x+g*th,be)+W(x+g*ph),2*t1); H=lambda x,g:(W(x+g*th),w2); V=lambda x,g:(W(x+g*ph),a3); trio=lambda x,g,y:([(al,x),(be,x+g*th),(1,x+g*ph+180)],y); low=lambda x:no((W(x),a))
KIND={'T':lambda x,g:[T(x,g)],'H':lambda x,g:[no(T(x,g)),H(x,g)],'V':lambda x,g:[no(T(x,g)),no(H(x,g)),V(x,g)],'S':lambda x,g:[no(T(x,g)),no(H(x,g)),no(V(x,g)),trio(x,g,t2),no(trio(x+180,g,t1))],'.':lambda x,g:[]}
def facts(k,s,x):                            # and the places where a weight may have either sign
    F=[(W(0),a),(W(s),a)]+[low(v) for v in(1,s-1,s/2,s/4,.75*s)]; E=(0,1)
    if k=='T9i': return F+[T(0,1),T(s,-1)]+[T(f*s,g) for f in(.5,.25,.75,.125,.375,.625,.875) for g in(1,-1)]+[low(ph) if s>=ph else None,low(s-ph) if s>=ph else None],E
    if k[:2]=='R:': return F+[T(f*x,1) for f in(0,.25,.5,.75,1)]+KIND[k[2]](x,1)[1:4]+[T(s-f*x,-1) for f in(1,.75,.5,.25,0)],(0,1,11)
    return F+KIND[k[0]](0,1)+KIND[k[1]](s,-1),E
G=np.radians(np.arange(0,360,.1)); ker=lambda t:(pi-t)*np.sin(t)/tau
def length(q):
    k,s,x,w=q; F,E=facts(k,s,x); assert len(F)==len(w)-2,k; Q=0; M=[]; A=[]
    for i,(f,y) in enumerate(zip(F,w[2:])):
        if y: assert f is not None and (y>0 or i in E),(k,s); Q+=y*f[1]; M+=[y*m for m,_ in f[0]]; A+=[r(v)%tau for _,v in f[0]]
    M,A=np.array(M),np.array(A); assert Q>0 and abs(np.sum(M*np.exp(1j*A)))<1e-9*np.sum(abs(M))
    X=np.sort(np.concatenate([G,A])); phi=lambda X:sum(m*ker((X-v)%tau) for m,v in zip(M,A))+w[0]*np.cos(X)+w[1]*np.sin(X)
    f=phi(X); near=X[np.argsort(f)[-12:]]; Y=(near[:,None]+np.radians(np.linspace(-.1,.1,201))).ravel(); m=max(f.max(),phi(Y).max())     # every angle v is a point of X, and the top is looked at closely
    return Q/m if m>0 else 9.
if __name__=='__main__':
    s1=th-2*degrees(asin(2*z/(be*cos(r(th/2))))); R=np.random.default_rng(1); J=[]
    want=[('T9i',s1),('HH',th-45)]+[(k,s1) for k in('HT','VT','VH','VV','S.','R:H','R:V','R:S')]; assert {l[0] for l in L[1:]}=={k for k,_ in want}
    for k,hi in want:
        B=np.array([list(map(float,l[1:5])) for l in L[1:] if l[0]==k]); two=k[0]=='R'; S=2*d0+(hi-2*d0)*R.random(40000); q=R.random(40000)*two; S[:2]=2*d0,hi
        for i in range(0,40000,1000):          # the rows cover the range
            u,v=S[i:i+1000,None],q[i:i+1000,None]; assert ((B[:,0]-1e-6<=u)&(u<=B[:,1]+1e-6)&(B[:,2]<=v)&(v<=B[:,3])).any(1).all(),k
        for l in L[1:]:
            if l[0]==k:
                x0,x1,q0,q1=map(float,l[1:5]); w=list(map(float,l[5:])); n=N if two else 20*N
                J+=[(k,s,p*s,w) for s,p in [(x0,q0),(x1,q1),(x0,q1),(x1,q0)]+list(zip(x0+(x1-x0)*R.random(n),q0+(q1-q0)*R.random(n)))]
    D=r(d0); F=c*(1-cos(D))+sqrt(1/16-c*c)*sin(D); al1=min(al,(be*eta-z)/F,(etaV-z)/F); tT=(1-2*ta)/(2*be+2); A=1-2*al1*tT; K=np.linspace(0,3,30001); assert min(be*eta-d2/2,etaV)>z and s1>ph and a<a3 and a<w2
    bal=max((2*A*c*(x-sin(x))+2*c*np.max(A*K*(1-cos(x))-2*ta*(K-np.arctan(K)))-4*tT*z*x)/x for x in D*np.linspace(.005,1,200))
    d=np.radians(np.linspace((th-45)/2,degrees(asin(2*a)),200001)); o=r(th)-d; rect=np.min(2*((np.sin(o)-np.cos(o))*a+(np.cos(d)-np.sin(d))*w2)/np.sin(r(th)-2*d)); far=2*w2/max(sin(r(th)-asin(2*a)),cos(r(th/2)))
    def corner(p,q): (u,h),(v,k)=p,q; m=sin(v-u); return ((h*sin(v)-k*sin(u))/m,(k*cos(u)-h*cos(v))/m)
    lines=[(r(th)-pi,0),(0,a),(r(ph),t1),(r(th),w2),(pi,0),(pi+r(ph),-d2)]; C=[corner(lines[i],lines[(i+1)%6]) for i in range(6)]; area=sum(C[i-1][0]*C[i][1]-C[i][0]*C[i-1][1] for i in range(6))/2
    with Pool(4) as p: g=p.map(length,J,100)
    for k,_ in want: y=[x for x,j in zip(g,J) if j[0]==k]; print('%-4s %6d points, least length %.5f'%(k,len(y),min(y)))
    print('area %.7f. Short dips: worst balance %.2e (must be < 0). Longest dip %.3f. Rectangle step: least length %.8f, and %.4f beyond'%(area,bal,s1,rect,far)); print('corners',' '.join('%.10f %.10f'%v for v in C)); sys.exit(not(min(g)>1 and bal<0 and rect>1 and far>1))
