"""tdips_second.py <table> [step]: a second check of a table of TDIPS.md, without the code of tdips.py. It tests points of the one unknown, not the parts between them. Needs numpy."""
import sys,numpy as np
from math import pi,sqrt,sin,cos,asin,radians as r,degrees
from multiprocessing import Pool
a=1/pi;c=a/2; L=[l.split() for l in open(sys.argv[1]) if l[0]!='#']; th,ph,z,d0,ta,w2=map(float,L[0][1:7]); st=float(sys.argv[2]) if len(sys.argv)>2 else .05
al,be=sin(r(th-ph))/sin(r(th)),sin(r(ph))/sin(r(th)); t=c*(1+al+be)+z; eta=w2/2-c
T=lambda x,g:([(al,x),(be,x+g*th),(1,x+g*ph)],t); N=lambda x,g:([(-k,v) for k,v in T(x,g)[0]],-t); H=lambda x,g:([(1,x+g*th)],w2/2); low=lambda x,ok=True:([(-1,x)],-c if ok else None)
def facts(k,s):                              # the dip is [0,s]: h = c at the ends, h <= c between
    F=[([(1,0)],c),([(1,s)],c),low(1),low(s-1),low(s/2),low(s/4),low(.75*s)]
    if k=='T9i': return F+[T(0,1),T(s,-1)]+[T(f*s,g) for f in(.5,.25,.75,.125,.375,.625,.875) for g in(1,-1)]+[low(ph,s>=ph),low(s-ph,s>=ph)]
    if k=='A': return F+[H(0,1),N(0,1),H(s,-1),N(s,-1)]
    if k=='B': return F+[H(0,1),N(0,1),T(s,-1)]
    x=float(k.split(':')[1])*s; assert k[0]=='C' and k[-1]=='+'; return F+[T(0,1),T(s,-1),H(x,1),N(x,1)]
U=np.radians(np.arange(0,180,.1))
def length(q):
    k,s,w=q; F=facts(k,s); assert len(F)==len(w); R=0;V=[]
    for i,((v,y),x) in enumerate(zip(F,w)):
        if x: assert (x>0 or i<2) and y is not None; R+=x*y; V+=[(x*m,r(u)) for m,u in v]
    X=np.concatenate([U]+[[u+pi/2] for _,u in V]); f=sum(m*np.abs(np.cos(X-u)) for m,u in V); e=sum(abs(m) for m,_ in V)*r(.1)**2/8
    if R>0 and f.max()+e<=0: return 9.
    # near a flat top the grid error e can be larger than the margin when the weights are large: then look closer round the top
    if 4*R<=f.max()+e:
        y=X[np.argsort(f)[-40:]]; Y=(y[:,None]+np.radians(np.linspace(-.1,.1,401))).ravel(); f=np.r_[f.max(),sum(m*np.abs(np.cos(Y-u)) for m,u in V)]; e/=4e4
    assert R>0; return 4*R/(f.max()+e)
if __name__=='__main__':
    s1=th-2*degrees(asin(2*z/(be*cos(r(th/2))))); want=[('T9i',2*d0,s1),('A',2*d0,th-45),('B',2*d0,s1)]+[('C:%g:+'%(i/8),2*d0,s1) for i in range(1,8)]; J=[]
    u=np.radians(np.arange(0,180,.01))       # 1a: the greatest Phi
    for E in np.arange(.5,40,1.3): e,q=r(E),r(th); f=np.abs(np.cos(u-q))-np.abs(np.cos(u-q+e))+np.abs(np.cos(u+e))-np.abs(np.cos(u)); assert abs(f.max()-4*sin(e/2)*cos(q/2))<1e-6
    for k,lo,hi in want:
        at=lo
        for l in L[1:]:
            if l[0]==k: x,y=float(l[1]),float(l[2]); assert x<=at+1e-6; at=max(at,y); J+=[(k,s,list(map(float,l[3:]))) for s in np.r_[np.arange(x,y,st),y]]
        assert at>=hi-1e-6,k
    assert {l[0] for l in L[1:]}=={k for k,_,_ in want}
    D=r(d0); F=c*(1-cos(D))+sqrt(1/16-c*c)*sin(D); al1=min(al,(be*eta-z)/F); tT=(1-2*ta)/(2*be+2); A=1-2*al1*tT; K=np.linspace(0,3,30001); assert be*eta>z and s1>ph
    bal=max((2*A*c*(x-sin(x))+2*c*np.max(A*K*(1-cos(x))-2*ta*(K-np.arctan(K)))-4*tT*z*x)/x for x in D*np.linspace(.005,1,200))
    d=np.radians(np.linspace((th-45)/2,degrees(asin(2*a)),200001)); q=r(th)-d; rect=np.min(2*((np.sin(q)-np.cos(q))*a+(np.cos(d)-np.sin(d))*w2)/np.sin(r(th)-2*d)); far=2*w2/max(sin(r(th)-asin(2*a)),cos(r(th/2)))
    def corner(p,q): (u,h),(v,k)=p,q; m=sin(v-u); return ((h*sin(v)-k*sin(u))/m,(k*cos(u)-h*cos(v))/m)
    lines=[(0,a),(r(ph),t),(r(th),w2),(pi,0),(pi+r(th),0)]; V=[corner(lines[i],lines[(i+1)%5]) for i in range(5)]; area=abs(sum(V[i-1][0]*V[i][1]-V[i][0]*V[i-1][1] for i in range(5)))/2
    with Pool(4) as p: g=p.map(length,J,50)
    for k,_,_ in want: print('%-10s least length %.5f'%(k,min(x for x,j in zip(g,J) if j[0]==k)))
    print('area %.7f. Short dips: worst balance %.2e (must be < 0). Longest dip %.3f. Rectangle step: least length %.8f, and %.4f beyond'%(area,bal,s1,rect,far)); print('corners',' '.join('%.10f %.10f'%v for v in V)); sys.exit(not(min(g)>1 and bal<0 and rect>1 and far>1))
