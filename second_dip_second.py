"""second_dip_second.py <file> [step]: a second check, written apart from second_dip.py, shifts.py and twodips.py. Not rigorous between points.
The proof is turned round here. For each leaf the facts are typed in again as plain inequalities on the support function; the weighted sum is a function of the direction u,
found from h(v) = integral of g(u - v) dS(u). It is sampled at 1,440 directions, at the two ends and the middle of the range of dip lengths (and every <step> deg if given)."""
import sys,gzip,numpy as np
from math import pi,sin,cos,radians,sqrt,isclose
from os import cpu_count
A=1/pi; C=A/2; T=np.linspace(0,2*pi,1440,endpoint=False)
def G(v): x=np.mod(T[None,:]-np.asarray(v)[:,None],2*pi); return (pi-x)*np.sin(x)/(2*pi)
class Sum:
    """adds up weight * (left side - right side) of facts 'left >= right'"""
    def __init__(o): o.v=[]; o.q=[]; o.R=0.
    def h(o,v,q): o.v.append(v); o.q.append(q)
    def wd(o,v,q): o.h(v,q); o.h(v+pi,q)
def terms(o,k,x,g,q,S):
    al,be,th,ph,t1,t2,w2,a3=S
    if k=='W': o.wd(x,q); o.R+=q*A
    elif k=='T': o.wd(x,q*al); o.wd(x+g*th,q*be); o.wd(x+g*ph,q); o.R+=q*2*t1
    elif k=='H': o.wd(x+g*th,q); o.R+=q*w2
    elif k=='V': o.wd(x+g*ph,q); o.R+=q*a3
    else:
        y=x if k=='S' else x+pi; o.h(y,q*al); o.h(y+g*th,q*be); o.h(y+g*ph+pi,q); o.R+=q*t2
def value(case,lam,mu,w,s,S):
    o=Sum(); be,th,ph=S[1],S[2],S[3]; i=0; w=dict(w); get=lambda j:w.get(j,0.); o.wd(0.,get(0)); o.R+=get(0)*A; o.wd(s,get(1)); o.R+=get(1)*A
    for k in range(1,16):
        q=get(k+1); assert q>=0
        if q: o.wd(k*s/16,-q); o.R-=q*A
    n=16; d=s/n; kp=d/sin(d/2); m0=get(17); assert m0>=0; i=18
    for k in range(n): o.wd((k+.5)*d,-m0*(2*be+2))
    o.R-=m0*kp*C*(2*be+2)*n
    for k in range(n):
        for sh,cj in((th,be),(-th,be),(ph,1.),(-ph,1.)):
            q=get(i); i+=1; assert 0<=q<=m0
            if q: o.wd((k+.5)*d+sh,-q*cj); o.R-=q*kp*C*cj
    for j,g,k in case:
        x=j*s/256 if j<=256 else s+(j-1000)*(pi-s)/64
        for kk in ('THVSs' if j<=256 else 'WTHVSs'):
            q=get(i); i+=1; assert q>=0
            if q: terms(o,kk,x,g,q if kk==k else -q,S)
            if kk==k: break
    assert not w or max(w)<i,'a weight with no fact'; F=np.array(o.q)@G(o.v)+lam*np.cos(T)+mu*np.sin(T); m=F.max(); return o.R/m if m>0 else (9. if o.R>0 else 0.)
def one(j):
    S,s0,s1,L,step,rect=j; pts=sorted({s0,(s0+s1)/2,s1}|(set(np.arange(s0,s1,step)) if step else set())); low=9.; pos=0; n=0
    def walk(case):
        nonlocal pos,low,n
        x=L[pos].split(); pos+=1
        if x[0]=='B':
            j,g=int(x[1]),int(x[2]); assert g*g==1 and (0<=j<=256 or 1001<=j<=1063)
            for k in ('THVSs' if j<=256 else 'WTHVSs'): walk(case+[(j,g,k)])
        else:
            assert x[0]=='L'; w=[(int(y.split(':')[0]),float(y.split(':')[1])) for y in x[3:]]; assert len(dict(w))==len(w)
            for p in pts: low=min(low,value(case,float(x[1]),float(x[2]),w,radians(p),S)); n+=1
            assert low>1,('length %.6f'%low,s0,case)
    walk([(0,1,'S')])
    for x,y in ('TT','TV','VV','TH','HV')+(() if s0>=rect-1e-9 else ('HH',)): walk([(0,1,x),(256,-1,y)])
    assert pos==len(L); return low,n
if __name__=="__main__":
    from multiprocessing import Pool
    t=(gzip.open(sys.argv[1],'rt') if sys.argv[1].endswith('.gz') else open(sys.argv[1])).read().split('\nD '); P=[float(x) for x in t[0].split()[1:]]; thd,phd,z,w2,d2,start=P; th,ph=radians(thd),radians(phd); al=sin(th-ph)/sin(th); be=sin(ph)/sin(th)
    t1=C*(1+al+be)+z; S=(al,be,th,ph,t1,al*A+be*w2-d2,w2,t1-d2); step=float(sys.argv[2]) if len(sys.argv)>2 else 0; J=[]; x=start
    for b in t[1:]:
        L=[l for l in b.split('\n') if l]; s0,s1=map(float,L[0].split()); assert s0<=x<s1 and (s1<=thd-45+1e-9 or s0>=thd-45-1e-9),('the ranges do not follow',x,s0); x=s1; J.append((S,s0,s1,L[1:],step,thd-45))
    assert x>=thd
    n1,n2=(lambda D:(D/al*sin(th)/sin(th),D/be*sin(th)/sin(th)))(al*A+be*w2-t1); area=(A*w2-((al*A+be*w2-t1)**2+d2**2)*1/(al*be)/2)/sin(th)          # a triangle of depth D cut from a corner has area D^2/(2 al be sin th)
    with Pool(max(1,(cpu_count() or 2)//2)) as p: R=p.map(one,J,chunksize=1)
    print("agrees: area %.7f, %d ranges from %g to %g deg, %d points, least length %.6f"%(area,len(J),start,x,sum(r[1] for r in R),min(r[0] for r in R)))
