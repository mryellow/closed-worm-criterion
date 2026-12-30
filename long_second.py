"""long_second.py long.txt .15: a second check of long.txt, written from LONG.md without the code of long.py. It tests points (A, B) on a grid, not the parts between them. Needs numpy."""
import numpy as np,math,sys
from multiprocessing import Pool
pi=math.pi;a=1/pi;b=math.sqrt(.25-a*a);d=math.radians
L=[l.split() for l in open(sys.argv[1])]; cells=L[2:]; step=float(sys.argv[2])
def rows(k,A,B,case):                     # list of (coef, angle array deg), rhs
    one=np.ones_like(A); x=B/2
    if k=='EB': return [(1,B)],a
    if k=='EA': return [(1,-A)],a
    if k[0]=='C': y=float(k[1:]); assert 0<y<180; return [(1,y*one)],b*math.sin(d(y))
    if k[0]=='D': return [(1,90*one),(-1,(90+float(k[1:]))*one)],0
    if k[:2]=='TB': s=float(k[2:]); assert 22.5<=s<180; return [(1,B-s),(math.sin(d(s)),B+90)],a*(math.cos(d(s))+math.sin(d(s)))
    if k[:2]=='TA': s=float(k[2:]); assert 22.5<=s<180; return [(1,-A+s),(math.sin(d(s)),-A+90)],a*(math.cos(d(s))+math.sin(d(s)))
    if k=='HB': return [(1,B+90)],a
    if k=='HA': return [(1,-A+90)],a
    if k=='XH': assert case=='H'; return [(1,x+90)],b
    if k=='XW': assert case=='W' and (A+x>=22.5-1e-9).all(); t=math.tan(d(22.5)); return [(1,x),(t,x+90)],a*(1+t)
    if k[:2]=='XT': assert case=='W'; s=float(k[2:]); assert 22.5<=s<180; return [(1,x-s),(math.sin(d(s)),x+90)],a*(math.cos(d(s))+math.sin(d(s)))
    raise ValueError(k)
g=np.arange(0,55.65+step,step); AA,BB=[z.ravel() for z in np.meshgrid(g,g)]; m=(AA<=BB)&(AA+BB>=44.3)&(AA+BB<=90)&(BB<=55.65); AA,BB=AA[m],BB[m]
def one(c):
    case,A0,B0,h=c[0],*map(float,c[1:4]); m=(abs(AA-A0)<=h+1e-9)&(abs(BB-B0)<=h+1e-9); A,B=AA[m],BB[m]
    if not len(A): return case,m,9.
    V=[];R=0
    for q in c[5:]:
        k,w=q.split(':'); w=int(w)/1000; assert k[0]=='E' or w>=0; r,y=rows(k,A,B,case); R+=w*y; V+=[(w*z,np.radians(v)) for z,v in r]
    best=np.full(len(A),-9.); us=[np.full(len(A),u) for u in np.radians(np.arange(0,180,.25))]+[v+pi/2 for _,v in V]
    # Phi is smooth between kinks, |Phi''|<=S there: a grid of .25 deg misses at most S*(.125deg)^2/2 of an inner maximum
    for u in us: best=np.maximum(best,sum(z*np.abs(np.cos(u-v)) for z,v in V))
    best+=sum(abs(z) for z,_ in V)*d(.25)**2/2
    assert R>0; return case,m,2*R/best
if __name__=='__main__':
    T={c:np.zeros(len(AA)) for c in 'HW'}; low=9
    with Pool(4) as p:
        for case,m,v in p.imap(one,cells): 
            low=min(low,np.min(v)); T[case][m]=np.maximum(T[case][m],v)
    print(len(AA),'points; least length H %.5f W %.5f; least over any cell %.5f; uncovered %d'%(T['H'].min(),T['W'].min(),low,(T['H']==0).sum()+(T['W']==0).sum()))
