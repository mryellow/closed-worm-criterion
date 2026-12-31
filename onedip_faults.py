"""onedip_faults.py <tables>: plants faults in the tables of onedip.py and exact.py. All must be refused. Half a minute on 6 processes."""
import sys
from multiprocessing import Pool
from onedip import *
import exact
ZP={'56.7':0.00663190,'57':.00704816,'58':.00849063,'59':.01000619}
def faults(t):
    L=[l for l in t.split('\n') if l]; P=L[0].split(); J=[]; ex=len(P)==6
    if ex:
        q=lambda i,d:' '.join(P[:i]+[str(float(P[i])+d)]+P[i+1:])
        J+=[('p + 0.05 deg',[q(1,.05)]+L[1:]),('p + 0.2 deg',[q(1,.2)]+L[1:]),('short dips 0.5 deg longer',[q(2,.25)]+L[1:]),('short dips 0.2 deg shorter',[q(2,-.1)]+L[1:]),('closed form 0.1 deg shorter',[q(5,-.1)]+L[1:]),('closed form begins later',[q(4,.1)]+L[1:]),('closed form 2 deg longer',[q(5,2)]+L[1:]),('closed form 6 deg earlier',[q(4,-6)]+L[1:])]
    for z in () if ex else (ZP[P[1]],float(P[2])-.0001): J.append(('allowance %.6f'%z,[' '.join(P[:2]+[repr(z)]+P[3:])]+L[1:]))
    J+=[] if ex else [('p + 0.2 deg',[' '.join([P[0],str(float(P[1])+.2)]+P[2:])]+L[1:]),('short dips 0.5 deg longer',[' '.join(P[:3]+[str(float(P[3])+.25)]+P[4:])]+L[1:]),('short dips 0.2 deg shorter',[' '.join(P[:3]+[str(float(P[3])-.1)]+P[4:])]+L[1:])]
    for i in range(1,len(L)):
        J.append(('row %d missing'%i,L[:i]+L[i+1:])); z=L[i].split(); f=(lambda y:float(y.split(':')[1])) if z[0]=='D' else float; j=max(range(3,len(z)),key=lambda j:f(z[j])); y=z[:]; y[j]=(z[j].split(':')[0]+':' if z[0]=='D' else '')+repr(f(z[j])/2); J.append(('row %d, half its greatest weight'%i,L[:i]+[' '.join(y)]+L[i+1:]))
    return J
def run(j):
    try: (exact.check if len(j[1][0].split())==6 else check)('\n'.join(j[1]),False,int(j[0].split('row ')[1].split(',')[0])-1 if 'half' in j[0] else None); return j[0]
    except AssertionError: return None
if __name__=="__main__":
    J=[(f+': '+n,L) for f in sys.argv[1:] for n,L in faults(open(f).read())]
    with Pool(6) as p: R=[x for x in p.map(run,J,chunksize=1) if x]
    print('%d faults planted, %d refused'%(len(J),len(J)-len(R)),R); assert not R
