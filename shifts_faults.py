"""shifts_faults.py <table>: plants faults in the table and asks that shifts.py refuses each. Three processes."""
import sys,random
from multiprocessing import Pool
from shifts import check
text=open(sys.argv[1]).read(); L=text.strip().split('\n'); iP=next(i for i,l in enumerate(L) if l[0]=='P'); R=random.Random(3)
fams={}
for i,l in enumerate(L):
    if l[0] not in '#P': fams.setdefault(l.split()[0],[]).append(i)
def swap(i,f): M=L[:]; M[i]=f(M[i]); return '\n'.join(M)
def field(l,k,g): x=l.split(); x[k]=repr(g(float(x[k]))); return ' '.join(x)
def big(i): x=L[i].split(); return max(range(7,len(x)),key=lambda k:abs(float(x[k])))
def mpart(i):
    """the place of a part of the fact M with a weight (the parts are the last 64 numbers of a row, M0 is just before them)"""
    x=L[i].split(); c=[k for k in range(len(x)-64,len(x)) if float(x[k])>0]; return (R.choice(c),len(x)-65) if c else None
J=[]
SHAPE=(("the first cut 0.0005 deeper",3,lambda v:v-.0005),("the first cut 0.001 deeper",3,lambda v:v-.001),("the cut angle 1 deg more",2,lambda v:v+1),("the cut angle 1 deg less",2,lambda v:v-1),("the sides at 85 deg",1,lambda v:85.),
       ("the sides at 87 deg",1,lambda v:87.),("w2 less by 0.00001",4,lambda v:v-.00001),("w2 less by 0.001",4,lambda v:v-.001),("the second cut 0.001 deeper",5,lambda v:v+.001),("the second cut 0.003 deeper",5,lambda v:v+.003),
       ("the second cut 0.006 deeper",5,lambda v:v+.006),("the tables start at 2.5 deg",6,lambda v:2.5),("the tables start at 4 deg",6,lambda v:4.))
for nm,k,g in SHAPE: J.append((nm,swap(iP,lambda l:field(l,k,g)),None,None,False))
for nm,k,g in SHAPE[1:6]+SHAPE[7:11]+(("the first cut 0.002 deeper",3,lambda v:v-.002),): J.append((nm+", the tables alone",swap(iP,lambda l:field(l,k,g)),None,None,True))
for f,I in fams.items():
    i=R.choice(I); J.append(("%s: a row missing"%f,'\n'.join(l for k,l in enumerate(L) if k!=i),[f],{f:[]},False))
    J.append(("%s: the table missing"%f,'\n'.join(l for k,l in enumerate(L) if k not in I),[f],{f:[]},False))
    i=R.choice(I); J.append(("%s: a row 0.01 deg short"%f,swap(i,lambda l:field(l,2,lambda v:v-.01)),[f],{f:[]},False))
    top=max(float(L[k].split()[2]) for k in I); C=[k for k in I if float(L[k].split()[2])<top-1e-9]
    if C: i=R.choice(C); J.append(("%s: a row 0.5 deg longer"%f,swap(i,lambda l:field(l,2,lambda v:v+.5)),[f],{f:[I.index(i)]},False))
    for i in (I if len(I)<=6 else R.sample(I,6)):
        k=big(i); J.append(("%s row %d: greatest weight halved"%(f,I.index(i)),swap(i,lambda l:field(l,k,lambda v:v/2)),[f],{f:[I.index(i)]},False))
    i=R.choice(I); J.append(("%s: lam moved by 2 (not a wrong claim, lam is free; the row must fail)"%f,swap(i,lambda l:field(l,5,lambda v:v+2.)),[f],{f:[I.index(i)]},False))
    i=R.choice(I); J.append(("%s: a negative weight"%f,swap(i,lambda l:field(l,10,lambda v:-.03)),[f],{f:[I.index(i)]},False))
    C=[(i,mpart(i)) for i in I]; C=[x for x in C if x[1]]
    if C:
        i,(k,k0)=R.choice(C); m0=float(L[i].split()[k0]); J.append(("%s: a part of M with twice the weight of M0"%f,swap(i,lambda l:field(l,k,lambda v:2*m0)),[f],{f:[I.index(i)]},False))
        i,(k,k0)=R.choice(C); J.append(("%s: the weight of M0 halved (parts kept)"%f,swap(i,lambda l:field(l,k0,lambda v:v/2)),[f],{f:[I.index(i)]},False))
def one(j):
    name,t,only,sel,to=j
    try: check(t,say=False,only=only,sel=sel,tables_only=to); return "NOT REFUSED: "+name
    except AssertionError as e: return "refused: %-52s %s"%(name,str(e)[:70])
if __name__=="__main__":
    with Pool(3) as p: out=p.map(one,J,chunksize=1)
    for o in out: print(o)
    print(len(J),"faults,",sum(o.startswith("NOT") for o in out),"not refused")
