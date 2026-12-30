"""depth_faults.py <table> [part deg]: plants faults in the table and asks that depth.py refuses each. Four at a time."""
import sys
from multiprocessing import Pool
import depth
from depth import check,rad
PART=rad(float(sys.argv[2]) if len(sys.argv)>2 else .02); text=open(sys.argv[1]).read(); L=text.strip().split("\n")
if __name__=='__main__': check(text,say=False,part=PART)
def swap(i,f): M=L[:]; M[i]=f(M[i]); return '\n'.join(M)
def field(l,k,g):
    x=l.split(); v=g(float(x[k])) if x[k][0] not in 'T' else g(x[k]); x[k]=repr(v) if not isinstance(v,str) else v; return ' '.join(x)
iP=next(i for i,l in enumerate(L) if l[0]=='P'); rowsof=lambda n:[i for i,l in enumerate(L) if l.split()[0]==n]; win=len(L[iP].split())>6
T=rowsof('T9i'); B=rowsof('B'); A=rowsof('A'); C=rowsof('C:0.5:+'); sT=rowsof('sT9i'); sA=rowsof('sA'); sC=rowsof('sC:0.5:+'); allrows=[i for i,l in enumerate(L) if l[0] not in '#P']
def big(i): x=L[i].split(); return max(range(3,len(x)),key=lambda k:abs(float(x[k])))
without=lambda S:'\n'.join(l for i,l in enumerate(L) if i not in S)
F=[("the cut 0.001 deeper",swap(iP,lambda l:field(l,3,lambda v:v-.001))),
   ("the cut 0.0005 deeper",swap(iP,lambda l:field(l,3,lambda v:v-.0005))),
   ("the cut 0.0002 deeper",swap(iP,lambda l:field(l,3,lambda v:v-.0002))),
   ("the cut angle 1 deg more",swap(iP,lambda l:field(l,2,lambda v:v+1))),
   ("the cut angle 1 deg less",swap(iP,lambda l:field(l,2,lambda v:v-1))),
   ("the sides at 85 deg",swap(iP,lambda l:field(l,1,lambda v:85.))),
   ("the sides at 87 deg",swap(iP,lambda l:field(l,1,lambda v:87.))),
   ("w2 less by 0.00001",swap(iP,lambda l:field(l,5,lambda v:v-.00001))),
   ("w2 less by 0.001",swap(iP,lambda l:field(l,5,lambda v:v-.001))),
   ("short dips up to 28 deg",swap(iP,lambda l:field(l,4,lambda v:14.))),
   ("short dips up to 20 deg only",swap(iP,lambda l:field(l,4,lambda v:10.))),
   ("an sT9i row missing",without([sT[2]])),
   ("the first sT9i row missing",without([sT[0]])),
   ("the first sT9i row starts 0.5 deg late",swap(sT[0],lambda l:field(l,1,lambda v:v+.5))),
   ("the table sA missing",without(sA)),
   ("the table sC:0.5:+ missing",without(sC)),
   ("a negative weight on the fact depth",swap(sT[1],lambda l:field(l,len(l.split())-1,lambda v:-abs(v)-.05))),
   ("a T9i row missing",without([T[3]])),
   ("the last T9i row missing",without([T[-1]])),
   ("a B row missing",without([B[1]])),
   ("the table A missing",without(A)),
   ("the table C:0.5:+ missing",without(C)),
   ("a T9i row starts 0.5 deg late",swap(T[4],lambda l:field(l,1,lambda v:v+.5))),
   ("a negative weight on T",swap(T[2],lambda l:field(l,10,lambda v:-.05))),
   ("the mean depth asked is 0.7 times rho0",text,.7),
   ("the mean depth asked is 0.85 times rho0",text,.85)]
def deeper(dz):
    """the cut deeper, and the first row of each short table stretched down by 1.5 deg, so that the fault is not refused only for the gap at s0"""
    M=L[:]; M[iP]=field(M[iP],3,lambda v:v-dz); seen=set()
    for i in allrows:
        n=M[i].split()[0]
        if n[0]=='s' and n not in seen: seen.add(n); M[i]=field(M[i],1,lambda v:v-1.5)
    return '\n'.join(M)
F+=[("the cut 0.0005 deeper, short rows stretched",deeper(.0005)),("the cut 0.0002 deeper, short rows stretched",deeper(.0002)),("the cut 0.0001 deeper, short rows stretched",deeper(.0001))]
if win:
    W=rowsof(L[iP].split()[6])
    F+=[("the window starts 1 deg later",swap(iP,lambda l:field(l,7,lambda v:v+1))),
        ("the window ends 1 deg sooner",swap(iP,lambda l:field(l,8,lambda v:v-1))),
        ("no window",' '.join(L[iP].split()[:6])+'\n'+without([iP]+W)),
        ("a row of the window missing",without([W[len(W)//2]])),
        ("the other kind of window",swap(iP,lambda l:field(l,6,lambda v:'T17i' if v=='T33i' else 'T33i'))),
        ("a table C of the window missing",without(rowsof('C:0.9375:+') if L[iP].split()[6]=='T17i' else rowsof('C:0.96875:+')))]
for i in allrows:
    k=big(i); F.append(("row %d (%s): greatest weight halved"%(i,L[i].split()[0]),swap(i,lambda l:field(l,k,lambda v:v/2))))
if len(sys.argv)>3: F=[q for q in F if sys.argv[3] in q[0]]
def one(q):
    depth.RHO_SCALE=q[2] if len(q)>2 else 1.
    try: check(q[1],say=False,part=PART); return ''
    except (AssertionError,KeyError,ValueError) as e: return str(e)[:80] or 'refused'
if __name__=='__main__':
    with Pool(4) as p: X=p.map(one,F,1)
    for (name,*_),x in zip(F,X): print('refused: %-40s %s'%(name,x) if x else 'NOT REFUSED: '+name)
    print(len(F),'faults,',X.count(''),'not refused'); sys.exit('' in X)
