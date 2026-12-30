"""tdips_faults.py <table> [part deg]: plants faults in the table and asks that tdips.py refuses each. Four at a time."""
import sys
from multiprocessing import Pool
from tdips import check,rad
PART=rad(float(sys.argv[2]) if len(sys.argv)>2 else .05); text=open(sys.argv[1]).read(); L=text.strip().split("\n"); 
if __name__=='__main__': check(text,say=False,part=PART)
def swap(i,f): M=L[:]; M[i]=f(M[i]); return '\n'.join(M)
def field(l,k,g): x=l.split(); x[k]=repr(g(float(x[k]))); return ' '.join(x)
iP=next(i for i,l in enumerate(L) if l[0]=='P'); rowsof=lambda n:[i for i,l in enumerate(L) if l.split()[0]==n]; T=rowsof('T9i'); B=rowsof('B'); A=rowsof('A'); C=rowsof('C:0.5:+'); allrows=[i for i,l in enumerate(L) if l[0] not in '#P']
def big(i): x=L[i].split(); return max(range(3,len(x)),key=lambda k:abs(float(x[k])))
F=[("the cut 0.001 deeper",swap(iP,lambda l:field(l,3,lambda v:v-.001))),
   ("the cut 0.0005 deeper",swap(iP,lambda l:field(l,3,lambda v:v-.0005))),
   ("the cut angle 1 deg more",swap(iP,lambda l:field(l,2,lambda v:v+1))),
   ("the cut angle 1 deg less",swap(iP,lambda l:field(l,2,lambda v:v-1))),
   ("the sides at 85 deg",swap(iP,lambda l:field(l,1,lambda v:85.))),
   ("the sides at 87 deg",swap(iP,lambda l:field(l,1,lambda v:87.))),
   ("w2 less by 0.00001",swap(iP,lambda l:field(l,6,lambda v:v-.00001))),
   ("w2 less by 0.001",swap(iP,lambda l:field(l,6,lambda v:v-.001))),
   ("short dips up to 24 deg",swap(iP,lambda l:field(l,4,lambda v:12.))),
   ("short dips up to 18 deg only",swap(iP,lambda l:field(l,4,lambda v:9.))),
   ("a T9i row missing",'\n'.join(l for i,l in enumerate(L) if i!=T[3])),
   ("the last T9i row missing",'\n'.join(l for i,l in enumerate(L) if i!=T[-1])),
   ("a B row missing",'\n'.join(l for i,l in enumerate(L) if i!=B[1])),
   ("the table A missing",'\n'.join(l for i,l in enumerate(L) if i not in A)),
   ("the table C:0.5:+ missing",'\n'.join(l for i,l in enumerate(L) if i not in C)),
   ("a T9i row starts 0.5 deg late",swap(T[4],lambda l:field(l,1,lambda v:v+.5))),
   ("a B row stretched over the next",'\n'.join(l for i,l in enumerate(swap(B[5],lambda l:field(l,2,lambda v:v+4)).split('\n')) if i not in B[6:9])),
   ("a negative weight on T",swap(T[2],lambda l:field(l,10,lambda v:-.05)))]
for i in allrows:
    k=big(i); F.append(("row %d (%s): greatest weight halved"%(i,L[i].split()[0]),swap(i,lambda l:field(l,k,lambda v:v/2))))
def one(q):
    try: check(q[1],say=False,part=PART); return ''
    except AssertionError as e: return str(e)[:80] or 'refused'
if __name__=='__main__':
    with Pool(4) as p: X=p.map(one,F,1)
    for (name,_),x in zip(F,X): print('refused: %-40s %s'%(name,x) if x else 'NOT REFUSED: '+name)
    print(len(F),'faults,',X.count(''),'not refused'); sys.exit('' in X)
