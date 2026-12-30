"""dips_faults.py <table>: plants faults in the table and asks that dips.py refuses each."""
import sys,random
from dips import check,rad
text=open(sys.argv[1]).read(); L=text.strip().split('\n'); check(text,say=False,part=rad(.05)); R=random.Random(1)
def swap(i,f): M=L[:]; M[i]=f(M[i]); return '\n'.join(M)
def field(l,k,g): x=l.split(); x[k]=repr(g(float(x[k]))); return ' '.join(x)
iP=next(i for i,l in enumerate(L) if l[0]=='P'); D=[i for i,l in enumerate(L) if l[0]=='D']; B=[i for i,l in enumerate(L) if l[0]=='B']
def big(i): x=L[i].split(); return max(range(3,len(x)),key=lambda k:abs(float(x[k])))
F=[("the cut 0.001 deeper",swap(iP,lambda l:field(l,2,lambda v:v-.001))),
   ("the cut 0.0005 deeper",swap(iP,lambda l:field(l,2,lambda v:v-.0005))),
   ("the cut angle 1 deg more",swap(iP,lambda l:field(l,1,lambda v:v+1))),
   ("the cut angle 1 deg less",swap(iP,lambda l:field(l,1,lambda v:v-1))),
   ("short dips up to 26 deg",swap(iP,lambda l:field(l,3,lambda v:13.))),
   ("short dips up to 21 deg only",swap(iP,lambda l:field(l,3,lambda v:10.5))),
   ("a D row missing",'\n'.join(l for i,l in enumerate(L) if i!=D[3])),
   ("the last D row missing",'\n'.join(l for i,l in enumerate(L) if i!=D[-1])),
   ("a B row missing",'\n'.join(l for i,l in enumerate(L) if i!=B[1])),
   ("a D row starts 0.5 deg late",swap(D[4],lambda l:field(l,1,lambda v:v+.5))),
   ("a B row stretched over the next",'\n'.join(l for i,l in enumerate(swap(B[0],lambda l:field(l,2,lambda v:v+10)).split('\n')) if i!=B[1])),
   ("a negative weight on T",swap(D[2],lambda l:field(l,6,lambda v:-.05)))]
for i in D+B:
    k=big(i); F.append(("row %d: greatest weight halved"%i,swap(i,lambda l:field(l,k,lambda v:v/2))))
bad=0
for name,t in F:
    try: check(t,say=False,part=rad(.05)); print("NOT REFUSED:",name); bad+=1
    except AssertionError as e: print("refused: %-34s %s"%(name,str(e)[:70]))
print(len(F),"faults,",bad,"not refused")
sys.exit(bad>0)
