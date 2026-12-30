"""second_dip_faults.py <file>: plants faults in the proof file and asks that second_dip.py refuses each. A fault inside one range is looked for in that range; a wrong shape is looked for in all ranges, until one refuses."""
import sys,random,gzip
from os import cpu_count
from multiprocessing import Pool
from second_dip import *
text=(gzip.open(sys.argv[1],'rt') if sys.argv[1].endswith('.gz') else open(sys.argv[1])).read(); P,B=read(text); R=random.Random(7); J=[]
def put(L,i,l): M=L[:]; M[i]=l; return M
def shape(k,v,only_trees): Q=P[:]; Q[k]=v; return ('shape',Q,only_trees)
for nm,k,v in (("first cut 0.0005 deeper",2,P[2]-.0005),("first cut 0.001 deeper",2,P[2]-.001),("second cut 0.003 deeper",4,P[4]+.003),("second cut 0.006 deeper",4,P[4]+.006),("cut angle 1 deg more",1,P[1]+1),("cut angle 1 deg less",1,P[1]-1),("sides 1 deg less",0,P[0]-1),("sides 1 deg more",0,P[0]+1),("height 0.001 less",3,P[3]-.001),("height 0.00001 less",3,P[3]-.00001)):
    J.append((nm,)+shape(k,v,False))
    if nm!="height 0.00001 less": J.append((nm+", the trees alone",)+shape(k,v,True))
i=R.randrange(1,len(B)-1); J.append(("a range missing",'chain',P,B[:i]+B[i+1:])); J.append(("the last range missing",'chain',P,B[:-1])); J.append(("the first range missing",'chain',P,B[1:])); J.append(("the start said to be lower",'chain',P[:5]+[P[5]-.3],B))
k=next(i for i,b in enumerate(B) if abs(b[1]-(P[0]-45))<1e-6); J.append(("two ranges made one over theta - 45",'chain',P,B[:k]+[(B[k][0],B[k+1][1],B[k][2])]+B[k+2:]))
for b in R.sample(B,min(24,len(B))):
    s0,s1,L=b; at="%.2f deg: "%s0; V=[i for i,l in enumerate(L) if l[0]=='L']; W=[i for i,l in enumerate(L) if l[0]=='B']; add=lambda nm,M,x=s0,y=s1: J.append((at+nm,'range',P,(x,y,M)))
    i=R.choice(V); add("a leaf missing",L[:i]+L[i+1:]); i=R.choice(V); add("a leaf twice",L[:i]+[L[i]]+L[i:])
    for i in R.sample(V,min(3,len(V))):
        x=L[i].split(); k=max(range(3,len(x)),key=lambda k:abs(float(x[k].split(':')[1]))); n,v=x[k].split(':'); add("greatest weight cut to a tenth",put(L,i,' '.join(x[:k]+["%s:%r"%(n,float(v)/10)]+x[k+1:])))
    i=R.choice(V); x=L[i].split(); add("a negative weight",put(L,i,' '.join([y if q!=len(x)-1 else y.split(':')[0]+':-'+y.split(':')[1] for q,y in enumerate(x)])))
    C=[(i,q) for i in V for q,y in enumerate(L[i].split()[3:],3) if 18<=int(y.split(':')[0])<82]
    if C: i,q=R.choice(C); x=L[i].split(); m0=[float(y.split(':')[1]) for y in x[3:] if y.split(':')[0]=='17'][0]; x[q]=x[q].split(':')[0]+':%r'%(2*m0+1); add("a part of M heavier than M0",put(L,i,' '.join(x)))
    if len(W)>2:
        i=R.choice(W); add("a branch missing",L[:i]+L[i+1:]); i=R.choice(W); _,j,g=L[i].split(); j=int(j); add("a branch at the wrong turn",put(L,i,"B %d %s"%((j+40)%257 if j<=256 else 1001+(j-1001+20)%63,g))); i=R.choice(W); _,j,g=L[i].split(); add("a branch with the wrong sign",put(L,i,"B %s %d"%(j,-int(g))))
    add("the range 4 deg wider",L,s0,s1+4)
def one(j):
    nm,typ=j[:2]
    try:
        if typ=='chain': chain(j[2],j[3])
        elif typ=='range': f=Fam3(*j[2][:5]); block(f,dip(f),*j[3])
        else:
            Q,alone=j[2:]
            if not alone: H=hand(*Q[:5]); rectangle(rad(Q[0]),Q[3]); assert rad(Q[5])<=H['s0'],'the start is too high'
            f=Fam3(*Q[:5]); D=dip(f)
            for b in sorted(B,key=lambda b:abs(b[0]-47)): block(f,D,*b)
        return "NOT REFUSED: "+nm
    except (AssertionError,StopIteration,ValueError,IndexError) as e: return "refused: %-52s %s"%(nm,str(e)[:90])
if __name__=="__main__":
    with Pool(max(1,(cpu_count() or 2)//2)) as p: out=p.map(one,J,chunksize=1)
    print('\n'.join(o for o in out if o[0]=='N' or 'deg:' not in o[:18])); print(len(J),"faults,",sum(o[0]=='N' for o in out),"not refused")
