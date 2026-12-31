"""strip_faults.py <file>: plants faults in the proof file and asks that strip.py refuses each. A fault in one range is looked for in that range; a wrong shape is looked for in all ranges, until one refuses."""
import sys,random
from os import cpu_count
from multiprocessing import Pool
from strip import *
def run(j):
    nm,kind,P,B=j
    try:
        if kind=='head': Shape(*P); return nm,None
        if kind=='chain':
            x=0.
            assert [b[0] for b in B].count(None)==1,'no tree N'
            for s0,s1,_ in B[:-1]: assert s0<=x<s1,'a gap at %.4f deg'%x; x=s1
            assert x>=180,'the ranges end at %.4f deg'%x; return nm,None
        S=Shape(*P)
        for b in B: block(S,*b)
        return nm,None
    except (AssertionError,ValueError,IndexError,KeyError) as e: return nm,(str(e) or type(e).__name__)[:110]
def jobs(P,B,R):
    J=[]; S,O,M=P; put=lambda L,i,l:L[:i]+[l]+L[i+1:]; sides=lambda k,du,db:([(x[0]+du,x[1]+db) if i==k else x for i,x in enumerate(S)],O,M); X=sorted(range(len(B)),key=lambda i:-len(B[i][2])); BB=[B[i] for i in X]
    for k in range(2,len(S)): J.append(("side %d moved in by 0.002"%k,'all',sides(k,0,-.002),BB)); J.append(("side %d turned by 1 deg and moved in"%k,'all',sides(k,1.,-.002),BB))
    J.append(("strip under 1/pi",'head',([(0.,a-1e-6)]+S[1:],O,M),B)); J.append(("the tree N missing",'chain',P,B[:-1])); J.append(("a circuit missing",'head',(S,O[:-1],M),B)); J.append(("a circuit twice",'head',(S,O[:-1]+[O[0]],M),B)); J.append(("a negative weight in M",'head',(S,O,[(t,-w) for t,w in M]),B)); J.append(("the circuits in another order",'all',(S,O[1:]+O[:1],M),BB)); J.append(("M with other weights",'all',(S,O,[(t,w*(3 if i==0 else 1)) for i,(t,w) in enumerate(M)]),BB)); J.append(("M with other shifts",'all',(S,O,[(t+4,w) for t,w in M]),BB))
    i=R.randrange(1,len(B)-2); J+=[("a range missing",'chain',P,B[:i]+B[i+1:]),("the last range missing",'chain',P,B[:-2]+B[-1:]),("the first range missing",'chain',P,B[1:])]
    for b in R.sample(B[:-1],min(30,len(B)-1)):
        s0,s1,L=b; V=[i for i,l in enumerate(L) if l[0]=='L']; W=[i for i,l in enumerate(L) if l[0]=='B']; add=lambda nm,M_,x=s0,y=s1:J.append(("%.2f deg: %s"%(s0,nm),'range',P,[(x,y,M_)])); nb=2+ND-1+1
        i=R.choice(V); add("a leaf missing",L[:i]+L[i+1:]); i=R.choice(V); add("a leaf twice",L[:i]+[L[i]]+L[i:]); add("lines left over",L+[L[V[0]]])
        for i in R.sample(V,min(3,len(V))):
            x=L[i].split(); k=max(range(3,len(x)),key=lambda k:abs(float(x[k].split(':')[1]))); n,v=x[k].split(':'); add("greatest weight cut to a tenth",put(L,i,' '.join(x[:k]+["%s:%r"%(n,float(v)/10)]+x[k+1:])))
            k=max((k for k in range(3,len(x)) if int(x[k].split(':')[0])>=nb+2*NM*len(M)),key=lambda k:float(x[k].split(':')[1]),default=None)
            if k: n,v=x[k].split(':'); add("a negative weight",put(L,i,' '.join(x[:k]+[n+':-'+v]+x[k+1:]))); add("a weight put on the next fact",put(L,i,' '.join(x[:k]+["%d:%s"%(int(n)+1,v)]+[y for y in x[k+1:] if int(y.split(':')[0])!=int(n)+1])))
            add("a weight of a fact that is not there",put(L,i,L[i]+" 9999:1"))
        C=[(i,q) for i in V for q,y in enumerate(L[i].split()[3:],3) if nb<=int(y.split(':')[0])<nb+2*NM*len(M)]
        if C: i,q=R.choice(C); x=L[i].split(); n=x[q].split(':')[0]; m=next((y.split(':')[1] for y in x[3:] if y.split(':')[0]==str(nb-1)),'0'); add("a part of M heavier than M0",put(L,i,' '.join(x[:q]+["%s:%r"%(n,float(m)*1.01+1e-6)]+x[q+1:])))
        if len(W)>2:
            i=R.choice(W[1:]); x=L[i].split(); add("a branch with the wrong sign",put(L,i,"B %s %d %s"%(x[1],-int(x[2]),x[3]))); i=R.choice(W[1:]); x=L[i].split(); add("a branch at the wrong turn",put(L,i,"B %d %s %s"%((int(x[1])+60)%250 if int(x[1])<=256 else 1001+(int(x[1])-1001+20)%500,x[2],x[3]))); i=R.choice(W[2:]); x=L[i].split(); s0>5 and add("a branch at the other half turn",put(L,i,"B %s %s %d"%(x[1],x[2],1-int(x[3]))))
        add("the first question elsewhere",put(L,0,"B 128 1 0")); add("the range 4 deg further",L,s0+4,s1+4); add("the range 4 deg wider",L,s0,s1+4)
    return J
if __name__=="__main__":
    P,B=read(load(sys.argv[1])); J=jobs(P,B,random.Random(7)); bad=0
    with Pool(int(sys.argv[2]) if len(sys.argv)>2 else max(1,(cpu_count() or 2)//2)) as p:
        for nm,e in p.imap(run,J,chunksize=1):
            if e is None: bad+=1; print("NOT REFUSED: "+nm)
            elif '-v' in sys.argv: print("refused: %-55s %s"%(nm,e))
    print("%d faults, %d not refused"%(len(J),bad))
