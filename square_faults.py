"""square_faults.py: plants faults in the shapes, the tables and the tree of square.py. All must be refused. A halved weight can leave a leaf with much room true: then square_second.py must say so too. 15 seconds on 6 processes."""
import gzip,random
from multiprocessing import Pool
from square import *
import square_second
S=split(open('square.txt').read()); T=gzip.open('square.gz','rt').read(); random.seed(3)
def jobs():
    J=[]
    for n in(1,2):
        r,s,x=legs(n)
        for dr,ds in((1e-5,0),(0,1e-5),(.001,0),(0,.001),(-1e-4,1e-4),(-1e-4,0),(0,-1e-4)): J.append(('%d: legs %+g %+g'%(n,dr,ds),n,consts(r+dr,s+ds,x),S[n],T))
        for i in range(len(S[n])):
            L=S[n]; J.append(('%d: row %d missing'%(n,i),n,None,L[:i]+L[i+1:],'-')); z=L[i].split(); j=max(range(5,len(z)),key=lambda j:float(z[j])); y=z[:]; y[j]=str(float(z[j])/2); J.append(('%d: row %d, half its greatest weight'%(n,i),n,None,L[:i]+[' '.join(y)]+L[i+1:],'-')); y=z[:]; y[5]='-'+z[5]; J.append(('%d: row %d, a negative weight'%(n,i),n,None,L[:i]+[' '.join(y)]+L[i+1:],'-'))
    K=[l for l in T.split('\n') if l]; leaf=[i for i,l in enumerate(K) if l[0]=='L']; br=[i for i,l in enumerate(K) if l[0]=='B']
    for i in random.sample(leaf,40): z=K[i].split(); j=max(range(3,len(z)),key=lambda j:float(z[j].split(':')[1])); p,q=z[j].split(':'); z[j]=p+':'+str(float(q)/2); J.append(('leaf %d, half its greatest weight'%i,2,None,None,'\n'.join(K[:i]+[' '.join(z)]+K[i+1:])))
    for i in random.sample(leaf,15): J.append(('leaf %d missing'%i,2,None,None,'\n'.join(K[:i]+K[i+1:])))
    for i in random.sample(br,25): z=K[i].split(); z[2]=str(-int(z[2])); J.append(('branch %d with the other sign'%i,2,None,None,'\n'.join(K[:i]+[' '.join(z)]+K[i+1:])))
    J.append(('a leaf too many',2,None,None,T+K[leaf[-1]]+'\n')); return J
def run(j):
    name,n,C,L,t=j
    try:
        C0=consts(*legs(n)) if C is None else C
        if C is not None: check(n,C,L,t,False)
        elif L is None: tree(C0,t)
        else: table(C0,L)
        return name,('half' in name and L is None and square_second.tree(t,False)>1)
    except (AssertionError,IndexError,ValueError): return None
if __name__=="__main__":
    J=jobs()
    with Pool(6) as p: R=[z for z in p.map(run,J,chunksize=2) if z]
    true=[n for n,ok in R if ok]; bad=[n for n,ok in R if not ok]; print("%d faults planted, %d refused, %d leave a true proof by both programs, %d missed"%(len(J),len(J)-len(R),len(true),len(bad)),true,bad); assert not bad
