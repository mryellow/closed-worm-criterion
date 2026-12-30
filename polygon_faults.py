"""polygon_faults.py <file.gz>: planted faults. polygon.py must refuse each. Four checks run at a time."""
import polygon as V, gzip, random, sys, multiprocessing; J=[]; L=gzip.open(sys.argv[1],'rt').read().strip().split('\n'); V.check(L); F=[i for i,l in enumerate(L) if l[0]=='L']; B=[i for i,l in enumerate(L) if l[0]=='B']; P=L[0].split(); R=random.Random(5)
def refused(M):
    try: V.check(M,False); return ''
    except (AssertionError,StopIteration,KeyError,IndexError) as x: return str(x)[:60] or type(x).__name__
def no(name,M): J.append((name,M))
put=lambda i,l:L[:i]+[l]+L[i+1:]
def side(i,dk,dc): k,c=P[i].split(':'); return put(0,' '.join(P[:i]+['%d:%.12f'%(int(k)+dk,float(c)+dc)]+P[i+1:]))
for i in range(3,len(P)): no('side %d moved in by 0.0004'%(i-2),side(i,0,-4e-4))
no('side 2 turned one step',side(4,1,0)); no('a leaf left out',L[:F[50]]+L[F[50]+1:]); no('a leaf twice',L[:F[50]]+[L[F[50]]]+L[F[50]:]); b=L[B[300]].split(); no('a branch one place on',put(B[300],'B %d %s'%(int(b[1])+16,b[2]))); no('the sign of a branch',put(B[300],'B %s %d'%(b[1],-int(b[2]))))
for i in R.sample(F,10): f=L[i].split(); j=max(range(1,len(f)),key=lambda j:int(f[j].split(':')[1])); a,w=f[j].split(':'); f[j]='%s:%d'%(a,int(w)//2); J.append((None,put(i,' '.join(f))))
def one(k): return refused(J[k][1])
with multiprocessing.get_context('fork').Pool(4) as pool: X=pool.map(one,range(len(J)),1)
for (name,_),x in zip(J,X):
    if name: print('refused: %s (%s)'%(name,x) if x else 'NOT REFUSED: '+name)
n=sum(bool(x) for (name,_),x in zip(J,X) if not name); bad=any(not x for (name,_),x in zip(J,X) if name)
print('the largest weight halved, in 10 leaves one at a time: %d refused'%n); bad|=n<10; raise SystemExit(bad)
