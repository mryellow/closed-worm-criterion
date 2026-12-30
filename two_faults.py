"""Planted faults: two.py must refuse each."""
import two as V, gzip, random; bad=0; L=gzip.open('two.gz','rt').read().strip().split('\n'); V.check(L); F=[i for i,l in enumerate(L) if l[0]=='L']; B=[i for i,l in enumerate(L) if l[0]=='B']; P=L[0].split(); R=random.Random(5)
def refused(M):
    try: V.check(M,False); return ''
    except (AssertionError,StopIteration,KeyError,IndexError) as x: return str(x) or type(x).__name__
def no(name,M):
    global bad
    x=refused(M); print('refused: %s (%s)'%(name,x) if x else 'NOT REFUSED: '+name); bad|=not x
put=lambda i,l:L[:i]+[l]+L[i+1:]; P2=lambda i,x:put(0,' '.join(P[:i]+[x]+P[i+1:]))
no('first cut 0.0001 deeper',P2(6,'%g'%(float(P[6])-1e-4))); no('second cut 0.0002 deeper',P2(7,'%g'%(float(P[7])+2e-4))); no('strip 0.0002 narrower',P2(5,'%g'%(float(P[5])-2e-4))); no('the cuts one step round',P2(4,'21'))
no('a leaf left out',L[:F[50]]+L[F[50]+1:]); no('a leaf twice',L[:F[50]]+[L[F[50]]]+L[F[50]:]); b=L[B[300]].split(); no('a branch one place on',put(B[300],'B %d %s'%(int(b[1])+16,b[2]))); no('the sign of a branch',put(B[300],'B %s %d'%(b[1],-int(b[2]))))
n=0
for i in R.sample(F,12): f=L[i].split(); j=max(range(1,len(f)),key=lambda j:int(f[j].split(':')[1])); a,w=f[j].split(':'); f[j]='%s:%d'%(a,int(w)//2); n+=bool(refused(put(i,' '.join(f))))
print('the largest weight halved, in 12 leaves one at a time: %d refused'%n); bad|=n<12; raise SystemExit(bad)
