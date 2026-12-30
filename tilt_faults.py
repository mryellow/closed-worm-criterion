"""Planted faults: tilt.py must refuse each."""
import tilt as V, gzip, random; bad=0; L=gzip.open('tilt.gz','rt').read().strip().split('\n'); V.check(L); F=[i for i,l in enumerate(L) if l[0]=='L']; B=[i for i,l in enumerate(L) if l[0]=='B']; P=L[0].split(); R=random.Random(5)
def refused(M):
    try: V.check(M,False); return ''
    except (AssertionError,StopIteration,KeyError) as x: return str(x) or type(x).__name__
def no(name,M):
    global bad
    x=refused(M); print('refused: %s (%s)'%(name,x) if x else 'NOT REFUSED: '+name); bad|=not x
put=lambda i,l:L[:i]+[l]+L[i+1:]; P2=lambda i,x:put(0,' '.join(P[:i]+[x]+P[i+1:]))
no('the cut 0.0001 deeper',P2(6,'%g'%(float(P[6])-1e-4))); no('the strip 0.0002 narrower',P2(5,'%g'%(float(P[5])-2e-4))); no('the cut one step round',P2(4,'21')); no('the sides one step round',P2(3,'35'))
no('a leaf left out',L[:F[50]]+L[F[50]+1:]); no('a leaf twice',L[:F[50]]+[L[F[50]]]+L[F[50]:]); no('two leaves exchanged',[L[F[9]] if i==F[4000] else L[F[4000]] if i==F[9] else l for i,l in enumerate(L)]); b=L[B[700]].split(); no('a branch one fine step on',put(B[700],'B %d %s'%(int(b[1])+16,b[2]))); no('the sign of a branch',put(B[700],'B %s %d'%(b[1],-int(b[2]))))
def halve(i,j): f=L[i].split(); a,w=f[j].split(':'); f[j]='%s:%d'%(a,int(w)//2); return put(i,' '.join(f))
n=0
for i in R.sample(F,12): f=L[i].split(); n+=bool(refused(halve(i,max(range(1,len(f)),key=lambda j:int(f[j].split(':')[1])))))
print('the largest weight halved, in 12 leaves one at a time: %d refused'%n); bad|=n<12
print('%d leaves, %d weights read'%(len(F),sum(len(L[i].split())-1 for i in F))); raise SystemExit(bad)
