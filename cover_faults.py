"""Planted faults: cover.py must refuse each."""
import cover as V; bad=0; L=open('cover.txt').read().strip().split('\n'); V.check('\n'.join(L)); at=lambda k:[i for i,l in enumerate(L) if l.split()[0]==k]
def no(name,M):
    global bad
    try: V.check('\n'.join(M),False); print('NOT REFUSED:',name); bad=1
    except (AssertionError,StopIteration) as x: print('refused:',name,'(%s)'%(str(x) or type(x).__name__))
B,F,X,H,G=map(at,('B','L','X','H','V')); put=lambda i,l:L[:i]+[l]+L[i+1:]; P=L[0].split(); depth=lambda z:' '.join(P[:4]+[z])
no('the cut as deep as the circle allows',put(0,depth('0.0'))); no('the cut 0.0001 deeper',put(0,depth('%.6f'%(float(P[4])-1e-4)))); no('another angle, 18/29',put(0,'P 18 '+' '.join(P[2:])))
no('a leaf left out',L[:F[9]]+L[F[9]+1:]); no('a branch at another place',put(B[3],'B %d'%((int(L[B[3]].split()[1])+7)%58))); f=L[F[5]].split(); j=max(range(1,len(f)),key=lambda i:int(f[i].split(':')[1])); no('the largest weight of a leaf halved',put(F[5],' '.join(f[:j]+[f[j].split(':')[0]+':%d'%(int(f[j].split(':')[1])//2)]+f[j+1:])))
no('a leaf uses a row of the other branch',put(F[5],L[F[5]].replace('T','W',1))); need=[i for i in X if (lambda u,v,s,d:v<21 and s<52 and u<v+d and u+v+s+3*d>V.TH)(*map(float,L[i].split()[1:5]))]; no('a pocket cube left out',L[:need[400]]+L[need[400]+1:]); no('a range left out',L[:H[2]]+L[H[2]+1:]); no('the last range left out',L[:G[-1]]+L[G[-1]+1:])
x=L[X[400]].split(); no('the weights of a cube turned round',put(X[400],' '.join(x[:5]+x[5:][::-1]))); k=V.c; V.c=k*.99; no('the width 1% smaller',L); V.c=k
# 'need': some cubes reach past the pocket, and the proof does not need those
raise SystemExit(bad)
