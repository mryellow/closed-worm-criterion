"""Each planted fault must be refused, and the lemma of the leaves must hold on random curves with a centre."""
import certificate as C, random, math
from fractions import Fraction as F
L=open('cases.txt').read().split('\n')[:-1]; c,h,t,ab=C.bounds(); bad=0
def refused(name,lines,over=None):
    global bad
    try: C.check(lines,False,over); print('NOT REFUSED:',name); bad=1
    except (AssertionError,StopIteration) as e: print('refused:',name,'(%s)'%(str(e)[:60] or type(e).__name__))
C.check(L)
refused('a cut 6% too deep',L,(c,h,t-F(96,10000),ab)); refused('b 2% shorter',L,(c,h*F(98,100),t,ab)); refused('a 2% narrower',L,(c*F(98,100),h,t,ab))
i=[k for k,l in enumerate(L) if l[0]=='S']; refused('a slice left out',L[:i[4]]+L[i[5]:]); refused('the last slice left out',L[:i[-1]]); refused('the first slice left out',L[i[1]:])
k=next(k for k,l in enumerate(L) if l[0]=='B'); refused('a child left out',L[:k+3]+L[k+4:]); refused('a turn changed',L[:k]+['B 100']+L[k+1:])
j=next(k for k,l in enumerate(L) if l[0]=='L'); w=L[j].split(); refused('weights swapped',L[:j]+[' '.join([w[0]]+w[1:][::-1])]+L[j+1:]); refused('a weight under 0',L[:j]+[' '.join(w[:1]+['-5']+w[2:])]+L[j+1:])
R=random.Random(1); worst=9; wrong=9
for _ in range(20000):
    seg=[(R.gauss(0,1),R.gauss(0,1)*R.random()) for _ in range(R.randint(1,6))]; n=R.randint(1,6); v=[(R.gauss(0,1),R.gauss(0,1)) for _ in range(n)]; w=[R.random() for _ in v]
    length=4*sum(math.hypot(*s) for s in seg); hh=lambda u:sum(abs(u[0]*s[0]+u[1]*s[1]) for s in seg)          # K = sum of segments +-s
    q=math.sqrt(C.widest2([(x*a,x*b) for x,(a,b) in zip(w,v)])); s=4*sum(x*hh(u) for x,u in zip(w,v)); worst=min(worst,length*q/s); wrong=min(wrong,length*q*.8/s)
    full=max(math.hypot(sum(x*a*(1 if m>>i&1 else -1) for i,(x,(a,b)) in enumerate(zip(w,v))),sum(x*b*(1 if m>>i&1 else -1) for i,(x,(a,b)) in enumerate(zip(w,v)))) for m in range(1<<n)); assert abs(full-q)<1e-9*full
print('lemma on 20000 random curves: least ratio %.6f (must be >= 1); with a radius 20%% too small %.4f'%(worst,wrong)); raise SystemExit(bad or worst<1-1e-9 or wrong>=1)
